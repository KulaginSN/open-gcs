// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-branch (уровень 5)
// Файл   : src/signature.rs
// Назначение: битовая подпись конфигурации по знакам ориентаций и хиральности.
// Purpose   : bit signature of a configuration from orientation and chirality signs.
//
// Математика: MATH.md §16 (подпись конфигурации), §8 (адаптивные предикаты),
//             §2 (параметризации начинаются с положения/центра)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// ДОПУЩЕНИЯ О ВНЕШНЕМ API (запрос владельцам; контракты нижних уровней не присланы):
// ASSUMPTIONS ON THE EXTERNAL API (request to owners; lower contracts not provided):
//   ogcs_math::{orient2d_sign(Vec2, Vec2, Vec2) -> Sign, orient3d_sign(Vec3×4) -> Sign}
//   ogcs_math::Sign::{Neg, Zero, Pos}, Sign: Copy
//   ogcs_math::{Vec2::new, Vec3::new}, поля `.x`, `.y`, `.z`, Vec2/Vec3: Copy
//   ogcs_math::Transform3::{identity(), determinant()}
//   ogcs_core::BitSet::{new(len), len(), set(i), contains(i)}
//   ogcs_core::Ids::{new(), push(), len(), is_empty()}
//   ogcs_numeric::RestartPolicy: Default
//   EntityId: Copy + Ord (ключ DetMap и полный ключ сортировки)
//
// Допущение о якорях: состав `EntityKind` не прислан, поэтому «якорь» сущности —
// первые два (2D) или три (3D) параметра: по MATH.md §2 все параметризации
// начинаются с положения/центра. Сущности без позиционных параметров
// (Direction3, Body) дают вклад по своим параметрам либо пропускаются.
// Anchor assumption: the `EntityKind` list was not provided, so an entity anchor is
// its first two (2D) or three (3D) parameters: per MATH.md §2 every parameterization
// starts with a position/centre. Entities without positional parameters
// (Direction3, Body) contribute their own parameters or are skipped.
//
// Допущение о треугольниках: кластеры в контракт не передаются, поэтому берутся
// последовательные тройки якорей в порядке раскладки (детерминированно, O(n)).
// Triangle assumption: clusters are not passed by the contract, so consecutive
// anchor triples in layout order are used (deterministic, O(n)).
//
// Формат подписи / Signature layout:
//   биты [0..32)                 — заголовок: число 2D-битов, u32, старший бит первый
//   биты [32..32+n2)             — знаки orient2d последовательных троек (Pos → 1)
//   биты [32+n2..32+n2+n3)       — знаки orient3d последовательных четвёрок (Pos → 1)
//   bits [0..32)                 — header: number of 2D bits, u32, most significant first
//   bits [32..32+n2)             — orient2d signs of consecutive triples (Pos → 1)
//   bits [32+n2..32+n2+n3)       — orient3d signs of consecutive quadruples (Pos → 1)
//
// 2D-биты строятся только по 2D-сущностям, 3D-биты — только по 3D-сущностям с
// тремя позиционными параметрами: проекция 3D-точки на плоскость и углы
// направления не инвариантны к жёстким движениям в 3D.
// 2D bits are built from 2D entities only, 3D bits from 3D entities with three
// positional parameters only: a 3D point projected onto a plane and direction
// angles are not invariant under rigid motions in 3D.

use ogcs_core::{BitSet, EntityId};
use ogcs_geometry::{Entity, EntityKind, ParamLayout};
use ogcs_math::{orient2d_sign, orient3d_sign, Sign, Vec2, Vec3};

/// Ширина заголовка подписи. / Signature header width.
/// Структурная константа: ширина `u32` в битах, не допуск.
/// Structural constant: the width of `u32` in bits, not a tolerance.
pub(crate) const HEADER_BITS: usize = 32;

/// Начальное значение FNV-1a (стандарт алгоритма). / FNV-1a offset basis (algorithm standard).
const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;

/// Множитель FNV-1a (стандарт алгоритма). / FNV-1a prime (algorithm standard).
const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

/// Максимальное число параметров якоря. / Maximum number of anchor parameters.
/// Размерность пространства задачи: 3 (MATH.md §0). / Problem dimension: 3 (MATH.md §0).
const ANCHOR_MAX: usize = 3;

/// Подпись конфигурации. / Configuration signature.
///
/// # Математика / Math
/// `MATH.md` §16: знаки `orient2d` треугольников и `orient3d` тетраэдров,
/// вычисленные точными предикатами (§8), инвариантны к жёстким движениям.
/// `MATH.md` §16: signs of `orient2d` triangles and `orient3d` tetrahedra computed
/// by exact predicates (§8) are invariant under rigid motions.
///
/// # Единицы / Units
/// Биты и хеш безразмерны. / Bits and hash are dimensionless.
#[derive(Clone, Debug)]
pub struct BranchSignature {
    /// Биты подписи (формат — в шапке файла). / Signature bits (format in the file header).
    pub bits: BitSet,
    /// Маска вырожденных ориентаций: точный ноль, знак не определён.
    /// Mask of degenerate orientations: exact zero, the sign is undefined.
    pub degenerate: BitSet,
    /// Хеш битов, не зависит от значений координат. / Hash of bits, independent of coordinate values.
    pub hash: u64,
}

/// Построить подпись конфигурации.
/// Compute the configuration signature.
///
/// # Математика / Math
/// `MATH.md` §16: бит = знак ориентации; `MATH.md` §8: знак гарантированно верен
/// (адаптивные предикаты). Порядок сущностей — по началу диапазона раскладки,
/// при равенстве — по `EntityId` (полный ключ, детерминизм D-016).
/// `MATH.md` §16: a bit is an orientation sign; `MATH.md` §8: the sign is guaranteed
/// correct (adaptive predicates). Entity order is by layout range start, ties by
/// `EntityId` (full key, determinism D-016).
///
/// # Единицы / Units
/// Безразмерные параметры модели. / Dimensionless model parameters.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: неконечные параметры дают нулевой вклад соответствующего бита.
/// Returns no errors: non-finite parameters contribute a zero bit.
///
/// # Сложность / Complexity
/// O(n log n) на сортировку плюс O(n) предикатов; без рекурсии.
/// O(n log n) sorting plus O(n) predicates; no recursion.
pub fn compute_signature<'a>(
    entities: impl IntoIterator<Item = (EntityId, &'a dyn Entity, &'a [f64])>,
    layout: &ParamLayout,
) -> BranchSignature {
    let mut items: Vec<(usize, EntityId, EntityKind, Vec<f64>)> = Vec::new();
    for (e, ent, p) in entities {
        let start = layout.entity_range(e).start;
        let take = ent.param_count().min(p.len()).min(ANCHOR_MAX);
        let mut anchor = Vec::with_capacity(take);
        for i in 0..take {
            let v = match p.get(i) {
                Some(&v) if v.is_finite() => v,
                _ => 0.0,
            };
            anchor.push(v);
        }
        items.push((start, e, ent.kind(), anchor));
    }
    items.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut a2: Vec<Vec2> = Vec::with_capacity(items.len());
    let mut a3: Vec<Vec3> = Vec::with_capacity(items.len());
    for (_, _, kind, anchor) in items.iter() {
        let x = anchor.first().copied().unwrap_or(0.0);
        let y = anchor.get(1).copied().unwrap_or(0.0);
        if is_2d_kind(*kind) {
            if anchor.len() >= 2 {
                a2.push(Vec2::new(x, y));
            }
        } else if anchor.len() >= ANCHOR_MAX {
            let z = anchor.get(2).copied().unwrap_or(0.0);
            a3.push(Vec3::new(x, y, z));
        }
    }

    let n2 = a2.len().saturating_sub(2);
    let n3 = a3.len().saturating_sub(ANCHOR_MAX);
    let total = HEADER_BITS.saturating_add(n2).saturating_add(n3);
    let mut bits = BitSet::with_len(total);
    let mut degenerate = BitSet::with_len(total);
    write_header(&mut bits, n2 as u32);

    for i in 0..n2 {
        let p = match a2.get(i) {
            Some(&p) => p,
            None => continue,
        };
        let q = match a2.get(i.saturating_add(1)) {
            Some(&q) => q,
            None => continue,
        };
        let r = match a2.get(i.saturating_add(2)) {
            Some(&r) => r,
            None => continue,
        };
        let idx = HEADER_BITS.saturating_add(i);
        match orient2d_sign(p, q, r) {
            Sign::Pos => bits.set(idx),
            Sign::Neg => {}
            Sign::Zero => degenerate.set(idx),
        }
    }
    for i in 0..n3 {
        let p = match a3.get(i) {
            Some(&p) => p,
            None => continue,
        };
        let q = match a3.get(i.saturating_add(1)) {
            Some(&q) => q,
            None => continue,
        };
        let r = match a3.get(i.saturating_add(2)) {
            Some(&r) => r,
            None => continue,
        };
        let s = match a3.get(i.saturating_add(ANCHOR_MAX)) {
            Some(&s) => s,
            None => continue,
        };
        let idx = HEADER_BITS.saturating_add(n2).saturating_add(i);
        match orient3d_sign(p, q, r, s) {
            Sign::Pos => bits.set(idx),
            Sign::Neg => {}
            Sign::Zero => degenerate.set(idx),
        }
    }

    let hash = hash_bits(&bits);
    BranchSignature {
        bits,
        degenerate,
        hash,
    }
}

/// Плоский вид сущности: её якорь задан двумя координатами плоскости.
/// A planar entity kind: its anchor is given by two plane coordinates.
fn is_2d_kind(kind: EntityKind) -> bool {
    matches!(
        kind,
        EntityKind::Point
            | EntityKind::Line
            | EntityKind::Circle
            | EntityKind::Arc
            | EntityKind::Ellipse2
            | EntityKind::EllipticArc2
            | EntityKind::Conic2
            | EntityKind::Bezier2
            | EntityKind::BSpline
            | EntityKind::Nurbs2
            | EntityKind::Offset2
    )
}

/// Индексы различающихся битов двух подписей.
/// Indices of differing bits of two signatures.
///
/// # Математика / Math
/// `MATH.md` §16: «подпись до ≠ после» — поштучное сравнение битов.
/// `MATH.md` §16: "signature before ≠ after" — bit-wise comparison.
///
/// # Единицы / Units
/// Индексы безразмерны. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: отсутствующие биты более короткой подписи считаются нулями.
/// Returns no errors: missing bits of the shorter signature are treated as zeros.
///
/// # Сложность / Complexity
/// O(max(len)), порядок индексов возрастающий. / O(max(len)), ascending indices.
pub fn signatures_differ(a: &BranchSignature, b: &BranchSignature) -> Vec<usize> {
    let n = a.bits.len().max(b.bits.len());
    let mut out = Vec::new();
    for i in 0..n {
        // Вырожденная ориентация в любой из подписей знака не имеет: переворота нет.
        // A degenerate orientation in either signature has no sign: no flip.
        if bit_at(&a.degenerate, i) || bit_at(&b.degenerate, i) {
            continue;
        }
        if bit_at(&a.bits, i) != bit_at(&b.bits, i) {
            out.push(i);
        }
    }
    out
}

/// Безопасное чтение бита. / Safe bit read.
pub(crate) fn bit_at(bits: &BitSet, i: usize) -> bool {
    i < bits.len() && bits.contains(i)
}

/// Запись заголовка (число 2D-битов, старший бит первый).
/// Header write (number of 2D bits, most significant first).
pub(crate) fn write_header(bits: &mut BitSet, n2: u32) {
    for k in 0..HEADER_BITS {
        let shift = HEADER_BITS.saturating_sub(1).saturating_sub(k);
        if (n2 >> shift) & 1 == 1 {
            bits.set(k);
        }
    }
}

/// Чтение заголовка. / Header read.
pub(crate) fn read_header(bits: &BitSet) -> u32 {
    let mut n: u32 = 0;
    for k in 0..HEADER_BITS {
        n <<= 1;
        if bit_at(bits, k) {
            n |= 1;
        }
    }
    n
}

/// Хеш битов подписи (FNV-1a). / Signature bit hash (FNV-1a).
pub(crate) fn hash_bits(bits: &BitSet) -> u64 {
    let mut h = FNV_OFFSET;
    h = mix(h, bits.len() as u64);
    for i in 0..bits.len() {
        h = mix(h, u64::from(bit_at(bits, i)));
    }
    h
}

/// Смешивание одного слова в FNV-1a. / Mixing one word into FNV-1a.
fn mix(mut h: u64, v: u64) -> u64 {
    for b in v.to_le_bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(FNV_PRIME);
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    fn signature(n2: u32, values: &[bool]) -> BranchSignature {
        let total = HEADER_BITS.saturating_add(values.len());
        let mut bits = BitSet::with_len(total);
        write_header(&mut bits, n2);
        for (i, &v) in values.iter().enumerate() {
            if v {
                bits.set(HEADER_BITS.saturating_add(i));
            }
        }
        let degenerate = BitSet::with_len(total);
        let hash = hash_bits(&bits);
        BranchSignature {
            bits,
            degenerate,
            hash,
        }
    }

    #[test]
    fn degenerate_orientation_is_not_a_flip() {
        let a = signature(2, &[true, false]);
        let mut b = signature(2, &[false, false]);
        // В «после» знак вырожден (точный ноль): переворота быть не может.
        // In the "after" signature the sign is degenerate (exact zero): no flip.
        b.degenerate.set(HEADER_BITS);
        assert!(signatures_differ(&a, &b).is_empty());
    }

    #[test]
    fn three_dimensional_entities_have_no_2d_bits() {
        use ogcs_core::{Arena, EntityTag};
        use ogcs_geometry::{Direction3, ParamLayout, Point3};
        let mut arena = Arena::<EntityTag>::new();
        let ids: Vec<EntityId> = (0..5).map(|_| arena.insert(EntityTag)).collect();
        let dir: EntityId = arena.insert(EntityTag);
        let zeros = [0.0f64; 3];
        let mut items: Vec<(EntityId, &dyn Entity, &[f64])> = Vec::new();
        for &id in ids.iter() {
            items.push((id, &Point3, &zeros));
        }
        items.push((dir, &Direction3, &zeros));
        let layout = ParamLayout::build(items.iter().map(|(id, e, _)| (*id, *e)));
        let sig = compute_signature(items, &layout);
        // Только orient3d: 3D-точки не вносят 2D-битов, Direction3 пропущен.
        // orient3d only: 3D points contribute no 2D bits, Direction3 is skipped.
        assert_eq!(read_header(&sig.bits), 0);
        assert_eq!(sig.bits.len(), HEADER_BITS + 2);
    }

    #[test]
    fn planar_entities_keep_orient2d_bits() {
        use ogcs_core::{Arena, EntityTag};
        use ogcs_geometry::{ParamLayout, Point2};
        let mut arena = Arena::<EntityTag>::new();
        let ids: Vec<EntityId> = (0..3).map(|_| arena.insert(EntityTag)).collect();
        let pts = [[0.0f64, 0.0], [1.0, 0.0], [0.0, 1.0]];
        let items: Vec<(EntityId, &dyn Entity, &[f64])> = ids
            .iter()
            .zip(pts.iter())
            .map(|(&id, p)| (id, &Point2 as &dyn Entity, p.as_slice()))
            .collect();
        let layout = ParamLayout::build(items.iter().map(|(id, e, _)| (*id, *e)));
        let sig = compute_signature(items, &layout);
        assert_eq!(read_header(&sig.bits), 1);
        assert_eq!(sig.bits.len(), HEADER_BITS + 1);
        assert!(!sig.degenerate.contains(HEADER_BITS));
    }

    #[test]
    fn header_round_trips() {
        let s = signature(7, &[true, false, true]);
        assert_eq!(read_header(&s.bits), 7);
        assert_eq!(s.bits.len(), HEADER_BITS + 3);
    }

    #[test]
    fn identical_signatures_do_not_differ() {
        let a = signature(2, &[true, false, true]);
        let b = signature(2, &[true, false, true]);
        assert!(signatures_differ(&a, &b).is_empty());
        assert_eq!(a.hash, b.hash);
    }

    #[test]
    fn differing_bit_is_reported_ascending() {
        let a = signature(2, &[true, false, true]);
        let b = signature(2, &[false, false, true]);
        let d = signatures_differ(&a, &b);
        assert_eq!(d, vec![HEADER_BITS]);
        assert_ne!(a.hash, b.hash);
    }

    #[test]
    fn shorter_signature_missing_bits_are_zeros() {
        let a = signature(1, &[true]);
        let b = signature(1, &[]);
        let d = signatures_differ(&a, &b);
        assert_eq!(d, vec![HEADER_BITS]);
    }

    #[test]
    fn bit_read_is_bounds_safe() {
        let s = signature(0, &[]);
        assert!(!bit_at(&s.bits, usize::MAX));
    }
}
