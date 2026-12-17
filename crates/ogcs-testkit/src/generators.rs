// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-testkit (уровень 8)
// Файл   : src/generators.rs
// Назначение: seeded-генераторы корректных эскизов и сборок как стратегии
//             proptest; приватный детерминированный ГПСЧ SplitMix64.
// Purpose   : seeded generators of valid sketches and assemblies as proptest
//             strategies; a private deterministic SplitMix64 PRNG.
//
// Математика: MATH.md §2 (параметризации), §4 (невязки), §7 (кватернионы),
//             §14 (жёсткость Ламана), §15 (пересечение окружностей)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Генераторы детерминированы: вся случайность берётся из seeded ГПСЧ, либо из
//! seeded RNG proptest, никаких часов, сети и порядка итерации хеш-таблиц.
//! Generators are deterministic: all randomness comes from a seeded PRNG or from
//! proptest's seeded RNG; no clocks, network or hash-table iteration order.

use crate::fixtures::{
    add_circle, add_frame3, add_line, add_point, add_point3, coincident, coincident3, concentric,
    dist2, distance, distance3, equal_length, fix_point, horizontal, parallel, perpendicular,
    point_on_circle, point_on_line, radius, vertical, MIN_LINE_LEN, MIN_RADIUS, TAU,
};
use ogcs_core::{ConstraintId, EntityId};
use ogcs_math::Vec2;
use ogcs_model::Model;
use proptest::prelude::{any, Strategy};

/// Верхняя граница числа сущностей в генерируемом эскизе: тесты обязаны быть
/// быстрыми, а оракул DOF плотный (`MATH.md` §19).
/// Upper bound on entities in a generated sketch: tests must stay fast and the
/// DOF oracle is dense (`MATH.md` §19).
const MAX_GENERATED_ENTITIES: usize = 512;

/// Верхняя граница числа тел в генерируемой сборке.
/// Upper bound on bodies in a generated assembly.
const MAX_GENERATED_BODIES: usize = 64;

/// Диапазон координат генерируемых моделей: умеренная обусловленность.
/// Coordinate range of generated models: moderate conditioning.
const COORD_LIMIT: f64 = 100.0;

/// Верхняя граница радиуса. / Upper bound of a radius.
const RADIUS_LIMIT: f64 = 50.0;

/// Относительная добавка к размерным значениям «произвольного» эскиза:
/// делает часть ограничений несовместными (проверка конфликтных путей).
/// Relative perturbation of dimensional values in an "arbitrary" sketch:
/// makes some constraints inconsistent (exercises conflict paths).
const VALUE_JITTER: f64 = 0.2;

/// Сдвиг состояния SplitMix64 (золотое сечение, Steele et al., 2014).
/// SplitMix64 state increment (golden ratio, Steele et al., 2014).
const SPLITMIX_INCREMENT: u64 = 0x9E37_79B9_7F4A_7C15;
/// Первый множитель перемешивания SplitMix64. / First SplitMix64 mixer.
const SPLITMIX_MIX1: u64 = 0xBF58_476D_1CE4_E5B9;
/// Второй множитель перемешивания SplitMix64. / Second SplitMix64 mixer.
const SPLITMIX_MIX2: u64 = 0x94D0_49BB_1331_11EB;
/// Сдвиги перемешивания SplitMix64. / SplitMix64 mixing shifts.
const SPLITMIX_SHIFT_A: u32 = 30;
const SPLITMIX_SHIFT_B: u32 = 27;
const SPLITMIX_SHIFT_C: u32 = 31;
/// Сдвиг к 53 мантиссным битам и 2^53 для равномерного [0, 1).
/// Shift to 53 mantissa bits and 2^53 for a uniform [0, 1).
const MANTISSA_SHIFT: u32 = 11;
const TWO_POW_53: f64 = 9_007_199_254_740_992.0;

/// Детерминированный ГПСЧ SplitMix64: только seeded, без внешнего состояния.
/// Deterministic SplitMix64 PRNG: seeded only, no ambient state.
pub(crate) struct Rng64 {
    state: u64,
}

impl Rng64 {
    /// Создаёт генератор с фиксированным зерном. / Creates a fixed-seed generator.
    pub(crate) fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// Следующее 64-битное слово. / Next 64-bit word.
    pub(crate) fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(SPLITMIX_INCREMENT);
        let mut z = self.state;
        z = (z ^ (z >> SPLITMIX_SHIFT_A)).wrapping_mul(SPLITMIX_MIX1);
        z = (z ^ (z >> SPLITMIX_SHIFT_B)).wrapping_mul(SPLITMIX_MIX2);
        z ^ (z >> SPLITMIX_SHIFT_C)
    }

    /// Равномерное значение в `[0, 1)`. / Uniform value in `[0, 1)`.
    pub(crate) fn unit(&mut self) -> f64 {
        ((self.next_u64() >> MANTISSA_SHIFT) as f64) / TWO_POW_53
    }

    /// Равномерное значение в `[lo, hi)`. / Uniform value in `[lo, hi)`.
    pub(crate) fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }

    /// Индекс в `[0, n)`; при `n == 0` возвращает 0 (вызывающий проверяет пустоту).
    /// Index in `[0, n)`; returns 0 for `n == 0` (the caller checks emptiness).
    pub(crate) fn below(&mut self, n: usize) -> usize {
        if n == 0 {
            return 0;
        }
        (self.next_u64() % (n as u64)) as usize
    }
}

/// Случайный корректный эскиз: сущности 2D и применимые ограничения.
/// A random valid sketch: 2D entities and applicable constraints.
///
/// # Математика / Math
/// `MATH.md` §2 — параметризации, §4 — формулировки невязок. Значения размерных
/// ограничений возмущаются, поэтому модель может быть пере-/недоопределённой,
/// но остаётся валидной (нет висячих ссылок и NaN).
/// `MATH.md` §2 — parameterisations, §4 — residual forms. Dimensional values are
/// perturbed, so the model may be over-/under-constrained yet stays valid
/// (no dangling references, no NaN).
///
/// # Единицы / Units
/// Безразмерные внутренние единицы. / Dimensionless internal units.
///
/// # Ошибки / Errors
/// Не возвращает ошибок: модель строится по построению валидной.
/// Returns no errors: the model is valid by construction.
///
/// # Сложность / Complexity
/// `O(max_entities)`; итеративно, без рекурсии. / `O(max_entities)`; iterative.
pub fn arbitrary_sketch(max_entities: usize) -> impl Strategy<Value = Model> {
    let cap = max_entities.min(MAX_GENERATED_ENTITIES);
    (0usize..=cap, any::<u64>()).prop_map(|(n, seed)| build_sketch(seed, n))
}

/// Хорошо определённый эскиз из `n` сущностей: DOF = 0 при любом зерне.
/// A well-constrained sketch of `n` entities: DOF = 0 for any seed.
///
/// # Математика / Math
/// `MATH.md` §14 (Ламан): точки на окружности, две закреплены, каждая следующая
/// привязана двумя расстояниями к первым двум — остов `|E| = 2|V| − 3` плюс
/// два закрепления. Три различные точки на окружности не коллинеарны, поэтому
/// якобиан невырожден.
/// `MATH.md` §14 (Laman): points on a circle, two pinned, every further point
/// tied by two distances to the first two — a spanning `|E| = 2|V| − 3` graph
/// plus two pins. Three distinct points on a circle are never collinear, so the
/// Jacobian is non-singular.
///
/// # Единицы / Units
/// Безразмерные; расстояния вычисляются из стартовой конфигурации.
/// Dimensionless; distances are computed from the start configuration.
///
/// # Ошибки / Errors
/// Не возвращает ошибок. / Returns no errors.
///
/// # Сложность / Complexity
/// `O(n)`; итеративно. / `O(n)`; iterative.
pub fn well_constrained_sketch(n: usize) -> impl Strategy<Value = Model> {
    let count = n.min(MAX_GENERATED_ENTITIES);
    any::<u64>().prop_map(move |seed| build_well_constrained(seed, count))
}

/// Случайная корректная сборка: кадры тел и точки привязки, шарнирные связи.
/// A random valid assembly: body frames and attachment points, spherical joints.
///
/// # Математика / Math
/// `MATH.md` §2 (Frame3 = перенос + кватернион), §5 (`Coincident3`, `Distance3`),
/// §7 (единичный кватернион). Упрощение: тела представлены кадрами `Frame3` и
/// точками `Point3`; жёсткая привязка точек к телу требует API `Body`, не
/// зафиксированного в контрактах, поэтому точки независимы.
/// `MATH.md` §2 (Frame3 = translation + quaternion), §5 (`Coincident3`,
/// `Distance3`), §7 (unit quaternion). Simplification: bodies are represented by
/// `Frame3` placements and `Point3` attachments; rigid point-to-body binding
/// needs the `Body` API which is not fixed in the contracts, so points are free.
///
/// # Единицы / Units
/// Безразмерные; кватернионы нормированы. / Dimensionless; quaternions normalised.
///
/// # Ошибки / Errors
/// Не возвращает ошибок. / Returns no errors.
///
/// # Сложность / Complexity
/// `O(max_bodies)`; итеративно. / `O(max_bodies)`; iterative.
pub fn arbitrary_assembly(max_bodies: usize) -> impl Strategy<Value = Model> {
    let cap = max_bodies.min(MAX_GENERATED_BODIES);
    (0usize..=cap, any::<u64>()).prop_map(|(b, seed)| build_assembly(seed, b))
}

/// Строит произвольный эскиз по зерну. / Builds an arbitrary sketch from a seed.
fn build_sketch(seed: u64, n: usize) -> Model {
    let mut rng = Rng64::new(seed);
    let mut m = Model::new();
    let mut points: Vec<EntityId> = Vec::with_capacity(n);
    let mut lines: Vec<EntityId> = Vec::with_capacity(n);
    let mut circles: Vec<EntityId> = Vec::with_capacity(n);
    let mut coords: Vec<Vec2> = Vec::with_capacity(n);

    for _ in 0..n {
        let p = random_point(&mut rng);
        match rng.below(3) {
            0 => {
                points.push(add_point(&mut m, p));
                coords.push(p);
            }
            1 => {
                let q = Vec2::new(
                    p.x + rng.range(MIN_LINE_LEN, COORD_LIMIT),
                    p.y + rng.range(MIN_LINE_LEN, COORD_LIMIT),
                );
                lines.push(add_line(&mut m, p, q));
            }
            _ => {
                circles.push(add_circle(&mut m, p, rng.range(MIN_RADIUS, RADIUS_LIMIT)));
            }
        }
    }

    // Применимые операции: список строится один раз, вне цикла.
    // Applicable operations: the list is built once, outside the loop.
    let mut ops: Vec<u8> = Vec::with_capacity(11);
    if points.len() >= 2 {
        ops.push(0);
        ops.push(1);
    }
    if !lines.is_empty() {
        ops.push(2);
        ops.push(3);
    }
    if lines.len() >= 2 {
        ops.push(4);
        ops.push(5);
        ops.push(9);
    }
    if !points.is_empty() && !lines.is_empty() {
        ops.push(6);
    }
    if !points.is_empty() && !circles.is_empty() {
        ops.push(7);
    }
    if !circles.is_empty() {
        ops.push(8);
    }
    if circles.len() >= 2 {
        ops.push(10);
    }

    let budget = n.saturating_mul(2);
    for _ in 0..budget {
        if ops.is_empty() {
            break;
        }
        let op = ops.get(rng.below(ops.len())).copied().unwrap_or(0);
        match op {
            0 => {
                if let (Some(a), Some(b)) = (pick(&points, &mut rng), pick(&points, &mut rng)) {
                    coincident(&mut m, a, b);
                }
            }
            1 => {
                if let (Some(ia), Some(ib)) = (pick(&points, &mut rng), pick(&points, &mut rng)) {
                    let d = point_distance(&m, ia, ib) * (1.0 + rng.range(-VALUE_JITTER, VALUE_JITTER));
                    distance(&mut m, ia, ib, d);
                }
            }
            2 => {
                if let Some(l) = pick(&lines, &mut rng) {
                    horizontal(&mut m, l);
                }
            }
            3 => {
                if let Some(l) = pick(&lines, &mut rng) {
                    vertical(&mut m, l);
                }
            }
            4 => {
                if let (Some(a), Some(b)) = (pick(&lines, &mut rng), pick(&lines, &mut rng)) {
                    parallel(&mut m, a, b);
                }
            }
            5 => {
                if let (Some(a), Some(b)) = (pick(&lines, &mut rng), pick(&lines, &mut rng)) {
                    perpendicular(&mut m, a, b);
                }
            }
            6 => {
                if let (Some(p), Some(l)) = (pick(&points, &mut rng), pick(&lines, &mut rng)) {
                    point_on_line(&mut m, p, l);
                }
            }
            7 => {
                if let (Some(p), Some(c)) = (pick(&points, &mut rng), pick(&circles, &mut rng)) {
                    point_on_circle(&mut m, p, c);
                }
            }
            8 => {
                if let Some(c) = pick(&circles, &mut rng) {
                    let r = circle_radius(&m, c) * (1.0 + rng.range(-VALUE_JITTER, VALUE_JITTER));
                    radius(&mut m, c, r.max(MIN_RADIUS));
                }
            }
            9 => {
                if let (Some(a), Some(b)) = (pick(&lines, &mut rng), pick(&lines, &mut rng)) {
                    equal_length(&mut m, a, b);
                }
            }
            _ => {
                if let (Some(a), Some(b)) = (pick(&circles, &mut rng), pick(&circles, &mut rng)) {
                    concentric(&mut m, a, b);
                }
            }
        }
    }
    let _ = coords.len();
    m
}

/// Строит хорошо определённый эскиз по зерну.
/// Builds a well-constrained sketch from a seed.
fn build_well_constrained(seed: u64, n: usize) -> Model {
    let mut rng = Rng64::new(seed);
    let mut m = Model::new();
    if n == 0 {
        return m;
    }
    let r = rng.range(RADIUS_LIMIT * 0.1, RADIUS_LIMIT);
    let phase = rng.range(0.0, TAU);
    let mut ids: Vec<EntityId> = Vec::with_capacity(n);
    let mut pts: Vec<Vec2> = Vec::with_capacity(n);
    for i in 0..n {
        let t = phase + TAU * (i as f64) / (n as f64);
        let p = Vec2::new(r * t.cos(), r * t.sin());
        ids.push(add_point(&mut m, p));
        pts.push(p);
    }
    for (i, id) in ids.iter().enumerate() {
        let Some(&p) = pts.get(i) else { continue };
        if i < 2 {
            fix_point(&mut m, *id, p);
            continue;
        }
        let (Some(&a), Some(&b), Some(&ia), Some(&ib)) =
            (pts.first(), pts.get(1), ids.first(), ids.get(1))
        else {
            continue;
        };
        distance(&mut m, *id, ia, dist2(p, a));
        distance(&mut m, *id, ib, dist2(p, b));
    }
    m
}

/// Строит сборку по зерну. / Builds an assembly from a seed.
fn build_assembly(seed: u64, bodies: usize) -> Model {
    let mut rng = Rng64::new(seed);
    let mut m = Model::new();
    let mut anchors: Vec<EntityId> = Vec::with_capacity(bodies.saturating_mul(2));
    let mut positions: Vec<[f64; 3]> = Vec::with_capacity(bodies.saturating_mul(2));

    for _ in 0..bodies {
        let t = [
            rng.range(-COORD_LIMIT, COORD_LIMIT),
            rng.range(-COORD_LIMIT, COORD_LIMIT),
            rng.range(-COORD_LIMIT, COORD_LIMIT),
        ];
        let q = random_quaternion(&mut rng);
        add_frame3(&mut m, t, q);

        let joint = [
            rng.range(-COORD_LIMIT, COORD_LIMIT),
            rng.range(-COORD_LIMIT, COORD_LIMIT),
            rng.range(-COORD_LIMIT, COORD_LIMIT),
        ];
        let local = [
            joint[0] + rng.range(MIN_LINE_LEN, COORD_LIMIT),
            joint[1] + rng.range(MIN_LINE_LEN, COORD_LIMIT),
            joint[2] + rng.range(MIN_LINE_LEN, COORD_LIMIT),
        ];
        anchors.push(add_point3(&mut m, joint));
        positions.push(joint);
        anchors.push(add_point3(&mut m, local));
        positions.push(local);
    }

    // Шарнирные связи: тело i соединяется с ранее созданным телом j < i.
    // Spherical joints: body i is linked to a previously created body j < i.
    let mut i = 1usize;
    while i < bodies {
        let j = rng.below(i);
        let a = i.saturating_mul(2);
        let b = j.saturating_mul(2);
        if let (Some(&ia), Some(&ib)) = (anchors.get(a), anchors.get(b)) {
            coincident3(&mut m, ia, ib);
        }
        let a1 = a.saturating_add(1);
        let b1 = b.saturating_add(1);
        if let (Some(&ia), Some(&ib), Some(&pa), Some(&pb)) = (
            anchors.get(a1),
            anchors.get(b1),
            positions.get(a1),
            positions.get(b1),
        ) {
            let d = (pa[0] - pb[0])
                .hypot(pa[1] - pb[1])
                .hypot(pa[2] - pb[2]);
            distance3(&mut m, ia, ib, d);
        }
        i = i.saturating_add(1);
    }
    m
}

/// Случайная точка в допустимом квадрате. / Random point in the allowed square.
fn random_point(rng: &mut Rng64) -> Vec2 {
    Vec2::new(
        rng.range(-COORD_LIMIT, COORD_LIMIT),
        rng.range(-COORD_LIMIT, COORD_LIMIT),
    )
}

/// Случайный единичный кватернион (`MATH.md` §7).
/// Random unit quaternion (`MATH.md` §7).
fn random_quaternion(rng: &mut Rng64) -> [f64; 4] {
    let axis = [
        rng.range(-1.0, 1.0),
        rng.range(-1.0, 1.0),
        rng.range(-1.0, 1.0),
    ];
    let n = axis[0].hypot(axis[1]).hypot(axis[2]);
    if !(n > crate::fixtures::EPS_GUARD) {
        return [1.0, 0.0, 0.0, 0.0];
    }
    let half = 0.5 * rng.range(0.0, TAU);
    let s = half.sin();
    [
        half.cos(),
        s * axis[0] / n,
        s * axis[1] / n,
        s * axis[2] / n,
    ]
}

/// Выбирает случайный элемент; `None` для пустого среза.
/// Picks a random element; `None` for an empty slice.
fn pick<T: Copy>(v: &[T], rng: &mut Rng64) -> Option<T> {
    if v.is_empty() {
        return None;
    }
    v.get(rng.below(v.len())).copied()
}

/// Расстояние между двумя точечными сущностями модели.
/// Distance between two point entities of the model.
fn point_distance(m: &Model, a: EntityId, b: EntityId) -> f64 {
    let x = m.params();
    let (Ok(pa), Ok(pb)) = (
        crate::fixtures::param_slice(m, x, a),
        crate::fixtures::param_slice(m, x, b),
    ) else {
        return MIN_LINE_LEN;
    };
    let (Some(&ax), Some(&ay), Some(&bx), Some(&by)) =
        (pa.first(), pa.get(1), pb.first(), pb.get(1))
    else {
        return MIN_LINE_LEN;
    };
    dist2(Vec2::new(ax, ay), Vec2::new(bx, by)).max(MIN_LINE_LEN)
}

/// Радиус окружности модели. / Radius of a model circle.
fn circle_radius(m: &Model, c: EntityId) -> f64 {
    let x = m.params();
    let Ok(p) = crate::fixtures::param_slice(m, x, c) else {
        return MIN_RADIUS;
    };
    p.get(2).copied().unwrap_or(MIN_RADIUS).max(MIN_RADIUS)
}

/// Тип ограничения для журнала генератора не нужен; идентификаторы возвращаются
/// моделью. Пустая заглушка не требуется. / No constraint-kind journal is needed;
/// identifiers are returned by the model. No placeholder is required.
#[allow(dead_code)]
type GeneratedConstraint = ConstraintId;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assert::assert_dof;
    use crate::fixtures::scale_of;
    use crate::oracle::residual_norm_high_precision;
    use proptest::strategy::ValueTree;
    use proptest::test_runner::TestRunner;

    const REL_TOL: f64 = 1e-9;

    #[test]
    fn rng_is_reproducible_for_fixed_seed() {
        let mut a = Rng64::new(42);
        let mut b = Rng64::new(42);
        for _ in 0..64 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
    }

    #[test]
    fn rng_unit_stays_in_range() {
        let mut r = Rng64::new(7);
        for _ in 0..256 {
            let v = r.unit();
            assert!((0.0..1.0).contains(&v), "v={v}");
        }
        assert_eq!(r.below(0), 0);
    }

    #[test]
    fn well_constrained_sketch_has_zero_dof() {
        for n in [0usize, 1, 2, 3, 6, 9, 12] {
            let m = build_well_constrained(1234, n);
            assert_dof(&m, 0);
        }
    }

    #[test]
    fn well_constrained_sketch_is_consistent() {
        let m = build_well_constrained(99, 10);
        let x = m.params().to_vec();
        let s = scale_of(&m, &x);
        let n = residual_norm_high_precision(&m, &x);
        assert!(n <= REL_TOL * s, "norm={n}, scale={s}");
    }

    #[test]
    fn arbitrary_sketch_respects_entity_cap() {
        for cap in [0usize, 1, 5, 20] {
            let m = build_sketch(555, cap);
            assert!(m.entity_ids().count() <= cap);
            assert!(m.params().iter().all(|v| v.is_finite()));
        }
    }

    #[test]
    fn arbitrary_assembly_has_finite_parameters() {
        let m = build_assembly(31, 5);
        assert!(m.params().iter().all(|v| v.is_finite()));
        assert_eq!(m.entity_ids().count(), 15);
    }

    #[test]
    fn strategies_are_deterministic_for_fixed_rng() {
        let s = well_constrained_sketch(5);
        let mut r1 = TestRunner::deterministic();
        let mut r2 = TestRunner::deterministic();
        let m1 = s.new_tree(&mut r1).unwrap().current();
        let m2 = s.new_tree(&mut r2).unwrap().current();
        let b1: Vec<u64> = m1.params().iter().map(|v| v.to_bits()).collect();
        let b2: Vec<u64> = m2.params().iter().map(|v| v.to_bits()).collect();
        assert_eq!(b1, b2);
    }

    #[test]
    fn assembly_strategy_respects_body_cap() {
        let s = arbitrary_assembly(3);
        let mut r = TestRunner::deterministic();
        let m = s.new_tree(&mut r).unwrap().current();
        assert!(m.entity_ids().count() <= 9);
    }
}
