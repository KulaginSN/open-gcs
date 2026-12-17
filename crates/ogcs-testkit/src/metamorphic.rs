// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-testkit (уровень 8)
// Файл   : src/metamorphic.rs
// Назначение: преобразования модели, не меняющие существо решения: поворот,
//             перенос, масштабирование и перестановка ограничений.
// Purpose   : model transforms that preserve the existence of a solution:
//             rotation, translation, scaling and constraint permutation.
//
// Математика: MATH.md §2 (параметризации), §7 (кватернионы, нормировка),
//             §16 (инварианты ветви)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! # Область применимости / Scope
//!
//! Поддержаны виды `Point2`, `Line2`, `Circle2`, `Arc2`, `Point3`, `Frame3`;
//! поворот 3D выполняется вокруг оси Z. Сущности с локальными картами
//! (`Direction3`, `Plane3`) не изменяются — применять к 2D-эскизам и сборкам
//! из точек и кадров.
//! Supported kinds are `Point2`, `Line2`, `Circle2`, `Arc2`, `Point3`, `Frame3`;
//! 3D rotation is about the Z axis. Entities with local charts (`Direction3`,
//! `Plane3`) are left unchanged — use with 2D sketches and point/frame assemblies.
//!
//! Поворот и перенос сохраняют невязки только инвариантных ограничений:
//! `Horizontal`/`Vertical` и `Fix` привязаны к абсолютной системе координат.
//! Rotation and translation preserve residuals of invariant constraints only:
//! `Horizontal`/`Vertical` and `Fix` are tied to the absolute frame.

use crate::fixtures::{entity_kind, EPS_GUARD};
use crate::generators::Rng64;
use ogcs_geometry::EntityKind;
use ogcs_math::Vec2;
use ogcs_model::Model;

/// Аффинное преобразование координат: `p' = k·R(angle)·p + t`.
/// Affine coordinate transform: `p' = k·R(angle)·p + t`.
struct Xform {
    c: f64,
    s: f64,
    k: f64,
    tx: f64,
    ty: f64,
    angle: f64,
}

/// Поворот модели вокруг начала координат (3D — вокруг оси Z).
/// Rotates the model about the origin (3D — about the Z axis).
///
/// # Математика / Math
/// `MATH.md` §7: кадр обновляется левым умножением `q ← q_z(a) ⊗ q` с
/// последующей нормировкой; координаты — `R(a)·p`.
/// `MATH.md` §7: a frame is updated by left multiplication `q ← q_z(a) ⊗ q`
/// followed by normalisation; coordinates use `R(a)·p`.
///
/// # Единицы / Units
/// `a` — радианы; координаты безразмерные. / `a` in radians; coordinates dimensionless.
///
/// # Ошибки / Errors
/// Паник нет; неконечный угол даёт тождественное преобразование.
/// No panics; a non-finite angle yields the identity transform.
///
/// # Вырождения / Degeneracies
/// Нулевой угол — побитово тождественное преобразование.
/// A zero angle is a bitwise identity transform.
///
/// # Сложность / Complexity
/// `O(число параметров)`; итеративно, одна аллокация списка диапазонов.
/// `O(parameter count)`; iterative, one allocation for the span list.
pub fn rotate(m: &Model, a: f64) -> Model {
    let mut out = m.clone();
    if !a.is_finite() || a == 0.0 {
        return out;
    }
    let t = Xform {
        c: a.cos(),
        s: a.sin(),
        k: 1.0,
        tx: 0.0,
        ty: 0.0,
        angle: a,
    };
    apply_all(&mut out, &t);
    out
}

/// Перенос модели на вектор `d` (3D — в плоскости XY).
/// Translates the model by the vector `d` (3D — in the XY plane).
///
/// # Математика / Math
/// `p' = p + d`; ориентации не меняются (`MATH.md` §7).
/// `p' = p + d`; orientations are unchanged (`MATH.md` §7).
///
/// # Единицы / Units
/// Безразмерные внутренние единицы. / Dimensionless internal units.
///
/// # Ошибки / Errors
/// Паник нет; неконечный вектор даёт тождественное преобразование.
/// No panics; a non-finite vector yields the identity transform.
///
/// # Вырождения / Degeneracies
/// Нулевой вектор — побитово тождественное преобразование.
/// A zero vector is a bitwise identity transform.
///
/// # Сложность / Complexity
/// `O(число параметров)`; итеративно. / `O(parameter count)`; iterative.
pub fn translate(m: &Model, d: Vec2) -> Model {
    let mut out = m.clone();
    if !d.x.is_finite() || !d.y.is_finite() || (d.x == 0.0 && d.y == 0.0) {
        return out;
    }
    let t = Xform {
        c: 1.0,
        s: 0.0,
        k: 1.0,
        tx: d.x,
        ty: d.y,
        angle: 0.0,
    };
    apply_all(&mut out, &t);
    out
}

/// Масштабирование модели в `k` раз: координаты, радиусы и линейные значения.
/// Scales the model by `k`: coordinates, radii and length-dimensional values.
///
/// # Математика / Math
/// `MATH.md` §1: допуски относительны масштабу, поэтому решение масштабируется
/// как `x' = k·x` для координат; углы и кватернионы не меняются.
/// `MATH.md` §1: tolerances are scale-relative, hence the solution scales as
/// `x' = k·x` for coordinates; angles and quaternions are unchanged.
///
/// # Единицы / Units
/// `k` безразмерный; линейные значения ограничений масштабируются моделью
/// (`Model::scale_lengths`), угловые — нет.
/// `k` is dimensionless; length constraint values are scaled by the model
/// (`Model::scale_lengths`), angular ones are not.
///
/// # Ошибки / Errors
/// Паник нет; `k` нулевой, неконечный или ниже `EPS_GUARD` даёт тождество.
/// No panics; a zero, non-finite or sub-`EPS_GUARD` `k` yields the identity.
///
/// # Вырождения / Degeneracies
/// Отрицательный `k` меняет хиральность — использовать с осторожностью.
/// A negative `k` flips chirality — use with care.
///
/// # Сложность / Complexity
/// `O(число параметров + число ограничений)`; итеративно.
/// `O(parameter count + constraint count)`; iterative.
pub fn scale(m: &Model, k: f64) -> Model {
    let mut out = m.clone();
    if !k.is_finite() || k.abs() <= EPS_GUARD || k == 1.0 {
        return out;
    }
    let t = Xform {
        c: 1.0,
        s: 0.0,
        k,
        tx: 0.0,
        ty: 0.0,
        angle: 0.0,
    };
    apply_all(&mut out, &t);
    // Размерные значения ограничений масштабирует модель: трейт Constraint
    // не даёт доступа к значениям (см. блок предполагаемого API в fixtures.rs).
    // Dimensional constraint values are scaled by the model: the Constraint
    // trait exposes no value accessor (see the assumed-API block in fixtures.rs).
    out.scale_lengths(k);
    out
}

/// Перестановка порядка ограничений с фиксированным зерном.
/// Permutes the constraint order with a fixed seed.
///
/// # Математика / Math
/// `MATH.md` §16 и D-016: результат решателя не должен зависеть от порядка
/// ограничений; перестановка — детерминированный Fisher–Yates на SplitMix64.
/// `MATH.md` §16 and D-016: the solver result must not depend on constraint
/// order; the permutation is a deterministic Fisher–Yates on SplitMix64.
///
/// # Единицы / Units
/// неприменимо / not applicable.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
///
/// # Вырождения / Degeneracies
/// Пустой список ограничений — тождество. / An empty constraint list is the identity.
///
/// # Сложность / Complexity
/// `O(m)`; итеративно, без рекурсии. / `O(m)`; iterative, no recursion.
pub fn permute_constraints(m: &Model, seed: u64) -> Model {
    let mut out = m.clone();
    let mut ids: Vec<_> = out.constraint_ids().collect();
    ids.sort();
    let mut rng = Rng64::new(seed);
    let mut i = ids.len();
    while i > 1 {
        let j = rng.below(i);
        ids.swap(i - 1, j);
        i -= 1;
    }
    let _ = out.reorder_constraints(&ids);
    out
}

/// Применяет преобразование ко всем поддержанным сущностям.
/// Applies the transform to every supported entity.
fn apply_all(m: &mut Model, t: &Xform) {
    // Диапазоны собираются до изменяемого заимствования параметров.
    // Spans are collected before the mutable borrow of the parameters.
    let mut spans: Vec<(EntityKind, usize, usize)> = Vec::new();
    let mut ids: Vec<_> = m.entity_ids().collect();
    ids.sort();
    for id in ids {
        let Some(kind) = entity_kind(m, id) else {
            continue;
        };
        let r = m.layout().entity_range(id);
        spans.push((kind, r.start, r.end));
    }
    let xs = m.params_mut();
    for (kind, start, end) in spans {
        let Some(ps) = xs.get_mut(start..end) else {
            continue;
        };
        apply_entity(ps, kind, t);
    }
}

/// Преобразует параметры одной сущности согласно её виду (`MATH.md` §2).
/// Transforms one entity's parameters according to its kind (`MATH.md` §2).
fn apply_entity(ps: &mut [f64], kind: EntityKind, t: &Xform) {
    match kind {
        EntityKind::Point => affine_pairs(ps, 1, t),
        EntityKind::Line => affine_pairs(ps, 2, t),
        EntityKind::Circle => {
            affine_pairs(ps, 1, t);
            scale_slot(ps, 2, t.k);
        }
        EntityKind::Arc => affine_pairs(ps, 3, t),
        EntityKind::Point3 => {
            affine_pairs(ps, 1, t);
            scale_slot(ps, 2, t.k);
        }
        EntityKind::Frame3 => {
            affine_pairs(ps, 1, t);
            scale_slot(ps, 2, t.k);
            if t.angle != 0.0 {
                spin_frame(ps, t.angle);
            }
        }
        // Виды с локальными картами не поддержаны (см. доку модуля).
        // Kinds with local charts are unsupported (see the module docs).
        _ => {}
    }
}

/// Применяет `p' = k·R·p + t` к `pairs` парам координат.
/// Applies `p' = k·R·p + t` to `pairs` coordinate pairs.
fn affine_pairs(ps: &mut [f64], pairs: usize, t: &Xform) {
    for i in 0..pairs {
        let base = i.saturating_mul(2);
        let next = base.saturating_add(1);
        let (Some(&x), Some(&y)) = (ps.get(base), ps.get(next)) else {
            continue;
        };
        let nx = t.k * (t.c * x - t.s * y) + t.tx;
        let ny = t.k * (t.s * x + t.c * y) + t.ty;
        if let Some(slot) = ps.get_mut(base) {
            *slot = nx;
        }
        if let Some(slot) = ps.get_mut(next) {
            *slot = ny;
        }
    }
}

/// Умножает один скалярный параметр (радиус, координата z).
/// Multiplies a single scalar parameter (radius, z coordinate).
fn scale_slot(ps: &mut [f64], index: usize, k: f64) {
    if k == 1.0 {
        return;
    }
    if let Some(slot) = ps.get_mut(index) {
        *slot *= k;
    }
}

/// Поворот кадра вокруг Z: `q ← normalize(q_z ⊗ q)` (`MATH.md` §7, D-015).
/// Frame rotation about Z: `q ← normalize(q_z ⊗ q)` (`MATH.md` §7, D-015).
fn spin_frame(ps: &mut [f64], angle: f64) {
    let Some(q) = ps.get_mut(3..7) else { return };
    let (Some(&w), Some(&x), Some(&y), Some(&z)) = (q.first(), q.get(1), q.get(2), q.get(3)) else {
        return;
    };
    let half = 0.5 * angle;
    let qz = [half.cos(), 0.0, 0.0, half.sin()];
    let r = quat_mul(qz, [w, x, y, z]);
    let n = r[0].hypot(r[1]).hypot(r[2]).hypot(r[3]);
    let r = if n > EPS_GUARD {
        [r[0] / n, r[1] / n, r[2] / n, r[3] / n]
    } else {
        [1.0, 0.0, 0.0, 0.0]
    };
    for (slot, value) in q.iter_mut().zip(r.iter()) {
        *slot = *value;
    }
}

/// Произведение кватернионов по Гамильтону, порядок `(w, x, y, z)`.
/// Hamilton quaternion product in `(w, x, y, z)` order.
fn quat_mul(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixtures::{add_point, distance, scale_of, triangle_345};
    use crate::oracle::residual_norm_high_precision;

    const REL: f64 = 1e-9;

    // Инвариантная к повороту и переносу модель: два точки и расстояние.
    // A rotation/translation invariant model: two points and a distance.
    fn invariant_pair() -> Model {
        let mut m = Model::new();
        let a = add_point(&mut m, Vec2::new(1.0, 2.0));
        let b = add_point(&mut m, Vec2::new(4.0, 6.0));
        distance(&mut m, a, b, 5.0);
        m
    }

    #[test]
    fn rotate_preserves_invariant_residuals() {
        let m = invariant_pair();
        let r = rotate(&m, 0.7);
        let x = r.params().to_vec();
        let s = scale_of(&r, &x);
        assert!(residual_norm_high_precision(&r, &x) <= REL * s);
    }

    #[test]
    fn translate_preserves_invariant_residuals() {
        let m = invariant_pair();
        let t = translate(&m, Vec2::new(-13.5, 40.25));
        let x = t.params().to_vec();
        let s = scale_of(&t, &x);
        assert!(residual_norm_high_precision(&t, &x) <= REL * s);
    }

    #[test]
    fn zero_transforms_are_bitwise_identity() {
        let m = triangle_345();
        let a = rotate(&m, 0.0);
        let b = translate(&m, Vec2::new(0.0, 0.0));
        let c = scale(&m, 1.0);
        let base: Vec<u64> = m.params().iter().map(|v| v.to_bits()).collect();
        for other in [a, b, c] {
            let got: Vec<u64> = other.params().iter().map(|v| v.to_bits()).collect();
            assert_eq!(base, got);
        }
    }

    #[test]
    fn rotate_back_and_forth_restores_coordinates() {
        let m = invariant_pair();
        let there = rotate(&m, 0.9);
        let back = rotate(&there, -0.9);
        for (a, b) in m.params().iter().zip(back.params().iter()) {
            assert!((a - b).abs() <= REL * (1.0 + a.abs()), "a={a}, b={b}");
        }
    }

    #[test]
    fn scale_multiplies_coordinates() {
        let m = invariant_pair();
        let s = scale(&m, 3.0);
        for (a, b) in m.params().iter().zip(s.params().iter()) {
            assert!((3.0 * a - b).abs() <= REL * (1.0 + b.abs()), "a={a}, b={b}");
        }
    }

    #[test]
    fn invalid_scale_is_identity() {
        let m = invariant_pair();
        for k in [0.0, f64::NAN, f64::INFINITY] {
            let s = scale(&m, k);
            let base: Vec<u64> = m.params().iter().map(|v| v.to_bits()).collect();
            let got: Vec<u64> = s.params().iter().map(|v| v.to_bits()).collect();
            assert_eq!(base, got);
        }
    }

    #[test]
    fn permute_constraints_preserves_geometry_and_count() {
        let m = triangle_345();
        let p = permute_constraints(&m, 17);
        assert_eq!(m.constraint_ids().count(), p.constraint_ids().count());
        let base: Vec<u64> = m.params().iter().map(|v| v.to_bits()).collect();
        let got: Vec<u64> = p.params().iter().map(|v| v.to_bits()).collect();
        assert_eq!(base, got);
    }

    #[test]
    fn permute_is_reproducible_for_fixed_seed() {
        let m = triangle_345();
        let a = permute_constraints(&m, 5);
        let b = permute_constraints(&m, 5);
        let xa: Vec<_> = a.constraint_ids().collect();
        let xb: Vec<_> = b.constraint_ids().collect();
        assert_eq!(xa, xb);
    }

    #[test]
    fn quaternion_product_is_unit_preserving() {
        let a = [0.5f64.sqrt(), 0.0, 0.0, 0.5f64.sqrt()];
        let r = quat_mul(a, a);
        let n = r[0].hypot(r[1]).hypot(r[2]).hypot(r[3]);
        assert!((n - 1.0).abs() <= 1e-12, "n={n}");
    }
}
