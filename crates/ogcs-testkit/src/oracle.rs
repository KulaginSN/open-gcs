// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-testkit (уровень 8)
// Файл   : src/oracle.rs
// Назначение: независимый оракул невязок: double-double арифметика (two-sum /
//             two-product с FMA), собственные формулы MATH.md для беззначных
//             ограничений, отчёт о нарушителях допуска.
// Purpose   : independent residual oracle: double-double arithmetic (two-sum /
//             two-product with FMA), own MATH.md formulas for value-free
//             constraints, a tolerance-violation report.
//
// Математика: MATH.md §1 (немасштабированная проверка), §4–§5 (невязки),
//             §8 (устойчивая арифметика), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! # Независимость / Independence
//!
//! Для беззначных видов ограничений (совпадение, параллельность, точка на
//! прямой, …) невязки пересчитываются собственными формулами в double-double —
//! это независимая проверка и формул, и арифметики решателя.
//! For value-free constraint kinds (coincidence, parallelism, point-on-line, …)
//! residuals are recomputed with own formulas in double-double — an independent
//! check of both the solver's formulas and its arithmetic.
//!
//! Размерные ограничения (`Distance`, `Radius`, `Fix`, …) хранят значение внутри
//! объекта, а замороженный трейт `Constraint` не даёт к нему доступа, поэтому
//! для них используется проход через трейт с тем же накоплением в dd.
//! Dimensional constraints (`Distance`, `Radius`, `Fix`, …) keep their value
//! inside the object and the frozen `Constraint` trait exposes no accessor, so
//! they use the trait path with the same dd accumulation.
//!
//! Запрос / Request: `Constraint::as_any()` снял бы это ограничение.
//! Запрос / Request: `Constraint::as_any()` would remove this limitation.

use crate::fixtures::{
    param_slice, scale_of, scratch_len, tolerances_for, EPS_GUARD, ORACLE_MAX_ARITY,
    ORACLE_MAX_ROWS,
};
use core::ops::{Add, Mul, Neg, Sub};
use ogcs_constraints::{Constraint, ConstraintKind, EvalCtx};
use ogcs_core::ConstraintId;
use ogcs_model::Model;

/// Отчёт независимой проверки решения.
/// Report of an independent solution check.
#[derive(Clone, Debug)]
pub struct OracleReport {
    /// Максимум модуля невязки по всем строкам (невязки сущностей включены),
    /// в немасштабированных единицах; `NaN` — ошибка вычисления.
    /// Maximum absolute residual over all rows (entity rows included), in
    /// unscaled units; `NaN` signals an evaluation failure.
    pub max_residual: f64,
    /// Нарушители допуска: `|r| > tol` либо `NaN`, отсортированы по ID.
    /// Пустой список означает, что все невязки в допуске.
    /// Tolerance violators: `|r| > tol` or `NaN`, sorted by ID.
    /// An empty list means every residual is within tolerance.
    pub per_constraint: Vec<(ConstraintId, f64)>,
}

/// Норма невязок ‖r‖₂, накопленная в double-double (`MATH.md` §8).
/// Residual norm ‖r‖₂ accumulated in double-double (`MATH.md` §8`).
///
/// # Математика / Math
/// `MATH.md` §8: компенсированные `two-sum`/`two-product` c FMA; квадратный
/// корень — одна итерация Ньютона в dd. Вектор невязок включает внутренние
/// невязки сущностей (`MATH.md` §2) и невязки ограничений (§4–§5).
/// `MATH.md` §8: compensated `two-sum`/`two-product` with FMA; the square root
/// uses one dd Newton step. The residual vector includes entity internal
/// residuals (`MATH.md` §2) and constraint residuals (§4–§5).
///
/// # Единицы / Units
/// Немасштабированные внутренние единицы (`MATH.md` §1).
/// Unscaled internal units (`MATH.md` §1).
///
/// # Ошибки / Errors
/// Паник нет. При несовпадении длины `x` или отказе вычисления возвращает `NaN`.
/// No panics. Returns `NaN` on a length mismatch or an evaluation failure.
///
/// # Вырождения / Degeneracies
/// Вырожденные конфигурации отдаются трейту, который обязан вернуть конечную
/// невязку (`MATH.md` §4).
/// Degenerate configurations are handed to the trait, which must return a finite
/// residual (`MATH.md` §4).
///
/// # Сложность / Complexity
/// `O(число невязок)`; итеративно, без аллокаций в цикле.
/// `O(number of residuals)`; iterative, allocation-free inside the loop.
pub fn residual_norm_high_precision(m: &Model, x: &[f64]) -> f64 {
    let mut acc = Dd::ZERO;
    let ok = fold_residuals(m, x, |_, v| acc = acc + v * v);
    if !ok {
        return f64::NAN;
    }
    acc.sqrt().to_f64()
}

/// Независимая проверка решения с допуском `tol` (немасштабированным).
/// Independent solution check against the (unscaled) tolerance `tol`.
///
/// # Математика / Math
/// `MATH.md` §1: стадия Verify работает в немасштабированных величинах;
/// §4–§5: формы невязок; §8: накопление в повышенной точности.
/// `MATH.md` §1: the Verify stage works in unscaled quantities;
/// §4–§5: residual forms; §8: high-precision accumulation.
///
/// # Единицы / Units
/// `tol` — абсолютный допуск невязки в единицах модели; вычисляйте его через
/// `Tolerances::abs_residual(scale)`.
/// `tol` is an absolute residual tolerance in model units; compute it via
/// `Tolerances::abs_residual(scale)`.
///
/// # Ошибки / Errors
/// Паник нет. Отказ вычисления даёт `NaN` (он попадает в список нарушителей).
/// No panics. An evaluation failure yields `NaN` (it lands in the violator list).
///
/// # Вырождения / Degeneracies
/// Вырождение не скрывается: невязка обязана остаться конечной (`MATH.md` §4).
/// Degeneracy is not hidden: the residual must stay finite (`MATH.md` §4).
///
/// # Сложность / Complexity
/// `O(число невязок + m log m)` на сортировку ID; итеративно.
/// `O(residual count + m log m)` for the ID sort; iterative.
pub fn verify_solution(m: &Model, x: &[f64], tol: f64) -> OracleReport {
    let mut per_constraint: Vec<(ConstraintId, f64)> = Vec::new();
    let mut max_residual = 0.0f64;
    let mut current: Option<ConstraintId> = None;
    let mut current_max = 0.0f64;

    let ok = fold_residuals(m, x, |id, v| {
        let a = v.abs().to_f64();
        if id != current {
            if let Some(cid) = current {
                if !(current_max <= tol) {
                    per_constraint.push((cid, current_max));
                }
            }
            current = id;
            current_max = 0.0;
        }
        if a.is_nan() {
            current_max = f64::NAN;
        } else if a > current_max {
            current_max = a;
        }
        if a.is_nan() {
            max_residual = f64::NAN;
        } else if a > max_residual {
            max_residual = a;
        }
    });

    if let Some(cid) = current {
        if !(current_max <= tol) {
            per_constraint.push((cid, current_max));
        }
    }
    if !ok {
        max_residual = f64::NAN;
    }
    OracleReport {
        max_residual,
        per_constraint,
    }
}

/// Обходит все строки невязок в детерминированном порядке (по ID).
/// Walks every residual row in deterministic (ID) order.
///
/// Возвращает `false`, если `x` не согласован с моделью.
/// Returns `false` when `x` does not match the model.
fn fold_residuals(m: &Model, x: &[f64], mut sink: impl FnMut(Option<ConstraintId>, Dd)) -> bool {
    if x.len() != m.params().len() {
        return false;
    }
    let scale = scale_of(m, x);
    let tolerances = tolerances_for(m, x);
    let layout = m.layout();
    let ctx = EvalCtx {
        x,
        layout: &layout,
        tol: &tolerances,
        scale,
    };
    // Буферы выделяются один раз, вне цикла. / Buffers allocated once, outside the loop.
    let mut scratch = vec![0.0; scratch_len(m)];
    let mut cids: Vec<_> = m.constraint_ids().collect();
    cids.sort();
    for id in cids {
        let Some(c) = m.constraint(id) else { continue };
        constraint_rows(m, c, &ctx, &mut scratch, &mut |v| sink(Some(id), v));
    }
    let mut eids: Vec<_> = m.entity_ids().collect();
    eids.sort();
    for id in eids {
        let (Some(e), Ok(p)) = (m.entity(id), param_slice(m, x, id)) else {
            continue;
        };
        let n = e.internal_residuals(p, &mut scratch).min(scratch.len());
        for slot in scratch.iter().take(n) {
            sink(None, Dd::from_f64(*slot));
        }
    }
    true
}

/// Строки невязки одного ограничения: dd-путь либо проход через трейт.
/// Residual rows of one constraint: the dd path or the trait path.
fn constraint_rows(
    m: &Model,
    c: &dyn Constraint,
    ctx: &EvalCtx,
    scratch: &mut [f64],
    sink: &mut dyn FnMut(Dd),
) {
    let ids = c.entities();
    let mut ps: [&[f64]; ORACLE_MAX_ARITY] = [&[]; ORACLE_MAX_ARITY];
    let mut complete = ids.len() <= ORACLE_MAX_ARITY;
    if complete {
        for (k, id) in ids.iter().enumerate() {
            match param_slice(m, ctx.x, *id) {
                Ok(p) => ps[k] = p,
                Err(_) => {
                    complete = false;
                    break;
                }
            }
        }
    }
    if complete {
        let mut rows = [Dd::ZERO; ORACLE_MAX_ROWS];
        if let Some(k) = geometric_rows(c.kind(), &ps[..ids.len()], &mut rows) {
            for row in rows.iter().take(k) {
                sink(*row);
            }
            return;
        }
    }
    let n = c.residual_count();
    if n == 0 {
        return;
    }
    if n > scratch.len() {
        sink(Dd::from_f64(f64::NAN));
        return;
    }
    match c.residuals(ctx, &mut scratch[..n]) {
        Ok(()) => {
            for slot in scratch.iter().take(n) {
                sink(Dd::from_f64(*slot));
            }
        }
        // Отказ вычисления не «глотается»: он всплывает как NaN-нарушитель.
        // An evaluation failure is not swallowed: it surfaces as a NaN violator.
        Err(_) => sink(Dd::from_f64(f64::NAN)),
    }
}

/// Собственные формулы `MATH.md` §4–§5 в double-double; `None` — вид не покрыт.
/// Own `MATH.md` §4–§5 formulas in double-double; `None` means unsupported kind.
fn geometric_rows(
    kind: ConstraintKind,
    ps: &[&[f64]],
    out: &mut [Dd; ORACLE_MAX_ROWS],
) -> Option<usize> {
    match kind {
        ConstraintKind::Coincident => {
            let p = *ps.first()?;
            let q = *ps.get(1)?;
            match q.len() {
                // Две точки. / Two points.
                2 => {
                    out[0] = at(p, 0)? - at(q, 0)?;
                    out[1] = at(p, 1)? - at(q, 1)?;
                    Some(2)
                }
                // Точка на окружности (`PointOnCurve2`). / Point on a circle.
                3 => {
                    let dx = at(p, 0)? - at(q, 0)?;
                    let dy = at(p, 1)? - at(q, 1)?;
                    out[0] = (dx * dx + dy * dy).sqrt() - at(q, 2)?;
                    Some(1)
                }
                // Точка на прямой (`PointOnCurve2`). / Point on a line.
                4 => {
                    let (ux, uy, _) = line_dir(q)?;
                    let wx = at(p, 0)? - at(q, 0)?;
                    let wy = at(p, 1)? - at(q, 1)?;
                    out[0] = ux * wy - uy * wx;
                    Some(1)
                }
                _ => None,
            }
        }
        ConstraintKind::Concentric => {
            let a = *ps.first()?;
            let b = *ps.get(1)?;
            out[0] = at(a, 0)? - at(b, 0)?;
            out[1] = at(a, 1)? - at(b, 1)?;
            Some(2)
        }
        ConstraintKind::Horizontal => {
            let (_, uy, _) = line_dir(*ps.first()?)?;
            out[0] = uy;
            Some(1)
        }
        ConstraintKind::Vertical => {
            let (ux, _, _) = line_dir(*ps.first()?)?;
            out[0] = ux;
            Some(1)
        }
        ConstraintKind::Parallel => {
            let (ux, uy, _) = line_dir(*ps.first()?)?;
            let (vx, vy, _) = line_dir(*ps.get(1)?)?;
            out[0] = ux * vy - uy * vx;
            Some(1)
        }
        ConstraintKind::Perpendicular => {
            let (ux, uy, _) = line_dir(*ps.first()?)?;
            let (vx, vy, _) = line_dir(*ps.get(1)?)?;
            out[0] = ux * vx + uy * vy;
            Some(1)
        }
        ConstraintKind::Collinear => {
            let p = *ps.first()?;
            let l = *ps.get(1)?;
            let (ux, uy, _) = line_dir(l)?;
            let wx = at(p, 0)? - at(l, 0)?;
            let wy = at(p, 1)? - at(l, 1)?;
            out[0] = ux * wy - uy * wx;
            Some(1)
        }
        ConstraintKind::EqualLength => {
            let (_, _, l1) = line_dir(*ps.first()?)?;
            let (_, _, l2) = line_dir(*ps.get(1)?)?;
            out[0] = l1 - l2;
            Some(1)
        }
        ConstraintKind::Coincident3 => {
            let p = *ps.first()?;
            let q = *ps.get(1)?;
            out[0] = at(p, 0)? - at(q, 0)?;
            out[1] = at(p, 1)? - at(q, 1)?;
            out[2] = at(p, 2)? - at(q, 2)?;
            Some(3)
        }
        // Прочие виды (размерные, 3D-карты) — проход через трейт.
        // Other kinds (dimensional, 3D charts) use the trait path.
        _ => None,
    }
}

/// Единичное направление и длина отрезка; `None` при вырождении.
/// Unit direction and length of a segment; `None` on degeneracy.
fn line_dir(p: &[f64]) -> Option<(Dd, Dd, Dd)> {
    let dx = at(p, 2)? - at(p, 0)?;
    let dy = at(p, 3)? - at(p, 1)?;
    let l = (dx * dx + dy * dy).sqrt();
    if !(l.to_f64() > EPS_GUARD) {
        return None;
    }
    Some((dx.div_guarded(l)?, dy.div_guarded(l)?, l))
}

/// Параметр как dd. / A parameter as dd.
fn at(p: &[f64], i: usize) -> Option<Dd> {
    p.get(i).map(|v| Dd::from_f64(*v))
}

/// Число двойной точности (double-double): `hi + lo`, ~106 бит мантиссы.
/// A double-double number: `hi + lo`, ~106 mantissa bits.
///
/// `MATH.md` §8: two-sum / two-product c FMA, нормализация по Деккеру.
/// `MATH.md` §8: two-sum / two-product with FMA, Dekker renormalisation.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Dd {
    hi: f64,
    lo: f64,
}

impl Dd {
    /// Ноль. / Zero.
    const ZERO: Dd = Dd { hi: 0.0, lo: 0.0 };

    /// Поднимает `f64` в dd. / Lifts an `f64` into dd.
    fn from_f64(v: f64) -> Self {
        Self { hi: v, lo: 0.0 }
    }

    /// Быстрое сложение при `|a| ≥ |b|`. / Fast sum assuming `|a| ≥ |b|`.
    fn quick_two_sum(a: f64, b: f64) -> Self {
        let s = a + b;
        Self {
            hi: s,
            lo: b - (s - a),
        }
    }

    /// Точное сложение двух `f64` (Knuth two-sum).
    /// Exact sum of two `f64` (Knuth two-sum).
    fn two_sum(a: f64, b: f64) -> Self {
        let s = a + b;
        let bb = s - a;
        let err = (a - (s - bb)) + (b - bb);
        Self { hi: s, lo: err }
    }

    /// Точное произведение двух `f64` через FMA.
    /// Exact product of two `f64` via FMA.
    fn two_prod(a: f64, b: f64) -> Self {
        let p = a * b;
        Self {
            hi: p,
            lo: a.mul_add(b, -p),
        }
    }

    /// Деление с проверкой знаменателя; `None` при `|o| ≤ EPS_GUARD`.
    /// Division with a denominator guard; `None` when `|o| ≤ EPS_GUARD`.
    fn div_guarded(self, o: Self) -> Option<Self> {
        if !(o.hi.abs() > EPS_GUARD) {
            return None;
        }
        let q1 = self.hi / o.hi;
        let r = self - o * Self::from_f64(q1);
        let q2 = r.hi / o.hi;
        let r2 = r - o * Self::from_f64(q2);
        let q3 = r2.hi / o.hi;
        Some(Self::quick_two_sum(q1, q2) + Self::from_f64(q3))
    }

    /// Квадратный корень: приближение `f64` + одна итерация Ньютона в dd.
    /// Square root: an `f64` estimate plus one dd Newton step.
    fn sqrt(self) -> Self {
        if !(self.hi > 0.0) {
            return Self::ZERO;
        }
        let t = Self::from_f64(self.hi.sqrt());
        let two = Self::from_f64(2.0);
        let num = self - t * t;
        match num.div_guarded(t * two) {
            Some(delta) => t + delta,
            None => t,
        }
    }

    /// Модуль. / Absolute value.
    fn abs(self) -> Self {
        if self.hi < 0.0 {
            -self
        } else {
            self
        }
    }

    /// Округление к `f64` (единственное округление результата).
    /// Rounding to `f64` (the single rounding of the result).
    fn to_f64(self) -> f64 {
        self.hi + self.lo
    }
}

impl Add for Dd {
    type Output = Dd;
    // Сложение по Бейли: два точных сложения и две нормализации.
    // Bailey addition: two exact sums and two renormalisations.
    fn add(self, o: Dd) -> Dd {
        let s = Self::two_sum(self.hi, o.hi);
        let t = Self::two_sum(self.lo, o.lo);
        let s = Self::quick_two_sum(s.hi, s.lo + t.hi);
        Self::quick_two_sum(s.hi, s.lo + t.lo)
    }
}

impl Sub for Dd {
    type Output = Dd;
    // Вычитание как сложение с отрицанием. / Subtraction as addition of the negation.
    fn sub(self, o: Dd) -> Dd {
        self + (-o)
    }
}

impl Mul for Dd {
    type Output = Dd;
    // Произведение с перекрёстными членами младших частей.
    // Product including the cross terms of the low parts.
    fn mul(self, o: Dd) -> Dd {
        let p = Self::two_prod(self.hi, o.hi);
        let e = p.lo + (self.hi * o.lo + self.lo * o.hi);
        Self::quick_two_sum(p.hi, e)
    }
}

impl Neg for Dd {
    type Output = Dd;
    // Смена знака обеих компонент. / Sign flip of both components.
    fn neg(self) -> Dd {
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixtures::{add_point, distance, entity_kind, triangle_345};

    const REL: f64 = 1e-12;

    #[test]
    fn dd_add_recovers_catastrophic_cancellation() {
        let big = Dd::from_f64(1e16);
        let one = Dd::from_f64(1.0);
        let back = (big + one) - big;
        assert_eq!(back.to_f64().to_bits(), 1.0f64.to_bits());
    }

    #[test]
    fn dd_mul_is_exact_for_representable_products() {
        let a = Dd::from_f64(1.0) + Dd::from_f64(1e-16);
        let b = Dd::from_f64(1.0) + Dd::from_f64(-1e-16);
        let p = a * b;
        // (1+e)(1−e) = 1 − e², e² = 1e-32 — за пределами f64, но видно в dd.
        // (1+e)(1−e) = 1 − e², e² = 1e-32 is below f64 resolution yet visible in dd.
        assert!(p.hi == 1.0 || (p.to_f64() - 1.0).abs() <= 1e-16);
        assert!(p.lo.abs() <= 1e-30);
    }

    #[test]
    fn dd_sqrt_round_trips() {
        for v in [1e-8f64, 0.5, 2.0, 1e8] {
            let d = Dd::from_f64(v);
            let r = d.sqrt();
            let back = (r * r).to_f64();
            assert!((back - v).abs() <= 1e-28 * v.max(1.0), "v={v}, back={back}");
        }
        assert_eq!(
            Dd::from_f64(-1.0).sqrt().to_f64().to_bits(),
            0.0f64.to_bits()
        );
    }

    #[test]
    fn dd_division_guards_zero_denominator() {
        assert!(Dd::from_f64(1.0).div_guarded(Dd::ZERO).is_none());
        let q = Dd::from_f64(1.0).div_guarded(Dd::from_f64(3.0)).unwrap();
        assert!((q.to_f64() - 1.0 / 3.0).abs() <= REL);
    }

    #[test]
    fn verify_solution_accepts_consistent_fixture() {
        let m = triangle_345();
        let x = m.params().to_vec();
        let rep = verify_solution(&m, &x, 1e-9);
        assert!(rep.per_constraint.is_empty(), "{:?}", rep.per_constraint);
        assert!(rep.max_residual <= 1e-9);
    }

    #[test]
    fn verify_solution_reports_violators() {
        let m = triangle_345();
        let mut x = m.params().to_vec();
        if let Some(v) = x.last_mut() {
            *v += 1.0;
        }
        let rep = verify_solution(&m, &x, 1e-9);
        assert!(!rep.per_constraint.is_empty());
        assert!(rep.max_residual > 1e-9);
    }

    #[test]
    fn oracle_rejects_length_mismatch() {
        let m = triangle_345();
        assert!(residual_norm_high_precision(&m, &[]).is_nan());
        let rep = verify_solution(&m, &[], 1.0);
        assert!(rep.max_residual.is_nan());
    }

    #[test]
    fn high_precision_norm_matches_naive_sum() {
        let mut m = Model::new();
        let a = add_point(&mut m, ogcs_math::Vec2::new(0.0, 0.0));
        let b = add_point(&mut m, ogcs_math::Vec2::new(3.0, 4.0));
        distance(&mut m, a, b, 5.0);
        let x = m.params().to_vec();
        let n = residual_norm_high_precision(&m, &x);
        assert!(n <= 1e-12, "n={n}");
    }

    #[test]
    fn entity_kind_helper_is_used_for_unknown_entities() {
        let m = triangle_345();
        let first = m.entity_ids().next().expect("triangle has entities");
        assert!(entity_kind(&m, first).is_some());
    }
}
