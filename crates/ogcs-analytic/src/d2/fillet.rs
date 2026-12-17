// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d2/fillet.rs
// Назначение: сопряжение дугой радиуса r двух кривых по подсказке ветви.
// Purpose   : fillet of radius r between two curves guided by a branch hint.
//
// Математика: MATH.md §15 (сопряжение: эквидистанты → центр → проекции),
//             §8 (полировка Ньютоном), §11/§20 (шаг FD), §1 (допуски)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения (запрос владельцам ogcs-geometry / MATH.md):
// Assumptions (request to ogcs-geometry owners / MATH.md):
//   1) `CurveEval::{point(p,t) -> Vec2, tangent(p,t) -> Vec2, domain(p) -> (f64,f64)}`.
//   2) Для произвольных кривых замкнутой формы нет: центр ищется по сетке семян
//      с последующей полировкой Ньютоном (≤ NEWTON_MAX_ITERS, §20), якобиан 2×2 —
//      центральной разностью с шагом FD_H_REL (§11). Отступление зафиксировано.
//   2) General curves have no closed form: seeds from a grid plus Newton polishing
//      (≤ NEWTON_MAX_ITERS, §20), the 2×2 Jacobian by central differences with
//      FD_H_REL (§11). The deviation is recorded.
//   3) `hint.side`: External → знаки смещения совпадают, Internal → противоположны.
//   3) `hint.side`: External → equal offset signs, Internal → opposite signs.

use ogcs_constraints::TangentSide;
use ogcs_core::{Error, Result, SmallVec};
use ogcs_geometry::CurveEval;
use ogcs_math::Vec2;

use crate::point_two_distances::{
    add2, finite2, lin_eps, mul2, norm2, perp2, scale_of, sub2, unit2, EPS_GUARD,
};

/// Число узлов сетки семян по каждой кривой. / Seed grid nodes per curve.
/// Параметр метода: грубая сетка для выбора ветви, не допуск.
/// Method parameter: a coarse grid for branch seeding, not a tolerance.
const FILLET_SAMPLES: usize = 24;

/// Лимит шагов Ньютона. / Newton step limit.
/// `MATH.md` §20: `NEWTON_MAX_ITERS = 20`.
const NEWTON_MAX_ITERS: usize = 20;

/// Шаг центральной разности. / Central difference step.
/// `MATH.md` §20: `FD_H_REL = 6.06e-6` (∛ε_machine).
const FD_H_REL: f64 = 6.06e-6;

/// Подсказка ветви сопряжения. / Fillet branch hint.
///
/// # Математика / Math
/// `MATH.md` §16: подсказки пользователя имеют приоритет над близостью.
/// `MATH.md` §16: user hints take priority over proximity.
#[derive(Clone, Copy, Debug)]
pub struct FilletHint {
    /// Ожидаемое положение дуги. / Expected arc location.
    pub near: Vec2,
    /// Сторона сопряжения. / Fillet side.
    pub side: TangentSide,
}

/// Решение сопряжения. / Fillet solution.
///
/// # Единицы / Units
/// Параметры кривых безразмерные. / Curve parameters are dimensionless.
#[derive(Clone, Copy, Debug)]
pub struct FilletSolution {
    /// Центр дуги. / Arc centre.
    pub center: Vec2,
    /// Радиус. / Radius.
    pub r: f64,
    /// Параметр касания на первой кривой. / Touch parameter on the first curve.
    pub t0: f64,
    /// Параметр касания на второй кривой. / Touch parameter on the second curve.
    pub t1: f64,
}

/// Сопряжение дугой двух кривых: до четырёх ветвей.
/// Fillet of two curves: up to four branches.
///
/// # Математика / Math
/// `MATH.md` §15: сместить обе кривые на `r`, пересечь эквидистанты → центр;
/// точки касания — проекции центра; выбор ветви по подсказке.
/// Здесь смещение записано как `C = A(t₀) + σ₀·r·n̂₀ = B(t₁) + σ₁·r·n̂₁`.
/// `MATH.md` §15: offset both curves by `r`, intersect → centre; touch points are
/// projections. Here the offset condition is `C = A(t₀) + σ₀·r·n̂₀ = B(t₁) + σ₁·r·n̂₁`.
///
/// # Единицы / Units
/// Безразмерные; допуск `τ_lin · s`. / Dimensionless; tolerance `τ_lin · s`.
///
/// # Ошибки / Errors
/// `InvalidModel` — некорректный радиус, параметры или область кривой;
/// `Numerical` не возвращается: отсутствие сопряжения даёт пустой набор.
/// `InvalidModel` — invalid radius, parameters or curve domain; no solution yields
/// an empty set instead of an error.
///
/// # Сложность / Complexity
/// O(N²) на выбор семян (N = FILLET_SAMPLES) плюс ограниченная полировка.
/// O(N²) seed selection plus bounded polishing.
pub fn fillet(
    a: &dyn CurveEval,
    b: &dyn CurveEval,
    pa: &[f64],
    pb: &[f64],
    r: f64,
    hint: FilletHint,
) -> Result<SmallVec<FilletSolution, 4>> {
    if !r.is_finite() || r <= 0.0 {
        return Err(Error::InvalidModel("analytic: fillet radius must be positive"));
    }
    if !finite2(hint.near) {
        return Err(Error::InvalidModel("analytic: non-finite fillet hint"));
    }
    for p in pa.iter().chain(pb.iter()) {
        if !p.is_finite() {
            return Err(Error::InvalidModel("analytic: non-finite curve parameters"));
        }
    }
    let (ta0, ta1) = a.domain(pa);
    let (tb0, tb1) = b.domain(pb);
    if !ta0.is_finite() || !ta1.is_finite() || ta1 <= ta0 {
        return Err(Error::InvalidModel("analytic: invalid first curve domain"));
    }
    if !tb0.is_finite() || !tb1.is_finite() || tb1 <= tb0 {
        return Err(Error::InvalidModel("analytic: invalid second curve domain"));
    }

    let sa = sample(a, pa, ta0, ta1);
    let sb = sample(b, pb, tb0, tb1);
    let s = scale_of(&[r, hint.near.x, hint.near.y, ta1 - ta0, tb1 - tb0]);
    let eps = lin_eps(s);

    let mut out: SmallVec<FilletSolution, 4> = SmallVec::new();
    let same_side = matches!(hint.side, TangentSide::External);
    for s0 in [1.0f64, -1.0f64] {
        for s1 in [1.0f64, -1.0f64] {
            if (s0 * s1 > 0.0) != same_side {
                continue;
            }
            let seed = best_seed(&sa, &sb, r, s0, s1);
            let hinted = hint_seed(&sa, &sb, hint.near);
            let mut seeds: SmallVec<(f64, f64), 2> = SmallVec::new();
            if let Some(t) = hinted {
                seeds.push(t);
            }
            if let Some(t) = seed {
                seeds.push(t);
            }
            for (mut t0, mut t1) in seeds.into_iter() {
                if !polish(a, pa, b, pb, r, s0, s1, &mut t0, &mut t1, eps) {
                    continue;
                }
                let p0 = offset_point(a, pa, t0, s0 * r);
                let p1 = offset_point(b, pb, t1, s1 * r);
                let center = mul2(add2(p0, p1), 0.5);
                if !finite2(center) {
                    continue;
                }
                let mut duplicate = false;
                for e in out.iter() {
                    if norm2(sub2(e.center, center)) <= eps {
                        duplicate = true;
                        break;
                    }
                }
                if !duplicate && out.len() < 4 {
                    out.push(FilletSolution {
                        center,
                        r,
                        t0,
                        t1,
                    });
                }
            }
        }
    }
    out.sort_by(|p, q| {
        let kp = norm2(sub2(p.center, hint.near));
        let kq = norm2(sub2(q.center, hint.near));
        kp.total_cmp(&kq)
    });
    Ok(out)
}

/// Узел сетки: параметр, точка, единичная нормаль.
/// Grid node: parameter, point, unit normal.
struct Node {
    t: f64,
    p: Vec2,
    n: Vec2,
}

/// Равномерная сетка по кривой. / Uniform grid over a curve.
fn sample(c: &dyn CurveEval, p: &[f64], t0: f64, t1: f64) -> SmallVec<Node, 32> {
    let mut out: SmallVec<Node, 32> = SmallVec::new();
    for i in 0..=FILLET_SAMPLES {
        let frac = (i as f64) / (FILLET_SAMPLES as f64);
        let t = t0 + (t1 - t0) * frac;
        let pos = c.point(p, t);
        let der = c.tangent(p, t);
        if let Some(u) = unit2(der) {
            out.push(Node {
                t,
                p: pos,
                n: perp2(u),
            });
        }
    }
    out
}

/// Семя с минимальным расхождением эквидистант.
/// Seed with the smallest offset discrepancy.
fn best_seed(
    a: &[Node],
    b: &[Node],
    r: f64,
    s0: f64,
    s1: f64,
) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    let mut best_d = f64::INFINITY;
    for na in a.iter() {
        let pa = add2(na.p, mul2(na.n, s0 * r));
        for nb in b.iter() {
            let pb = add2(nb.p, mul2(nb.n, s1 * r));
            let d = norm2(sub2(pa, pb));
            if d < best_d {
                best_d = d;
                best = Some((na.t, nb.t));
            }
        }
    }
    best
}

/// Семя по подсказке пользователя. / Seed from the user hint.
fn hint_seed(a: &[Node], b: &[Node], near: Vec2) -> Option<(f64, f64)> {
    let mut ta = None;
    let mut tb = None;
    let mut da = f64::INFINITY;
    let mut db = f64::INFINITY;
    for n in a.iter() {
        let d = norm2(sub2(n.p, near));
        if d < da {
            da = d;
            ta = Some(n.t);
        }
    }
    for n in b.iter() {
        let d = norm2(sub2(n.p, near));
        if d < db {
            db = d;
            tb = Some(n.t);
        }
    }
    match (ta, tb) {
        (Some(x), Some(y)) => Some((x, y)),
        _ => None,
    }
}

/// Точка эквидистанты. / Offset curve point.
fn offset_point(c: &dyn CurveEval, p: &[f64], t: f64, off: f64) -> Vec2 {
    let pos = c.point(p, t);
    match unit2(c.tangent(p, t)) {
        Some(u) => add2(pos, mul2(perp2(u), off)),
        None => pos,
    }
}

/// Невязка условия сопряжения. / Fillet condition residual.
fn residual(
    a: &dyn CurveEval,
    pa: &[f64],
    b: &dyn CurveEval,
    pb: &[f64],
    r: f64,
    s0: f64,
    s1: f64,
    t0: f64,
    t1: f64,
) -> Vec2 {
    sub2(
        offset_point(a, pa, t0, s0 * r),
        offset_point(b, pb, t1, s1 * r),
    )
}

/// Полировка Ньютоном с якобианом по центральной разности.
/// Newton polishing with a central-difference Jacobian.
///
/// # Математика / Math
/// `MATH.md` §8 (полировка), §11 (`h = ∛ε·max(1,|t|)`), §20 (`NEWTON_MAX_ITERS`).
fn polish(
    a: &dyn CurveEval,
    pa: &[f64],
    b: &dyn CurveEval,
    pb: &[f64],
    r: f64,
    s0: f64,
    s1: f64,
    t0: &mut f64,
    t1: &mut f64,
    eps: f64,
) -> bool {
    for _ in 0..NEWTON_MAX_ITERS {
        let f = residual(a, pa, b, pb, r, s0, s1, *t0, *t1);
        if !finite2(f) {
            return false;
        }
        if norm2(f) <= eps {
            return true;
        }
        let h0 = FD_H_REL * t0.abs().max(1.0);
        let h1 = FD_H_REL * t1.abs().max(1.0);
        let fp0 = residual(a, pa, b, pb, r, s0, s1, *t0 + h0, *t1);
        let fm0 = residual(a, pa, b, pb, r, s0, s1, *t0 - h0, *t1);
        let fp1 = residual(a, pa, b, pb, r, s0, s1, *t0, *t1 + h1);
        let fm1 = residual(a, pa, b, pb, r, s0, s1, *t0, *t1 - h1);
        let j00 = (fp0.x - fm0.x) / (2.0 * h0);
        let j10 = (fp0.y - fm0.y) / (2.0 * h0);
        let j01 = (fp1.x - fm1.x) / (2.0 * h1);
        let j11 = (fp1.y - fm1.y) / (2.0 * h1);
        let det = j00 * j11 - j01 * j10;
        if !det.is_finite() || det.abs() <= EPS_GUARD {
            return false;
        }
        let d0 = (-f.x * j11 + f.y * j01) / det;
        let d1 = (-f.y * j00 + f.x * j10) / det;
        if !d0.is_finite() || !d1.is_finite() {
            return false;
        }
        *t0 += d0;
        *t1 += d1;
    }
    let f = residual(a, pa, b, pb, r, s0, s1, *t0, *t1);
    finite2(f) && norm2(f) <= eps
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point_two_distances::v2;

    struct Line {
        a: Vec2,
        d: Vec2,
    }

    impl CurveEval for Line {
        fn point(&self, _p: &[f64], t: f64) -> Vec2 {
            add2(self.a, mul2(self.d, t))
        }
        fn tangent(&self, _p: &[f64], _t: f64) -> Vec2 {
            self.d
        }
        fn normal(&self, _p: &[f64], _t: f64) -> Vec2 {
            perp2(self.d)
        }
        fn curvature(&self, _p: &[f64], _t: f64) -> f64 {
            0.0
        }
        fn domain(&self, _p: &[f64]) -> (f64, f64) {
            (-10.0, 10.0)
        }
    }

    #[test]
    fn perpendicular_lines_have_fillet() {
        let a = Line {
            a: v2(0.0, 0.0),
            d: v2(1.0, 0.0),
        };
        let b = Line {
            a: v2(5.0, -5.0),
            d: v2(0.0, 1.0),
        };
        let hint = FilletHint {
            near: v2(4.0, -1.0),
            side: TangentSide::External,
        };
        let r = fillet(&a, &b, &[], &[], 1.0, hint).unwrap();
        assert!(!r.is_empty());
        for s in r.iter() {
            assert!((s.r - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn non_positive_radius_is_error() {
        let a = Line {
            a: v2(0.0, 0.0),
            d: v2(1.0, 0.0),
        };
        let hint = FilletHint {
            near: v2(0.0, 0.0),
            side: TangentSide::External,
        };
        assert!(fillet(&a, &a, &[], &[], 0.0, hint).is_err());
    }
}
