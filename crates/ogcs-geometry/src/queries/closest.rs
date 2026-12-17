// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/queries/closest.rs
// Назначение: ближайшая точка на кривой и на поверхности — устойчиво от плохого старта.
// Purpose   : closest point on a curve and on a surface — robust from a bad start.
//
// Математика: MATH.md §4 (ближайшая точка проекцией: (P(t)−Q)·T̂ = 0, Ньютон по
//             скаляру, устойчиво от плохого старта), §19 (сложность запросов)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::queries::eval::{CurveEval, SurfaceEval};
use ogcs_core::{SmallVec, EPS_GUARD};
use ogcs_math::{Vec2, Vec3};

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT) — inline-ёмкость буферов.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT) — inline buffer capacity.
const DENSE_LIMIT: usize = 64;

/// Число пробных точек при подразбиении области кривой.
/// Number of probe points when subdividing the curve domain.
const SUBDIV_SAMPLES: usize = 32;

/// Число итераций бисекции скалярной функции проекции.
/// Number of bisection iterations on the scalar projection function.
const BISECT_ITERS: usize = 48;

/// Число итераций проекции на поверхность.
/// Number of surface-projection iterations.
const SURFACE_PROJ_ITERS: usize = 24;

/// Число шагов назад при поиске убывания расстояния на поверхности.
/// Backtracking steps while searching for a distance decrease on a surface.
const SURFACE_BACKTRACK: usize = 16;

/// Квадрат дистанции, при котором проекция на поверхность считается достигнутой.
/// Squared distance at which the surface projection is considered reached.
const SURFACE_STOP_D2: f64 = 1.0e-24;

/// Результат запроса ближайшей точки на кривой.
/// The result of a closest-point query on a curve.
///
/// # Единицы / Units
/// `t` безразмерный параметр; `point` и `dist` — внутренние единицы длины.
/// `t` is a dimensionless parameter; `point` and `dist` are internal length units.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClosestResult {
    /// Параметр ближайшей точки. / The parameter of the closest point.
    pub t: f64,
    /// Ближайшая точка кривой. / The closest curve point.
    pub point: Vec2,
    /// Расстояние до запросной точки. / Distance to the query point.
    pub dist: f64,
    /// Уточнение выполнено (найден знакосменный интервал проекции).
    /// Refinement succeeded (a sign-changing projection interval was found).
    pub converged: bool,
}

/// Скалярная функция проекции `(P(t) − q)·T̂(t)`.
/// The scalar projection function `(P(t) − q)·T̂(t)`.
fn proj_fn(c: &dyn CurveEval, p: &[f64], q: Vec2, t: f64) -> f64 {
    let pt = c.point(p, t);
    (pt - q).dot(c.tangent(p, t))
}

/// Ближайшая точка на кривой к точке `q`, стартуя с `seed`.
/// The closest curve point to `q`, starting from `seed`.
///
/// # Математика / Math
/// `MATH.md` §4: проекция `(P(t) − Q)·T̂ = 0` решается по скаляру. Сначала
/// подразбиение области и выбор лучшего старта, затем бисекция на знакосменном
/// интервале функции проекции — устойчиво от плохого `seed`.
/// `MATH.md` §4: the projection `(P(t) − Q)·T̂ = 0` is solved as a scalar. First a
/// domain subdivision picks the best start, then bisection on a sign-changing
/// interval of the projection function — robust from a bad `seed`.
///
/// # Сложность / Complexity
/// O(SUBDIV_SAMPLES) вычислений точки плюс O(BISECT_ITERS) уточнений;
/// итеративно, без рекурсии; буферы inline до `DENSE_LIMIT`.
/// O(SUBDIV_SAMPLES) point evaluations plus O(BISECT_ITERS) refinements;
/// iterative, non-recursive; buffers are inline up to `DENSE_LIMIT`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// Некорректная область или неконечный старт: возвращается лучшая найденная
/// точка с `converged = false`.
/// An invalid domain or a non-finite start returns the best point found with
/// `converged = false`.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
pub fn closest_on_curve(c: &dyn CurveEval, p: &[f64], q: Vec2, seed: f64) -> ClosestResult {
    let (lo, hi) = c.domain(p);
    if !(hi > lo) || !lo.is_finite() || !hi.is_finite() {
        let t = if seed.is_finite() { seed } else { 0.0 };
        let pt = c.point(p, t);
        return ClosestResult {
            t,
            point: pt,
            dist: (pt - q).norm(),
            converged: false,
        };
    }
    let span = hi - lo;
    let seed_t = if seed.is_finite() {
        seed.clamp(lo, hi)
    } else {
        lo + 0.5 * span
    };

    let mut ts: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    ts.push(seed_t);
    for i in 0..=SUBDIV_SAMPLES {
        let frac = i as f64 / SUBDIV_SAMPLES as f64;
        ts.push(lo + span * frac);
    }

    let mut best_t = seed_t;
    let mut best_d2 = f64::INFINITY;
    let mut fs: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    for &t in ts.iter() {
        let pt = c.point(p, t);
        let dv = pt - q;
        let d2 = dv.dot(dv);
        fs.push(dv.dot(c.tangent(p, t)));
        if d2 < best_d2 {
            best_d2 = d2;
            best_t = t;
        }
    }

    // Знакосменный интервал с наименьшей дистанцией в середине.
    // The sign-changing interval with the smallest midpoint distance.
    let mut bracket: Option<(f64, f64)> = None;
    let mut bracket_d2 = f64::INFINITY;
    let n = ts.len();
    for i in 0..n.saturating_sub(1) {
        let f0 = fs.get(i).copied().unwrap_or(0.0);
        let f1 = fs.get(i.saturating_add(1)).copied().unwrap_or(0.0);
        let t0 = ts.get(i).copied().unwrap_or(lo);
        let t1 = ts.get(i.saturating_add(1)).copied().unwrap_or(hi);
        if f0 == 0.0 {
            bracket = Some((t0, t0));
            break;
        }
        if f0 * f1 < 0.0 {
            let mid = 0.5 * (t0 + t1);
            let mdv = c.point(p, mid) - q;
            let md2 = mdv.dot(mdv);
            if md2 < bracket_d2 {
                bracket_d2 = md2;
                bracket = Some((t0, t1));
            }
        }
    }

    let (t, converged) = match bracket {
        None => (best_t, false),
        Some((mut a, mut b)) => {
            let mut fa = proj_fn(c, p, q, a);
            for _ in 0..BISECT_ITERS {
                let m = 0.5 * (a + b);
                let fm = proj_fn(c, p, q, m);
                if fa * fm <= 0.0 {
                    b = m;
                } else {
                    a = m;
                    fa = fm;
                }
            }
            (0.5 * (a + b), true)
        }
    };

    let point = c.point(p, t);
    ClosestResult {
        t,
        point,
        dist: (point - q).norm(),
        converged,
    }
}

/// Ближайшая точка на поверхности к точке `q`, стартуя с `seed = (u, v)`.
/// The closest surface point to `q`, starting from `seed = (u, v)`.
///
/// Возвращает параметры `(u, v)` ближайшей точки.
/// Returns the parameters `(u, v)` of the closest point.
///
/// # Математика / Math
/// `MATH.md` §4: проекция на поверхность; шаг Гаусса–Ньютона по первым
/// производным `∂P/∂u, ∂P/∂v` с демпфированием (поиск убывания расстояния).
/// `MATH.md` §4: projection onto a surface; a Gauss–Newton step from the first
/// partials `∂P/∂u, ∂P/∂v` with damping (a distance-decrease line search).
///
/// # Сложность / Complexity
/// O(SURFACE_PROJ_ITERS · SURFACE_BACKTRACK) вычислений точки; итеративно,
/// без рекурсии и аллокаций.
/// O(SURFACE_PROJ_ITERS · SURFACE_BACKTRACK) point evaluations; iterative,
/// non-recursive, allocation-free.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// `SurfaceEval` не задаёт область, поэтому старт должен быть допустимым;
/// вырожденная матрица Грамма или расхождение останавливают итерации.
/// `SurfaceEval` provides no domain, so the seed must be valid; a degenerate
/// Gram matrix or divergence stops the iteration.
///
/// # Ошибки / Errors
/// Паник нет; неконечный старт заменяется нулём.
/// No panics; a non-finite seed is replaced by zero.
pub fn closest_on_surface(s: &dyn SurfaceEval, p: &[f64], q: Vec3, seed: (f64, f64)) -> (f64, f64) {
    let mut u = if seed.0.is_finite() { seed.0 } else { 0.0 };
    let mut v = if seed.1.is_finite() { seed.1 } else { 0.0 };
    for _ in 0..SURFACE_PROJ_ITERS {
        let pt = s.point(p, u, v);
        let d = pt - q;
        let d2 = d.dot(d);
        if d2 <= SURFACE_STOP_D2 {
            break;
        }
        let (du, dv) = s.partials(p, u, v);
        let gu = d.dot(du);
        let gv = d.dot(dv);
        let a = du.dot(du);
        let b = du.dot(dv);
        let cc = dv.dot(dv);
        let det = a * cc - b * b;
        if !(det.abs() > EPS_GUARD) {
            break;
        }
        let step_u = -(cc * gu - b * gv) / det;
        let step_v = -(a * gv - b * gu) / det;
        if !step_u.is_finite() || !step_v.is_finite() {
            break;
        }
        let mut lambda = 1.0;
        let mut accepted = false;
        for _ in 0..SURFACE_BACKTRACK {
            let nu = u + lambda * step_u;
            let nv = v + lambda * step_v;
            let nd = s.point(p, nu, nv) - q;
            if nd.dot(nd) < d2 {
                u = nu;
                v = nv;
                accepted = true;
                break;
            }
            lambda *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    (u, v)
}

#[cfg(test)]
mod tests {
    use super::{closest_on_curve, closest_on_surface};
    use crate::d2::circle::Circle2;
    use crate::d2::line::{Line2, LineKind};
    use crate::queries::eval::SurfaceEval;
    use core::f64::consts::PI;
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::{Vec2, Vec3};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    struct TestPlane;

    impl SurfaceEval for TestPlane {
        fn point(&self, _p: &[f64], u: f64, v: f64) -> Vec3 {
            Vec3 { x: u, y: v, z: 0.0 }
        }

        fn normal(&self, _p: &[f64], _u: f64, _v: f64) -> Vec3 {
            Vec3 {
                x: 0.0,
                y: 0.0,
                z: 1.0,
            }
        }

        fn partials(&self, _p: &[f64], _u: f64, _v: f64) -> (Vec3, Vec3) {
            (
                Vec3 {
                    x: 1.0,
                    y: 0.0,
                    z: 0.0,
                },
                Vec3 {
                    x: 0.0,
                    y: 1.0,
                    z: 0.0,
                },
            )
        }
    }

    #[test]
    fn closest_on_unit_circle_from_outside() {
        let p = [0.0, 0.0, 1.0];
        let r = closest_on_curve(&Circle2, &p, Vec2 { x: 3.0, y: 0.0 }, 0.0);
        assert!(r.converged);
        assert!(close(r.point.x, 1.0));
        assert!(close(r.point.y, 0.0));
        assert!(close(r.dist, 2.0));
    }

    #[test]
    fn closest_on_circle_from_bad_seed_still_converges() {
        let p = [0.0, 0.0, 2.0];
        let r = closest_on_curve(&Circle2, &p, Vec2 { x: 0.0, y: 5.0 }, PI);
        assert!(r.converged);
        assert!(close(r.point.x, 0.0));
        assert!(close(r.point.y, 2.0));
        assert!(close(r.dist, 3.0));
    }

    #[test]
    fn closest_on_circle_inside_returns_negative_side() {
        let p = [0.0, 0.0, 3.0];
        let r = closest_on_curve(&Circle2, &p, Vec2 { x: 1.0, y: 0.0 }, 0.0);
        assert!(close(r.point.x, 3.0));
        assert!(close(r.dist, 2.0));
    }

    #[test]
    fn closest_on_line_is_orthogonal_projection() {
        let l = Line2 {
            kind: LineKind::Segment,
        };
        let p = [0.0, 0.0, 4.0, 0.0];
        let r = closest_on_curve(&l, &p, Vec2 { x: 2.0, y: 3.0 }, 0.5);
        assert!(close(r.point.x, 2.0));
        assert!(close(r.point.y, 0.0));
        assert!(close(r.dist, 3.0));
    }

    #[test]
    fn closest_on_curve_result_point_matches_curve() {
        let p = [0.0, 0.0, 1.0];
        let r = closest_on_curve(&Circle2, &p, Vec2 { x: 2.0, y: 2.0 }, 0.7);
        assert!(close(r.point.norm(), 1.0));
        assert!(close(r.dist, (r.point - Vec2 { x: 2.0, y: 2.0 }).norm()));
    }

    #[test]
    fn closest_on_surface_projects_onto_plane() {
        let (u, v) = closest_on_surface(
            &TestPlane,
            &[],
            Vec3 {
                x: 1.0,
                y: 2.0,
                z: 5.0,
            },
            (0.0, 0.0),
        );
        assert!(close(u, 1.0));
        assert!(close(v, 2.0));
    }

    #[test]
    fn closest_on_surface_from_far_seed_converges() {
        let (u, v) = closest_on_surface(
            &TestPlane,
            &[],
            Vec3 {
                x: -3.0,
                y: 4.0,
                z: 9.0,
            },
            (10.0, -7.0),
        );
        assert!(close(u, -3.0));
        assert!(close(v, 4.0));
    }

    #[test]
    fn closest_on_surface_non_finite_seed_is_safe() {
        let (u, v) = closest_on_surface(
            &TestPlane,
            &[],
            Vec3 {
                x: 1.0,
                y: 1.0,
                z: 1.0,
            },
            (f64::NAN, f64::INFINITY),
        );
        assert!(u.is_finite());
        assert!(v.is_finite());
    }

    #[test]
    fn closest_on_curve_is_deterministic() {
        let p = [0.0, 0.0, 1.0];
        let a = closest_on_curve(&Circle2, &p, Vec2 { x: 2.0, y: 1.0 }, 0.3);
        let b = closest_on_curve(&Circle2, &p, Vec2 { x: 2.0, y: 1.0 }, 0.3);
        assert_eq!(a.t.to_bits(), b.t.to_bits());
    }
}
