// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/queries/intersect.rs
// Назначение: пересечения — аналитические формы и численное дорешивание кривых.
// Purpose   : intersections — analytic forms and numeric curve refinement.
//
// Математика: MATH.md §15 (аналитические формы окружность–окружность,
//             прямая–окружность; численное дорешивание после изоляции),
//             §8 (устойчивые формулы), §16 (ветви)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::queries::eval::CurveEval;
use ogcs_core::{SmallVec, EPS_GUARD};
use ogcs_math::Vec2;

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT) — inline-ёмкость буферов.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT) — inline buffer capacity.
const DENSE_LIMIT: usize = 64;

/// Число ячеек подразбиения каждой кривой при изоляции пересечений.
/// Number of subdivision cells per curve when isolating intersections.
const SUBDIV: usize = 16;

/// Число итераций Ньютона при дорешивании пересечения.
/// Number of Newton iterations while refining an intersection.
const NEWTON_ITERS: usize = 24;

/// Число шагов назад при дорешивании пересечения.
/// Number of backtracking steps while refining an intersection.
const INTERSECT_BACKTRACK: usize = 12;

/// Допуск сходимости пересечения (норма невязки).
/// Intersection convergence tolerance (residual norm).
const INTERSECT_TOL: f64 = 1.0e-12;

/// Допуск склейки близких пересечений.
/// Tolerance for merging nearby intersections.
const INTERSECT_DEDUP_TOL: f64 = 1.0e-7;

/// Относительный шаг численной производной кривой по параметру.
/// Relative step of the numeric curve derivative by parameter.
const CURVE_DERIV_H_REL: f64 = 1.0e-6;

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Одно пересечение двух кривых. / A single intersection of two curves.
///
/// Тип не задан контрактом явно; состав полей принят минимально работоспособным.
/// The type is not given explicitly by the contract; the fields are minimal-workable.
///
/// # Единицы / Units
/// Параметры безразмерные; точка — внутренние единицы длины.
/// Parameters are dimensionless; the point is in internal length units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Intersection {
    /// Параметр на первой кривой. / Parameter on the first curve.
    pub t_a: f64,
    /// Параметр на второй кривой. / Parameter on the second curve.
    pub t_b: f64,
    /// Точка пересечения. / The intersection point.
    pub point: Vec2,
}

/// Осевой ограничительный прямоугольник отрезка выборки.
/// An axis-aligned box of a sample segment.
#[derive(Clone, Copy, Debug)]
struct Box2 {
    /// Минимальный `x`. / Minimum `x`.
    min_x: f64,
    /// Минимальный `y`. / Minimum `y`.
    min_y: f64,
    /// Максимальный `x`. / Maximum `x`.
    max_x: f64,
    /// Максимальный `y`. / Maximum `y`.
    max_y: f64,
}

/// Пересекаются ли два бокса (с запасом `m`).
/// Whether two boxes overlap (with margin `m`).
fn overlap(a: &Box2, b: &Box2, m: f64) -> bool {
    a.min_x - m <= b.max_x
        && b.min_x - m <= a.max_x
        && a.min_y - m <= b.max_y
        && b.min_y - m <= a.max_y
}

/// Сортировка точек по `(x, y)` полным порядком.
/// Sorts points by `(x, y)` with a total order.
fn sort_points(pts: &mut SmallVec<Vec2, 2>) {
    pts.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
}

/// Пересечение двух окружностей: параметры `[cx, cy, r]` (раскладка `Circle2`).
/// Intersection of two circles: parameters `[cx, cy, r]` (the `Circle2` layout).
///
/// # Математика / Math
/// `MATH.md` §15: аналитическая форма; радикальная ось и перпендикуляр к ней.
/// `MATH.md` §15: the analytic form; the radical axis and its perpendicular.
///
/// # Сложность / Complexity
/// O(1), без аллокаций кроме результата. / O(1), allocation-free apart from the result.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины. / Dimensionless internal length units.
///
/// # Вырождения / Degeneracies
/// Концентрические, вложенные без касания и далёкие окружности дают пустой
/// результат; касание — одну точку. Совпадающие окружности (бесконечно много
/// точек) возвращают пусто.
/// Concentric, nested-without-touching and far circles yield an empty result;
/// tangency yields one point. Coincident circles (infinitely many points)
/// return empty.
pub fn circle_circle(a: &[f64], b: &[f64]) -> SmallVec<Vec2, 2> {
    let mut out: SmallVec<Vec2, 2> = SmallVec::new();
    let c1 = Vec2 {
        x: at(a, 0),
        y: at(a, 1),
    };
    let r1 = at(a, 2).abs();
    let c2 = Vec2 {
        x: at(b, 0),
        y: at(b, 1),
    };
    let r2 = at(b, 2).abs();
    let d = c2 - c1;
    let dist = d.norm();
    if !(dist > EPS_GUARD) {
        return out;
    }
    if dist > r1 + r2 {
        return out;
    }
    if dist < (r1 - r2).abs() {
        return out;
    }
    let aa = (r1 * r1 - r2 * r2 + dist * dist) / (2.0 * dist);
    let h2 = r1 * r1 - aa * aa;
    let h = if h2 > 0.0 { h2.sqrt() } else { 0.0 };
    let ex = d * (1.0 / dist);
    let base = c1 + ex * aa;
    let ey = ex.perp();
    out.push(base + ey * h);
    if h > EPS_GUARD {
        out.push(base - ey * h);
    }
    sort_points(&mut out);
    out
}

/// Пересечение прямой и окружности: прямая `[ax, ay, bx, by]` (`Line2`),
/// окружность `[cx, cy, r]` (`Circle2`). Прямая считается бесконечной; обрезка
/// по виду — за верхним уровнем.
/// Line–circle intersection: the line is `[ax, ay, bx, by]` (`Line2`), the circle
/// is `[cx, cy, r]` (`Circle2`). The line is treated as infinite; clipping by kind
/// belongs to the upper level.
///
/// # Математика / Math
/// `MATH.md` §15: проекция центра на прямую и отступ вдоль прямой.
/// `MATH.md` §15: projection of the centre onto the line and the offset along it.
///
/// # Вырождения / Degeneracies
/// Вырожденная прямая или отсутствие пересечений дают пустой результат;
/// касание — одну точку.
/// A degenerate line or no intersection yields an empty result; tangency one point.
pub fn line_circle(l: &[f64], c: &[f64]) -> SmallVec<Vec2, 2> {
    let mut out: SmallVec<Vec2, 2> = SmallVec::new();
    let a = Vec2 {
        x: at(l, 0),
        y: at(l, 1),
    };
    let b = Vec2 {
        x: at(l, 2),
        y: at(l, 3),
    };
    let ctr = Vec2 {
        x: at(c, 0),
        y: at(c, 1),
    };
    let r = at(c, 2).abs();
    let d = b - a;
    let d2 = d.dot(d);
    if !(d2 > EPS_GUARD) {
        return out;
    }
    let t = (ctr - a).dot(d) / d2;
    let foot = a + d * t;
    let diff = ctr - foot;
    let h2 = r * r - diff.dot(diff);
    if h2 < 0.0 {
        return out;
    }
    let h = h2.sqrt();
    let uhat = d * (1.0 / d2.sqrt());
    out.push(foot + uhat * h);
    if h > EPS_GUARD {
        out.push(foot - uhat * h);
    }
    sort_points(&mut out);
    out
}

/// Численная производная кривой по параметру центральной разностью.
/// Numeric curve derivative by parameter via a central difference.
///
/// # Математика / Math
/// `MATH.md` §15: численное дорешивание после изоляции; шаг мал относительно
/// области, производная нужна только для шага Ньютона.
/// `MATH.md` §15: numeric refinement after isolation; the step is small relative
/// to the domain, the derivative only drives the Newton step.
fn curve_deriv(c: &dyn CurveEval, p: &[f64], t: f64, dom: (f64, f64)) -> Vec2 {
    let span = (dom.1 - dom.0).max(1.0);
    let h = CURVE_DERIV_H_REL * span;
    let t1 = (t - h).clamp(dom.0, dom.1);
    let t2 = (t + h).clamp(dom.0, dom.1);
    if !(t2 > t1) {
        return c.tangent(p, t);
    }
    (c.point(p, t2) - c.point(p, t1)) * (1.0 / (t2 - t1))
}

/// Дорешивание кандидата Ньютоном с демпфированием.
/// Refines a candidate by damped Newton.
fn refine(
    a: &dyn CurveEval,
    b: &dyn CurveEval,
    pa: &[f64],
    pb: &[f64],
    ta0: f64,
    tb0: f64,
    adom: (f64, f64),
    bdom: (f64, f64),
) -> Option<Intersection> {
    let mut ta = ta0;
    let mut tb = tb0;
    let tol2 = INTERSECT_TOL * INTERSECT_TOL;
    for _ in 0..NEWTON_ITERS {
        let fa = a.point(pa, ta);
        let fb = b.point(pb, tb);
        let f = fa - fb;
        if f.dot(f) <= tol2 {
            return Some(Intersection {
                t_a: ta,
                t_b: tb,
                point: (fa + fb) * 0.5,
            });
        }
        let ja = curve_deriv(a, pa, ta, adom);
        let jb = curve_deriv(b, pb, tb, bdom);
        let det = ja.x * (-jb.y) - ja.y * (-jb.x);
        if !(det.abs() > EPS_GUARD) {
            return None;
        }
        let rx = -f.x;
        let ry = -f.y;
        let dta = (rx * (-jb.y) - (-jb.x) * ry) / det;
        let dtb = (ja.x * ry - ja.y * rx) / det;
        if !dta.is_finite() || !dtb.is_finite() {
            return None;
        }
        let cur = f.dot(f);
        let mut lambda = 1.0;
        let mut accepted = false;
        for _ in 0..INTERSECT_BACKTRACK {
            let nta = (ta + lambda * dta).clamp(adom.0, adom.1);
            let ntb = (tb + lambda * dtb).clamp(bdom.0, bdom.1);
            let nf = a.point(pa, nta) - b.point(pb, ntb);
            if nf.dot(nf) < cur {
                ta = nta;
                tb = ntb;
                accepted = true;
                break;
            }
            lambda *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    let fa = a.point(pa, ta);
    let fb = b.point(pb, tb);
    let f = fa - fb;
    if f.dot(f) <= tol2 {
        Some(Intersection {
            t_a: ta,
            t_b: tb,
            point: (fa + fb) * 0.5,
        })
    } else {
        None
    }
}

/// Пересечение двух кривых: изоляция подразбиением и дорешивание Ньютоном.
/// Intersection of two curves: subdivision isolation and Newton refinement.
///
/// # Математика / Math
/// `MATH.md` §15: «для остальных — численное дорешивание после изоляции».
/// Изоляция — по перекрытию боксов отрезков выборок; дорешивание — Ньютон
/// для `P_a(t_a) − P_b(t_b) = 0`.
/// `MATH.md` §15: "for the rest — numeric refinement after isolation". Isolation
/// uses sample-segment box overlap; refinement is Newton on
/// `P_a(t_a) − P_b(t_b) = 0`.
///
/// # Детерминизм / Determinism
/// Обход ячеек и склейка корней — по возрастанию параметров; результат
/// сортируется по `(t_a, t_b)`.
/// Cell traversal and root merging follow ascending parameters; the result is
/// sorted by `(t_a, t_b)`.
///
/// # Сложность / Complexity
/// O(SUBDIV²) проверок плюс Ньютон по кандидатам; итеративно, без рекурсии;
/// буферы выборок inline до `DENSE_LIMIT`.
/// O(SUBDIV²) checks plus Newton on candidates; iterative, non-recursive; sample
/// buffers are inline up to `DENSE_LIMIT`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// Касательные и кратные пересечения могут быть пропущены или склеены;
/// некорректные области дают пустой результат.
/// Tangent and multiple intersections may be missed or merged; invalid domains
/// yield an empty result.
pub fn curve_curve(
    a: &dyn CurveEval,
    b: &dyn CurveEval,
    pa: &[f64],
    pb: &[f64],
) -> SmallVec<Intersection, 8> {
    let mut out: SmallVec<Intersection, 8> = SmallVec::new();
    let adom = a.domain(pa);
    let bdom = b.domain(pb);
    if !(adom.1 > adom.0) || !(bdom.1 > bdom.0) {
        return out;
    }

    let mut sa: SmallVec<Vec2, DENSE_LIMIT> = SmallVec::new();
    let mut sb: SmallVec<Vec2, DENSE_LIMIT> = SmallVec::new();
    let mut ta: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut tb: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    for i in 0..=SUBDIV {
        let fa = i as f64 / SUBDIV as f64;
        let t = adom.0 + (adom.1 - adom.0) * fa;
        ta.push(t);
        sa.push(a.point(pa, t));
        let fb = i as f64 / SUBDIV as f64;
        let t2 = bdom.0 + (bdom.1 - bdom.0) * fb;
        tb.push(t2);
        sb.push(b.point(pb, t2));
    }

    for i in 0..SUBDIV {
        let Some((p0, p1)) = sa.get(i).zip(sa.get(i + 1)) else {
            continue;
        };
        let ba = Box2 {
            min_x: p0.x.min(p1.x),
            min_y: p0.y.min(p1.y),
            max_x: p0.x.max(p1.x),
            max_y: p0.y.max(p1.y),
        };
        for j in 0..SUBDIV {
            let Some((q0, q1)) = sb.get(j).zip(sb.get(j + 1)) else {
                continue;
            };
            let bb = Box2 {
                min_x: q0.x.min(q1.x),
                min_y: q0.y.min(q1.y),
                max_x: q0.x.max(q1.x),
                max_y: q0.y.max(q1.y),
            };
            if !overlap(&ba, &bb, INTERSECT_TOL) {
                continue;
            }
            let ta0 =
                0.5 * (ta.get(i).copied().unwrap_or(0.0) + ta.get(i + 1).copied().unwrap_or(0.0));
            let tb0 =
                0.5 * (tb.get(j).copied().unwrap_or(0.0) + tb.get(j + 1).copied().unwrap_or(0.0));
            if let Some(ix) = refine(a, b, pa, pb, ta0, tb0, adom, bdom) {
                out.push(ix);
            }
        }
    }

    // Сортировка и склейка близких корней. / Sort and merge nearby roots.
    out.sort_by(|x, y| x.t_a.total_cmp(&y.t_a).then(x.t_b.total_cmp(&y.t_b)));
    let mut dedup: SmallVec<Intersection, 8> = SmallVec::new();
    for ix in out.iter() {
        let near = dedup.iter().any(|k| {
            let params_close = (k.t_a - ix.t_a).abs() <= INTERSECT_DEDUP_TOL
                && (k.t_b - ix.t_b).abs() <= INTERSECT_DEDUP_TOL;
            // Периодические параметры: 0 и 2π дают одну и ту же точку.
            // Periodic parameters: 0 and 2π yield the same point.
            let point_close = (k.point - ix.point).norm() <= INTERSECT_DEDUP_TOL;
            params_close || point_close
        });
        if !near {
            dedup.push(*ix);
        }
    }
    dedup
}

#[cfg(test)]
mod tests {
    use super::{circle_circle, curve_curve, line_circle};
    use crate::d2::circle::Circle2;
    use crate::d2::line::{Line2, LineKind};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::Vec2;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn circle_circle_two_intersections() {
        let a = [0.0, 0.0, 1.0];
        let b = [1.0, 0.0, 1.0];
        let pts = circle_circle(&a, &b);
        assert_eq!(pts.len(), 2);
        assert!(close(pts[0].x, 0.5));
        assert!(close(pts[1].x, 0.5));
        assert!(close(pts[0].y.abs(), 0.75f64.sqrt()));
    }

    #[test]
    fn circle_circle_tangent_gives_one_point() {
        let a = [0.0, 0.0, 1.0];
        let b = [2.0, 0.0, 1.0];
        let pts = circle_circle(&a, &b);
        assert_eq!(pts.len(), 1);
        assert!(close(pts[0].x, 1.0));
        assert!(close(pts[0].y, 0.0));
    }

    #[test]
    fn circle_circle_disjoint_is_empty() {
        let a = [0.0, 0.0, 1.0];
        let b = [5.0, 0.0, 1.0];
        assert!(circle_circle(&a, &b).is_empty());
    }

    #[test]
    fn circle_circle_nested_is_empty() {
        let a = [0.0, 0.0, 3.0];
        let b = [0.0, 0.0, 1.0];
        assert!(circle_circle(&a, &b).is_empty());
    }

    #[test]
    fn circle_circle_concentric_is_empty() {
        let a = [1.0, 1.0, 2.0];
        let b = [1.0, 1.0, 2.0];
        assert!(circle_circle(&a, &b).is_empty());
    }

    #[test]
    fn line_circle_through_centre_gives_diameter() {
        let l = [0.0, 0.0, 4.0, 0.0];
        let c = [0.0, 0.0, 1.0];
        let pts = line_circle(&l, &c);
        assert_eq!(pts.len(), 2);
        assert!(close(pts[0].x, -1.0));
        assert!(close(pts[1].x, 1.0));
        assert!(close(pts[0].y, 0.0));
    }

    #[test]
    fn line_circle_outside_is_empty() {
        let l = [0.0, 5.0, 4.0, 5.0];
        let c = [0.0, 0.0, 1.0];
        assert!(line_circle(&l, &c).is_empty());
    }

    #[test]
    fn line_circle_tangent_gives_one_point() {
        let l = [0.0, 1.0, 4.0, 1.0];
        let c = [0.0, 0.0, 1.0];
        let pts = line_circle(&l, &c);
        assert_eq!(pts.len(), 1);
        assert!(close(pts[0].y, 1.0));
    }

    #[test]
    fn line_circle_degenerate_line_is_empty() {
        let l = [1.0, 1.0, 1.0, 1.0];
        let c = [0.0, 0.0, 1.0];
        assert!(line_circle(&l, &c).is_empty());
    }

    #[test]
    fn curve_curve_two_circles_find_two_intersections() {
        let a = [0.0, 0.0, 1.0];
        let b = [1.0, 0.0, 1.0];
        let pts = curve_curve(&Circle2, &Circle2, &a, &b);
        assert_eq!(pts.len(), 2);
        for ix in pts.iter() {
            assert!(close(ix.point.x, 0.5));
            assert!(close(ix.point.y.abs(), 0.75f64.sqrt()));
        }
    }

    #[test]
    fn curve_curve_line_and_circle_find_two_points() {
        let l = Line2 {
            kind: LineKind::Infinite,
        };
        let lp = [-2.0, 0.0, 2.0, 0.0];
        let cp = [0.0, 0.0, 1.0];
        let pts = curve_curve(&l, &Circle2, &lp, &cp);
        assert_eq!(pts.len(), 2);
        let xs = [pts[0].point.x, pts[1].point.x];
        assert!(close(xs[0].min(xs[1]), -1.0));
        assert!(close(xs[0].max(xs[1]), 1.0));
    }

    #[test]
    fn curve_curve_disjoint_is_empty() {
        let a = [0.0, 0.0, 1.0];
        let b = [5.0, 5.0, 1.0];
        let pts = curve_curve(&Circle2, &Circle2, &a, &b);
        assert!(pts.is_empty());
    }

    #[test]
    fn curve_curve_is_deterministic() {
        let a = [0.0, 0.0, 1.0];
        let b = [1.0, 0.0, 1.0];
        let r1 = curve_curve(&Circle2, &Circle2, &a, &b);
        let r2 = curve_curve(&Circle2, &Circle2, &a, &b);
        assert_eq!(r1.len(), r2.len());
        for (x, y) in r1.iter().zip(r2.iter()) {
            assert_eq!(x.t_a.to_bits(), y.t_a.to_bits());
            assert_eq!(x.t_b.to_bits(), y.t_b.to_bits());
        }
    }

    #[test]
    fn curve_curve_results_sorted_by_ta() {
        let a = [0.0, 0.0, 1.0];
        let b = [1.0, 0.0, 1.0];
        let pts = curve_curve(&Circle2, &Circle2, &a, &b);
        for w in pts.windows(2) {
            assert!(w[0].t_a <= w[1].t_a);
        }
    }

    struct InvalidDomainCurve;

    impl crate::queries::eval::CurveEval for InvalidDomainCurve {
        fn point(&self, _p: &[f64], _t: f64) -> Vec2 {
            Vec2::default()
        }

        fn tangent(&self, _p: &[f64], _t: f64) -> Vec2 {
            Vec2::default()
        }

        fn normal(&self, _p: &[f64], _t: f64) -> Vec2 {
            Vec2::default()
        }

        fn curvature(&self, _p: &[f64], _t: f64) -> f64 {
            0.0
        }

        fn domain(&self, _p: &[f64]) -> (f64, f64) {
            (1.0, -1.0)
        }
    }

    #[test]
    fn curve_curve_invalid_domain_is_empty() {
        let c = [0.0, 0.0, 1.0];
        let pts = curve_curve(&InvalidDomainCurve, &Circle2, &[], &c);
        assert!(pts.is_empty());
    }
}
