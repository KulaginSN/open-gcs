// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/bspline.rs
// Назначение: B-сплайн — алгоритм де Бура, годограф производных, кривизна.
// Purpose   : a B-spline — de Boor's algorithm, derivative hodographs, curvature.
//
// Математика: MATH.md §2 (BSpline: 2·#ctrl параметров и DOF, узлы фиксированы),
//             §8 (устойчивые формы), §20 (DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use crate::queries::eval::CurveEval;
use core::any::Any;
use ogcs_core::{EntityId, SmallVec, EPS_GUARD};
use ogcs_math::{Vec2, Vec3};

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT) — inline-ёмкость буферов.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT) — inline buffer capacity.
pub(crate) const DENSE_LIMIT: usize = 64;

/// Буфер контрольных точек. / A control-point buffer.
pub(crate) type Pts = SmallVec<Vec2, DENSE_LIMIT>;
/// Буфер узлов. / A knot buffer.
pub(crate) type Knts = SmallVec<f64, DENSE_LIMIT>;

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
pub(crate) fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Контрольная точка по индексу из плоского блока параметров.
/// A control point by index from the flat parameter block.
#[inline]
pub(crate) fn bspline_ctrl_point(p: &[f64], i: usize) -> Vec2 {
    Vec2 {
        x: at(p, i.saturating_mul(2)),
        y: at(p, i.saturating_mul(2).saturating_add(1)),
    }
}

/// Читает узел; вне границ — ноль. / Reads a knot; zero out of range.
#[inline]
pub(crate) fn knot(knots: &[f64], i: usize) -> f64 {
    knots.get(i).copied().unwrap_or(0.0)
}

/// Интервал узлов, содержащий `t`: наибольший `k` с `knots[k] ≤ t < knots[k+1]`.
/// The knot span containing `t`: the largest `k` with `knots[k] ≤ t < knots[k+1]`.
///
/// `n` — индекс последней контрольной точки. Верхний конец возвращает `n`.
/// `n` is the last control point index. The upper end returns `n`.
///
/// # Детерминизм / Determinism
/// Линейный обход по возрастанию индексов. / Ascending linear scan.
pub(crate) fn find_span(knots: &[f64], degree: usize, n: usize, t: f64) -> usize {
    if n == 0 {
        return 0;
    }
    let upper = knot(knots, n.saturating_add(1));
    if t >= upper {
        return n;
    }
    let lower = knot(knots, degree);
    let first = degree.min(n);
    if t <= lower {
        return first;
    }
    let mut k = first;
    while k < n {
        if t < knot(knots, k.saturating_add(1)) {
            return k;
        }
        k = k.saturating_add(1);
    }
    n
}

/// Алгоритм де Бура: точка B-сплайна при параметре `t`.
/// De Boor's algorithm: the B-spline point at parameter `t`.
///
/// # Математика / Math
/// Итеративная версия рекуррентности де Бура; нулевой знаменатель даёт `α = 0`
/// (кратный узел), результат остаётся конечным.
/// An iterative form of the de Boor recurrence; a zero denominator yields `α = 0`
/// (a repeated knot) and the result stays finite.
///
/// # Сложность / Complexity
/// O(p²), без аллокаций при `n ≤ DENSE_LIMIT`; итеративно, без рекурсии (A9).
/// O(p²), allocation-free for `n ≤ DENSE_LIMIT`; iterative, non-recursive (A9).
pub(crate) fn deboor(pts: &[Vec2], knots: &[f64], degree: usize, t: f64) -> Vec2 {
    let n = pts.len();
    if n == 0 {
        return Vec2::default();
    }
    let p = degree.min(n.saturating_sub(1));
    let k = find_span(knots, p, n.saturating_sub(1), t);
    let mut buf: Pts = SmallVec::new();
    for j in 0..=p {
        let idx = (k.saturating_add(j)).saturating_sub(p);
        buf.push(pts.get(idx).copied().unwrap_or_default());
    }
    for r in 1..=p {
        for j in (r..=p).rev() {
            let gi = (k.saturating_add(j)).saturating_sub(p);
            let denom = knot(
                knots,
                gi.saturating_add(p).saturating_sub(r).saturating_add(1),
            ) - knot(knots, gi);
            let alpha = if denom.abs() > EPS_GUARD {
                (t - knot(knots, gi)) / denom
            } else {
                0.0
            };
            let prev = buf.get(j.saturating_sub(1)).copied().unwrap_or_default();
            let cur = buf.get(j).copied().unwrap_or_default();
            if let Some(slot) = buf.get_mut(j) {
                *slot = prev + (cur - prev) * alpha;
            }
        }
    }
    buf.get(p).copied().unwrap_or_default()
}

/// Сплайн-производная: контрольные точки, узлы и степень годографа.
/// The derivative spline: control points, knots and the hodograph degree.
///
/// # Математика / Math
/// `D_i = p·(P_{i+1} − P_i)/(t_{i+p+1} − t_{i+1})`; узлы — исходные без первого
/// и последнего. Нулевой знаменатель даёт нулевую контрольную точку.
/// `D_i = p·(P_{i+1} − P_i)/(t_{i+p+1} − t_{i+1})`; the knots are the original ones
/// without the first and last. A zero denominator yields a zero control point.
pub(crate) fn diff_spline(pts: &[Vec2], knots: &[f64], degree: usize) -> (Pts, Knts, usize) {
    let n = pts.len();
    let p = degree.min(n.saturating_sub(1));
    if p == 0 || n < 2 {
        return (Pts::new(), Knts::new(), 0);
    }
    let mut dpts: Pts = SmallVec::new();
    for i in 0..n.saturating_sub(1) {
        let denom =
            knot(knots, i.saturating_add(p).saturating_add(1)) - knot(knots, i.saturating_add(1));
        let diff = pts.get(i.saturating_add(1)).copied().unwrap_or_default()
            - pts.get(i).copied().unwrap_or_default();
        let v = if denom.abs() > EPS_GUARD {
            diff * (p as f64 / denom)
        } else {
            Vec2::default()
        };
        dpts.push(v);
    }
    let mut dknots: Knts = SmallVec::new();
    for i in 1..knots.len().saturating_sub(1) {
        dknots.push(knot(knots, i));
    }
    (dpts, dknots, p.saturating_sub(1))
}

/// B-сплайн: степень, ссылки на контрольные точки и фиксированный вектор узлов.
/// A B-spline: the degree, control-point references and a fixed knot vector.
///
/// # Математика / Math
/// `MATH.md` §2: `BSpline | 2·#ctrl (узлы фикс.) | 2·#ctrl` — контрольные точки
/// входят в собственный блок параметров сущности; `ctrl` хранит ссылки для
/// верхнего уровня, `knots` — данные фиксированной параметризации.
/// `MATH.md` §2: `BSpline | 2·#ctrl (knots fixed) | 2·#ctrl` — the control points
/// live in the entity's own parameter block; `ctrl` holds references for the
/// upper level, `knots` is fixed parameterization data.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины; узлы и параметр безразмерные.
/// Dimensionless internal length units; knots and the parameter are dimensionless.
///
/// # Сложность / Complexity
/// O(p²) на точку (де Бур), без аллокаций при `#ctrl ≤ DENSE_LIMIT`.
/// O(p²) per point (de Boor), allocation-free for `#ctrl ≤ DENSE_LIMIT`.
///
/// # Вырождения / Degeneracies
/// Пустой список контрольных точек — нулевая кривая; кратные узлы обрабатываются
/// защитой знаменателя. Область — `[knots[p], knots[m−p]]`, при некорректном
/// векторе узлов — `[0, 1]`.
/// An empty control list is the zero curve; repeated knots are handled by the
/// denominator guard. The domain is `[knots[p], knots[m−p]]`, falling back to
/// `[0, 1]` for an invalid knot vector.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BSpline2 {
    /// Степень сплайна. / The spline degree.
    pub degree: u8,
    /// Ссылки на контрольные точки (метаданные верхнего уровня).
    /// References to the control points (upper-level metadata).
    pub ctrl: Vec<EntityId>,
    /// Фиксированный вектор узлов. / The fixed knot vector.
    pub knots: Vec<f64>,
}

impl BSpline2 {
    /// Буфер контрольных точек из блока параметров.
    /// The control-point buffer from the parameter block.
    pub(crate) fn points(&self, p: &[f64]) -> Pts {
        let mut out: Pts = SmallVec::new();
        for i in 0..self.ctrl.len() {
            out.push(bspline_ctrl_point(p, i));
        }
        out
    }

    /// Эффективная степень (не выше `#ctrl − 1`).
    /// The effective degree (no higher than `#ctrl − 1`).
    pub(crate) fn eff_degree(&self) -> usize {
        let n = self.ctrl.len();
        (self.degree as usize).min(n.saturating_sub(1))
    }
}

impl Entity for BSpline2 {
    fn kind(&self) -> EntityKind {
        EntityKind::BSpline
    }

    fn param_count(&self) -> usize {
        self.ctrl.len().saturating_mul(2)
    }

    fn dof(&self) -> usize {
        self.param_count()
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// B-сплайн не требует ренормализации параметров.
    /// A B-spline needs no parameter renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Габариты контрольного многоугольника: сплайн лежит в его выпуклой оболочке.
    /// Bounds of the control polygon: the spline lies in its convex hull.
    fn bbox(&self, p: &[f64]) -> BBox {
        let mut out = BBox::default();
        for i in 0..self.ctrl.len() {
            let v = bspline_ctrl_point(p, i);
            let c = Vec3 {
                x: v.x,
                y: v.y,
                z: 0.0,
            };
            out.union(&BBox { min: c, max: c });
        }
        out
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

impl CurveEval for BSpline2 {
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        let pts = self.points(p);
        deboor(&pts, &self.knots, self.eff_degree(), t)
    }

    /// Единичная касательная по годографу; при вырождении — `+X`.
    /// The unit tangent from the hodograph; `+X` on degeneracy.
    fn tangent(&self, p: &[f64], t: f64) -> Vec2 {
        let pts = self.points(p);
        let (d1, k1, deg1) = diff_spline(&pts, &self.knots, self.eff_degree());
        let v = deboor(&d1, &k1, deg1, t);
        match v.normalized() {
            Some(u) => u,
            None => Vec2 { x: 1.0, y: 0.0 },
        }
    }

    /// Нормаль `perp(T̂)`. / The normal `perp(T̂)`.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна `κ = |cross(P′, P″)| / |P′|³` по годографам.
    /// Curvature `κ = |cross(P′, P″)| / |P′|³` from the hodographs.
    fn curvature(&self, p: &[f64], t: f64) -> f64 {
        let pts = self.points(p);
        let deg = self.eff_degree();
        let (d1, k1, deg1) = diff_spline(&pts, &self.knots, deg);
        let (d2, k2, deg2) = diff_spline(&d1, &k1, deg1);
        let v1 = deboor(&d1, &k1, deg1, t);
        let v2 = deboor(&d2, &k2, deg2, t);
        let n = v1.norm();
        if !(n > EPS_GUARD) {
            return 0.0;
        }
        v1.cross(v2).abs() / (n * n * n)
    }

    /// Область `[knots[p], knots[m−p]]`; при некорректных узлах — `[0, 1]`.
    /// The domain `[knots[p], knots[m−p]]`; `[0, 1]` for an invalid knot vector.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        let deg = self.eff_degree();
        let m = self.knots.len();
        let hi_idx = m.saturating_sub(1).saturating_sub(deg);
        let lo = knot(&self.knots, deg);
        let hi = knot(&self.knots, hi_idx);
        if hi > lo {
            (lo, hi)
        } else {
            (0.0, 1.0)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::BSpline2;
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use ogcs_core::{Arena, EntityId, EntityTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_ctrl(n: usize) -> Vec<EntityId> {
        let mut arena = Arena::<EntityTag>::new();
        let mut out = Vec::new();
        for _ in 0..n {
            out.push(arena.insert(EntityTag));
        }
        out
    }

    /// Квадратичный сплайн Безье: узлы [0,0,0,1,1,1].
    /// A quadratic Bézier spline: knots [0,0,0,1,1,1].
    fn quadratic_bezier() -> (BSpline2, [f64; 6]) {
        let b = BSpline2 {
            degree: 2,
            ctrl: make_ctrl(3),
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        };
        (b, [0.0, 0.0, 1.0, 1.0, 2.0, 0.0])
    }

    /// Линейный сплайн из трёх точек: узлы [0, 0, 0.5, 1, 1].
    /// A linear three-point spline: knots [0, 0, 0.5, 1, 1].
    fn linear_spline() -> (BSpline2, [f64; 6]) {
        let b = BSpline2 {
            degree: 1,
            ctrl: make_ctrl(3),
            knots: vec![0.0, 0.0, 0.5, 1.0, 1.0],
        };
        (b, [0.0, 0.0, 2.0, 2.0, 4.0, 0.0])
    }

    #[test]
    fn bspline2_param_count_and_dof_match_math_table() {
        let (b, _) = quadratic_bezier();
        assert_eq!(b.param_count(), 6);
        assert_eq!(b.dof(), 6);
        assert_eq!(b.kind(), EntityKind::BSpline);
    }

    #[test]
    fn bspline2_clamped_endpoints_match_first_and_last_control() {
        let (b, p) = quadratic_bezier();
        let a = b.point(&p, 0.0);
        let c = b.point(&p, 1.0);
        assert!(close(a.x, 0.0));
        assert!(close(a.y, 0.0));
        assert!(close(c.x, 2.0));
        assert!(close(c.y, 0.0));
    }

    #[test]
    fn bspline2_quadratic_midpoint_matches_bezier_formula() {
        // P(½) = ¼P₀ + ½P₁ + ¼P₂ = (1, 0.5)
        let (b, p) = quadratic_bezier();
        let m = b.point(&p, 0.5);
        assert!(close(m.x, 1.0));
        assert!(close(m.y, 0.5));
    }

    #[test]
    fn bspline2_linear_spline_interpolates_control_points() {
        let (b, p) = linear_spline();
        let a = b.point(&p, 0.0);
        let m = b.point(&p, 0.5);
        let c = b.point(&p, 1.0);
        assert!(close(a.x, 0.0));
        assert!(close(m.x, 2.0));
        assert!(close(m.y, 2.0));
        assert!(close(c.x, 4.0));
    }

    #[test]
    fn bspline2_linear_spline_mid_segment_points() {
        let (b, p) = linear_spline();
        let q = b.point(&p, 0.25);
        assert!(close(q.x, 1.0));
        assert!(close(q.y, 1.0));
    }

    #[test]
    fn bspline2_collinear_controls_have_zero_curvature() {
        let b = BSpline2 {
            degree: 2,
            ctrl: make_ctrl(3),
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        };
        let p = [0.0, 0.0, 1.0, 0.0, 2.0, 0.0];
        assert!(close(b.curvature(&p, 0.5), 0.0));
    }

    #[test]
    fn bspline2_tangent_and_normal_are_orthonormal() {
        let (b, p) = quadratic_bezier();
        let t = b.tangent(&p, 0.3);
        let n = b.normal(&p, 0.3);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn bspline2_tangent_of_linear_spline_follows_segment() {
        let (b, p) = linear_spline();
        let t0 = b.tangent(&p, 0.25);
        assert!(close(t0.x, t0.y));
        let t1 = b.tangent(&p, 0.75);
        assert!(close(t1.x, -t1.y));
    }

    #[test]
    fn bspline2_domain_follows_clamped_knots() {
        let (b, p) = quadratic_bezier();
        assert_eq!(b.domain(&p), (0.0, 1.0));
    }

    #[test]
    fn bspline2_domain_falls_back_to_unit_interval() {
        let b = BSpline2 {
            degree: 2,
            ctrl: make_ctrl(3),
            knots: vec![1.0],
        };
        let p = [0.0; 6];
        assert_eq!(b.domain(&p), (0.0, 1.0));
    }

    #[test]
    fn bspline2_has_no_internal_residuals() {
        let (b, p) = quadratic_bezier();
        let mut r = [4.0; 1];
        assert_eq!(b.internal_residuals(&p, &mut r), 0);
        assert!(close(r[0], 4.0));
    }

    #[test]
    fn bspline2_normalize_is_idempotent() {
        let (b, _) = quadratic_bezier();
        let mut p = [0.0, 0.0, 1.0, 1.0, 2.0, 0.0];
        b.normalize(&mut p);
        let once = p;
        b.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn bspline2_bbox_is_control_hull_box() {
        let (b, p) = quadratic_bezier();
        let bb = b.bbox(&p);
        assert!(close(bb.min.x, 0.0));
        assert!(close(bb.max.x, 2.0));
        assert!(close(bb.max.y, 1.0));
    }

    #[test]
    fn bspline2_points_stay_inside_bbox() {
        let (b, p) = quadratic_bezier();
        let bb = b.bbox(&p);
        for k in 0..11 {
            let t = f64::from(k) / 10.0;
            let v = b.point(&p, t);
            assert!(v.x >= bb.min.x - 1.0e-9 && v.x <= bb.max.x + 1.0e-9);
            assert!(v.y >= bb.min.y - 1.0e-9 && v.y <= bb.max.y + 1.0e-9);
        }
    }

    #[test]
    fn bspline2_empty_controls_give_zero_curve() {
        let b = BSpline2 {
            degree: 2,
            ctrl: Vec::new(),
            knots: vec![0.0, 1.0],
        };
        let v = b.point(&[], 0.5);
        assert!(close(v.x, 0.0));
        assert!(close(v.y, 0.0));
        assert!(close(b.curvature(&[], 0.5), 0.0));
        assert_eq!(b.param_count(), 0);
    }

    #[test]
    fn bspline2_repeated_interior_knot_stays_finite() {
        let b = BSpline2 {
            degree: 2,
            ctrl: make_ctrl(4),
            knots: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        };
        let p = [0.0, 0.0, 1.0, 2.0, 2.0, -1.0, 3.0, 0.0];
        let v = b.point(&p, 0.5);
        assert!(v.x.is_finite());
        assert!(v.y.is_finite());
        assert!(b.curvature(&p, 0.5).is_finite());
    }

    #[test]
    fn bspline2_as_any_downcasts() {
        let (b, _) = quadratic_bezier();
        let e: &dyn Entity = &b;
        assert!(e.as_any().downcast_ref::<BSpline2>().is_some());
    }
}
