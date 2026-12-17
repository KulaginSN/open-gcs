// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/bezier.rs
// Назначение: кривая Безье — схема де Кастельжо, годограф и кривизна.
// Purpose   : a Bézier curve — de Casteljau's scheme, the hodograph and curvature.
//
// Математика: MATH.md §2 (Bezier степени n: 2(n+1) параметров и DOF),
//             §8 (устойчивые формы), §19 (горячий цикл без аллокаций), §20 (DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use crate::queries::eval::CurveEval;
use core::any::Any;
use ogcs_core::{EntityId, SmallVec, EPS_GUARD};
use ogcs_math::{Vec2, Vec3};

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT) — inline-ёмкость буфера.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT) — inline buffer capacity.
const DENSE_LIMIT: usize = 64;

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Контрольная точка по индексу. / A control point by index.
#[inline]
fn ctrl_point(p: &[f64], i: usize) -> Vec2 {
    Vec2 {
        x: at(p, i.saturating_mul(2)),
        y: at(p, i.saturating_mul(2).saturating_add(1)),
    }
}

/// Схема де Кастельжо на месте: устойчивое вычисление точки.
/// In-place de Casteljau scheme: stable point evaluation.
///
/// Итеративно, без рекурсии (A9); буфер переиспользуется.
/// Iterative, non-recursive (A9); the buffer is reused.
fn casteljau(pts: &mut SmallVec<Vec2, DENSE_LIMIT>, t: f64) -> Vec2 {
    let mut n = pts.len();
    while n > 1 {
        let last = n.saturating_sub(1);
        for i in 0..last {
            let a = pts.get(i).copied().unwrap_or_default();
            let b = pts.get(i.saturating_add(1)).copied().unwrap_or_default();
            if let Some(slot) = pts.get_mut(i) {
                *slot = a + (b - a) * t;
            }
        }
        n = last;
    }
    pts.first().copied().unwrap_or_default()
}

/// Кривая Безье степени `degree` с плоским блоком контрольных точек.
/// A Bézier curve of degree `degree` with a flat block of control points.
///
/// # Математика / Math
/// `MATH.md` §2: `Bezier степени n | 2(n+1) | 2(n+1)` — контрольные точки входят
/// в собственный блок параметров сущности; поле `ctrl` хранит ссылки для
/// верхнего уровня и на раскладку не влияет.
/// `MATH.md` §2: `Bezier of degree n | 2(n+1) | 2(n+1)` — the control points live
/// in the entity's own parameter block; the `ctrl` field holds references for the
/// upper level and does not affect the layout.
///
/// # Вычисление / Evaluation
/// Точка — схема де Кастельжо; производные — годограф:
/// `P′ = n·Σ B_{i,n−1}(P_{i+1} − P_i)`, `P″ = n(n−1)·Σ B_{i,n−2}(P_{i+2} − 2P_{i+1} + P_i)`.
/// The point uses de Casteljau; derivatives use the hodograph as above.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины; параметр `t ∈ [0, 1]`.
/// Dimensionless internal length units; the parameter `t ∈ [0, 1]`.
///
/// # Сложность / Complexity
/// O(n²) на точку, без аллокаций при `n + 1 ≤ DENSE_LIMIT`.
/// O(n²) per point, allocation-free while `n + 1 ≤ DENSE_LIMIT`.
///
/// # Вырождения / Degeneracies
/// Степень 0 — точка; нулевая производная → касательная `+X`, кривизна `0`.
/// Degree 0 is a point; a zero derivative gives the `+X` tangent and zero curvature.
///
/// # Ошибки / Errors
/// Паник нет; короткий срез параметров читается как нули.
/// No panics; a short parameter slice reads as zeros.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Bezier2 {
    /// Степень кривой. / The curve degree.
    pub degree: u8,
    /// Ссылки на контрольные точки (метаданные верхнего уровня).
    /// References to the control points (upper-level metadata).
    pub ctrl: Vec<EntityId>,
}

impl Bezier2 {
    /// Число контрольных точек. / The number of control points.
    fn n_points(&self) -> usize {
        (self.degree as usize).saturating_add(1)
    }

    /// Буфер контрольных точек. / The control-point buffer.
    fn points(&self, p: &[f64]) -> SmallVec<Vec2, DENSE_LIMIT> {
        let mut out: SmallVec<Vec2, DENSE_LIMIT> = SmallVec::new();
        for i in 0..self.n_points() {
            out.push(ctrl_point(p, i));
        }
        out
    }

    /// Буфер годографа первой производной. / The first-derivative hodograph buffer.
    fn first_diff(&self, p: &[f64]) -> SmallVec<Vec2, DENSE_LIMIT> {
        let mut out: SmallVec<Vec2, DENSE_LIMIT> = SmallVec::new();
        let n = self.degree as usize;
        if n == 0 {
            return out;
        }
        let k = n as f64;
        for i in 0..n {
            out.push((ctrl_point(p, i.saturating_add(1)) - ctrl_point(p, i)) * k);
        }
        out
    }

    /// Буфер годографа второй производной. / The second-derivative hodograph buffer.
    fn second_diff(&self, p: &[f64]) -> SmallVec<Vec2, DENSE_LIMIT> {
        let mut out: SmallVec<Vec2, DENSE_LIMIT> = SmallVec::new();
        let n = self.degree as usize;
        if n < 2 {
            return out;
        }
        let k = n.saturating_mul(n.saturating_sub(1)) as f64;
        for i in 0..n.saturating_sub(1) {
            let a = ctrl_point(p, i);
            let b = ctrl_point(p, i.saturating_add(1));
            let c = ctrl_point(p, i.saturating_add(2));
            out.push((c - b * 2.0 + a) * k);
        }
        out
    }
}

impl Entity for Bezier2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Bezier2
    }

    fn param_count(&self) -> usize {
        self.n_points().saturating_mul(2)
    }

    fn dof(&self) -> usize {
        self.param_count()
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Кривая Безье не требует ренормализации параметров.
    /// A Bézier curve needs no parameter renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Габариты контрольного многоугольника: кривая лежит в его выпуклой оболочке.
    /// Bounds of the control polygon: the curve lies in its convex hull.
    fn bbox(&self, p: &[f64]) -> BBox {
        let mut out = BBox::default();
        for i in 0..self.n_points() {
            let v = ctrl_point(p, i);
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

impl CurveEval for Bezier2 {
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        let mut pts = self.points(p);
        casteljau(&mut pts, t)
    }

    /// Единичная касательная по годографу; при вырождении — `+X`.
    /// The unit tangent from the hodograph; `+X` on degeneracy.
    fn tangent(&self, p: &[f64], t: f64) -> Vec2 {
        let mut pts = self.first_diff(p);
        let d1 = casteljau(&mut pts, t);
        match d1.normalized() {
            Some(u) => u,
            None => Vec2 { x: 1.0, y: 0.0 },
        }
    }

    /// Нормаль `perp(T̂)`. / The normal `perp(T̂)`.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна `κ = |cross(P′, P″)| / |P′|³`.
    /// Curvature `κ = |cross(P′, P″)| / |P′|³`.
    fn curvature(&self, p: &[f64], t: f64) -> f64 {
        let mut f = self.first_diff(p);
        let mut s = self.second_diff(p);
        let d1 = casteljau(&mut f, t);
        let d2 = casteljau(&mut s, t);
        let n = d1.norm();
        if !(n > EPS_GUARD) {
            return 0.0;
        }
        d1.cross(d2).abs() / (n * n * n)
    }

    /// Стандартный параметр `[0, 1]`. / The standard parameter `[0, 1]`.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        (0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::Bezier2;
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn linear() -> Bezier2 {
        Bezier2 {
            degree: 1,
            ctrl: Vec::new(),
        }
    }

    fn quadratic() -> Bezier2 {
        Bezier2 {
            degree: 2,
            ctrl: Vec::new(),
        }
    }

    fn cubic() -> Bezier2 {
        Bezier2 {
            degree: 3,
            ctrl: Vec::new(),
        }
    }

    #[test]
    fn bezier2_param_count_and_dof_match_math_table() {
        assert_eq!(linear().param_count(), 4);
        assert_eq!(linear().dof(), 4);
        assert_eq!(quadratic().param_count(), 6);
        assert_eq!(cubic().param_count(), 8);
        assert_eq!(cubic().dof(), 8);
        assert_eq!(cubic().kind(), EntityKind::Bezier2);
    }

    #[test]
    fn bezier2_linear_endpoints_match_control_points() {
        let p = [1.0, 2.0, 5.0, 6.0];
        let a = linear().point(&p, 0.0);
        let b = linear().point(&p, 1.0);
        assert!(close(a.x, 1.0));
        assert!(close(a.y, 2.0));
        assert!(close(b.x, 5.0));
        assert!(close(b.y, 6.0));
    }

    #[test]
    fn bezier2_linear_midpoint_is_average() {
        let p = [0.0, 0.0, 4.0, 2.0];
        let m = linear().point(&p, 0.5);
        assert!(close(m.x, 2.0));
        assert!(close(m.y, 1.0));
    }

    #[test]
    fn bezier2_quadratic_midpoint_matches_formula() {
        // P(½) = ¼P₀ + ½P₁ + ¼P₂
        let p = [0.0, 0.0, 1.0, 1.0, 2.0, 0.0];
        let m = quadratic().point(&p, 0.5);
        assert!(close(m.x, 1.0));
        assert!(close(m.y, 0.5));
    }

    #[test]
    fn bezier2_quadratic_curvature_at_midpoint_matches_analytic() {
        // P′ = (2,0), P″ = (0,−4) → κ = 8 / 8 = 1
        let p = [0.0, 0.0, 1.0, 1.0, 2.0, 0.0];
        assert!(close(quadratic().curvature(&p, 0.5), 1.0));
    }

    #[test]
    fn bezier2_cubic_endpoints_match_outer_controls() {
        let p = [0.0, 0.0, 1.0, 2.0, 3.0, 2.0, 4.0, 0.0];
        let a = cubic().point(&p, 0.0);
        let b = cubic().point(&p, 1.0);
        assert!(close(a.x, 0.0));
        assert!(close(b.x, 4.0));
        assert!(close(b.y, 0.0));
    }

    #[test]
    fn bezier2_cubic_tangent_at_start_follows_first_edge() {
        let p = [0.0, 0.0, 1.0, 1.0, 3.0, 2.0, 4.0, 0.0];
        let t = cubic().tangent(&p, 0.0);
        assert!(close(t.norm(), 1.0));
        assert!(close(t.x, t.y));
    }

    #[test]
    fn bezier2_linear_curvature_is_zero() {
        let p = [0.0, 0.0, 4.0, 2.0];
        assert!(close(linear().curvature(&p, 0.3), 0.0));
    }

    #[test]
    fn bezier2_degree_zero_is_constant_point() {
        let b = Bezier2 {
            degree: 0,
            ctrl: Vec::new(),
        };
        let p = [2.0, 3.0];
        assert_eq!(b.param_count(), 2);
        let v = b.point(&p, 0.7);
        assert!(close(v.x, 2.0));
        assert!(close(v.y, 3.0));
        assert!(close(b.curvature(&p, 0.7), 0.0));
        assert!(close(b.tangent(&p, 0.7).norm(), 1.0));
    }

    #[test]
    fn bezier2_has_no_internal_residuals() {
        let mut r = [6.0; 1];
        assert_eq!(cubic().internal_residuals(&[0.0; 8], &mut r), 0);
        assert!(close(r[0], 6.0));
    }

    #[test]
    fn bezier2_normalize_is_idempotent() {
        let mut p = [0.0, 0.0, 1.0, 1.0, 2.0, 0.0];
        quadratic().normalize(&mut p);
        let once = p;
        quadratic().normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn bezier2_bbox_is_control_hull_box() {
        let p = [0.0, -1.0, 1.0, 3.0, 2.0, 0.0];
        let b = quadratic().bbox(&p);
        assert!(close(b.min.x, 0.0));
        assert!(close(b.max.x, 2.0));
        assert!(close(b.min.y, -1.0));
        assert!(close(b.max.y, 3.0));
    }

    #[test]
    fn bezier2_points_stay_inside_bbox() {
        let p = [0.0, -1.0, 1.0, 3.0, 2.0, 0.0];
        let c = quadratic();
        let b = c.bbox(&p);
        for k in 0..11 {
            let t = f64::from(k) / 10.0;
            let v = c.point(&p, t);
            assert!(v.x >= b.min.x - 1.0e-9 && v.x <= b.max.x + 1.0e-9);
            assert!(v.y >= b.min.y - 1.0e-9 && v.y <= b.max.y + 1.0e-9);
        }
    }

    #[test]
    fn bezier2_tangent_and_normal_are_orthonormal() {
        let p = [0.0, 0.0, 1.0, 1.0, 2.0, 0.0];
        let c = quadratic();
        let t = c.tangent(&p, 0.25);
        let n = c.normal(&p, 0.25);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn bezier2_domain_is_unit_interval() {
        assert_eq!(cubic().domain(&[0.0; 8]), (0.0, 1.0));
    }

    #[test]
    fn bezier2_short_slice_reads_zeros() {
        let v = quadratic().point(&[1.0], 0.0);
        assert!(close(v.x, 1.0));
        assert!(close(v.y, 0.0));
    }

    #[test]
    fn bezier2_as_any_downcasts() {
        let c = cubic();
        let e: &dyn Entity = &c;
        assert!(e.as_any().downcast_ref::<Bezier2>().is_some());
    }
}
