// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/ellipse.rs
// Назначение: эллипс — центр, полуоси и угол поворота; вычисление и кривизна.
// Purpose   : an ellipse — centre, semi-axes and rotation angle; evaluation and curvature.
//
// Математика: MATH.md §2 (Ellipse: cx, cy, a, b, θ → 5 DOF), §8 (нормализация углов),
//             §4 (EqualCurvature: κ по формулам кривизны)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use crate::queries::eval::CurveEval;
use core::any::Any;
use core::f64::consts::TAU;
use ogcs_core::EPS_GUARD;
use ogcs_math::{wrap_pi, Rot2, Vec2, Vec3};

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Эллипс: параметры `cx, cy, a, b, θ`.
/// An ellipse: parameters `cx, cy, a, b, θ`.
///
/// # Математика / Math
/// `MATH.md` §2: `Ellipse | cx, cy, a, b, θ | 5 DOF`, внутренних невязок нет.
/// `MATH.md` §2: `Ellipse | cx, cy, a, b, θ | 5 DOF`, no internal residuals.
///
/// # Параметризация / Parameterization
/// `P(t) = c + Rot(θ)·(a·cos t, b·sin t)`, `t ∈ [0, 2π]`.
/// `P(t) = c + Rot(θ)·(a·cos t, b·sin t)`, `t ∈ [0, 2π]`.
///
/// # Единицы / Units
/// Центр и полуоси — безразмерные внутренние единицы длины; углы в радианах.
/// Centre and semi-axes are dimensionless internal length units; angles in radians.
///
/// # Вырождения / Degeneracies
/// Нулевые полуоси: касательная берётся как `+X`, кривизна нулевая.
/// Zero semi-axes: the tangent falls back to `+X`, the curvature is zero.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ellipse2;

impl Ellipse2 {
    /// Индекс `cx`. / Index of `cx`.
    const CX: usize = 0;
    /// Индекс `cy`. / Index of `cy`.
    const CY: usize = 1;
    /// Индекс `a`. / Index of `a`.
    const A: usize = 2;
    /// Индекс `b`. / Index of `b`.
    const B: usize = 3;
    /// Индекс `θ`. / Index of `θ`.
    const THETA: usize = 4;

    /// Центр эллипса. / The ellipse centre.
    fn center(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::CX),
            y: at(p, Self::CY),
        }
    }

    /// Поворот локального базиса. / Rotation of the local basis.
    fn rot(p: &[f64]) -> Rot2 {
        Rot2::from_angle(at(p, Self::THETA))
    }

    /// Точка, первая и вторая производные по параметру `t`.
    /// The point, first and second derivatives at parameter `t`.
    fn jet(p: &[f64], t: f64) -> (Vec2, Vec2, Vec2) {
        let a = at(p, Self::A);
        let b = at(p, Self::B);
        let rot = Self::rot(p);
        let (s, c) = (t.sin(), t.cos());
        let point = Self::center(p) + rot.apply(Vec2 { x: a * c, y: b * s });
        let d1 = rot.apply(Vec2 {
            x: -a * s,
            y: b * c,
        });
        let d2 = rot.apply(Vec2 {
            x: -a * c,
            y: -b * s,
        });
        (point, d1, d2)
    }

    /// Полуразмеры осевого габарита повёрнутого эллипса.
    /// Half-extents of the axis-aligned box of the rotated ellipse.
    fn half_extents(p: &[f64]) -> (f64, f64) {
        let a = at(p, Self::A).abs();
        let b = at(p, Self::B).abs();
        let th = at(p, Self::THETA);
        let (s, c) = (th.sin(), th.cos());
        ((a * c).hypot(b * s), (a * s).hypot(b * c))
    }
}

impl Entity for Ellipse2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Ellipse2
    }

    fn param_count(&self) -> usize {
        5
    }

    fn dof(&self) -> usize {
        5
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Полуоси приводятся к неотрицательным, угол — в `(−π, π]`.
    /// Semi-axes are made non-negative, the angle is wrapped into `(−π, π]`.
    ///
    /// # Математика / Math
    /// `MATH.md` §8: `wrap_pi`; полуось — неотрицательная длина.
    /// `MATH.md` §8: `wrap_pi`; a semi-axis is a non-negative length.
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::A) {
            *slot = slot.abs();
        }
        if let Some(slot) = p.get_mut(Self::B) {
            *slot = slot.abs();
        }
        if let Some(slot) = p.get_mut(Self::THETA) {
            *slot = wrap_pi(*slot);
        }
    }

    fn bbox(&self, p: &[f64]) -> BBox {
        let c = Self::center(p);
        let (hx, hy) = Self::half_extents(p);
        BBox {
            min: Vec3 {
                x: c.x - hx,
                y: c.y - hy,
                z: 0.0,
            },
            max: Vec3 {
                x: c.x + hx,
                y: c.y + hy,
                z: 0.0,
            },
        }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

impl CurveEval for Ellipse2 {
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        Self::jet(p, t).0
    }

    /// Единичная касательная; при вырождении — `+X`.
    /// The unit tangent; `+X` on degeneracy.
    fn tangent(&self, p: &[f64], t: f64) -> Vec2 {
        let (_, d1, _) = Self::jet(p, t);
        match d1.normalized() {
            Some(u) => u,
            None => Vec2 { x: 1.0, y: 0.0 },
        }
    }

    /// Нормаль `perp(T̂)` — слева от направления обхода.
    /// The normal `perp(T̂)` — to the left of the traversal direction.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна `κ = |cross(P′, P″)| / |P′|³`.
    /// Curvature `κ = |cross(P′, P″)| / |P′|³`.
    ///
    /// # Математика / Math
    /// `MATH.md` §4 (EqualCurvature): кривизна по формулам кривизны.
    /// `MATH.md` §4 (EqualCurvature): curvature from the curvature formulas.
    fn curvature(&self, p: &[f64], t: f64) -> f64 {
        let (_, d1, d2) = Self::jet(p, t);
        let n = d1.norm();
        if !(n > EPS_GUARD) {
            return 0.0;
        }
        d1.cross(d2).abs() / (n * n * n)
    }

    /// Полный оборот `[0, 2π]`. / The full turn `[0, 2π]`.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        (0.0, TAU)
    }
}

#[cfg(test)]
mod tests {
    use super::Ellipse2;
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use core::f64::consts::{FRAC_PI_2, PI, TAU};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> [f64; 5] {
        [1.0, 2.0, 3.0, 2.0, 0.0]
    }

    #[test]
    fn ellipse2_param_count_and_dof_match_math_table() {
        assert_eq!(Ellipse2.param_count(), 5);
        assert_eq!(Ellipse2.dof(), 5);
        assert_eq!(Ellipse2.kind(), EntityKind::Ellipse2);
    }

    #[test]
    fn ellipse2_point_at_zero_is_major_axis_end() {
        let v = Ellipse2.point(&sample(), 0.0);
        assert!(close(v.x, 4.0));
        assert!(close(v.y, 2.0));
    }

    #[test]
    fn ellipse2_point_at_quarter_turn_is_minor_axis_end() {
        let v = Ellipse2.point(&sample(), FRAC_PI_2);
        assert!(close(v.x, 1.0));
        assert!(close(v.y, 4.0));
    }

    #[test]
    fn ellipse2_rotation_rotates_the_axes() {
        let p = [0.0, 0.0, 3.0, 2.0, FRAC_PI_2];
        let v = Ellipse2.point(&p, 0.0);
        assert!(close(v.x, 0.0));
        assert!(close(v.y, 3.0));
    }

    #[test]
    fn ellipse2_has_no_internal_residuals() {
        let mut r = [3.0; 1];
        assert_eq!(Ellipse2.internal_residuals(&sample(), &mut r), 0);
        assert!(close(r[0], 3.0));
    }

    #[test]
    fn ellipse2_normalize_makes_axes_non_negative() {
        let mut p = [0.0, 0.0, -3.0, -2.0, 0.0];
        Ellipse2.normalize(&mut p);
        assert!(close(p[2], 3.0));
        assert!(close(p[3], 2.0));
    }

    #[test]
    fn ellipse2_normalize_wraps_angle() {
        let mut p = [0.0, 0.0, 3.0, 2.0, 3.0 * PI];
        Ellipse2.normalize(&mut p);
        assert!(close(p[4], PI));
    }

    #[test]
    fn ellipse2_normalize_is_idempotent() {
        let mut p = [1.0, 2.0, -3.0, -2.0, 5.0];
        Ellipse2.normalize(&mut p);
        let once = p;
        Ellipse2.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn ellipse2_bbox_of_axis_aligned_uses_semi_axes() {
        let b = Ellipse2.bbox(&sample());
        assert!(close(b.min.x, -2.0));
        assert!(close(b.max.x, 4.0));
        assert!(close(b.min.y, 0.0));
        assert!(close(b.max.y, 4.0));
    }

    #[test]
    fn ellipse2_bbox_of_rotated_swaps_extents() {
        let p = [0.0, 0.0, 3.0, 2.0, FRAC_PI_2];
        let b = Ellipse2.bbox(&p);
        assert!(close(b.max.x, 2.0));
        assert!(close(b.max.y, 3.0));
    }

    #[test]
    fn ellipse2_curvature_at_major_end_matches_formula() {
        // κ(0) = a / b² = 3 / 4
        assert!(close(Ellipse2.curvature(&sample(), 0.0), 0.75));
    }

    #[test]
    fn ellipse2_curvature_at_minor_end_matches_formula() {
        // κ(π/2) = b / a² = 2 / 9
        assert!(close(Ellipse2.curvature(&sample(), FRAC_PI_2), 2.0 / 9.0));
    }

    #[test]
    fn ellipse2_curvature_of_degenerate_axes_is_zero() {
        assert!(close(Ellipse2.curvature(&[0.0; 5], 0.0), 0.0));
    }

    #[test]
    fn ellipse2_tangent_and_normal_are_orthonormal() {
        let p = sample();
        let t = Ellipse2.tangent(&p, 0.7);
        let n = Ellipse2.normal(&p, 0.7);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn ellipse2_tangent_of_degenerate_axes_is_unit_x() {
        let t = Ellipse2.tangent(&[0.0; 5], 0.0);
        assert!(close(t.x, 1.0));
        assert!(close(t.y, 0.0));
    }

    #[test]
    fn ellipse2_domain_is_full_turn() {
        assert_eq!(Ellipse2.domain(&sample()), (0.0, TAU));
    }

    #[test]
    fn ellipse2_points_stay_inside_bbox() {
        let p = [1.0, -2.0, 4.0, 1.5, 0.6];
        let b = Ellipse2.bbox(&p);
        for k in 0..12 {
            let t = TAU * f64::from(k) / 12.0;
            let v = Ellipse2.point(&p, t);
            assert!(v.x >= b.min.x - 1.0e-9 && v.x <= b.max.x + 1.0e-9);
            assert!(v.y >= b.min.y - 1.0e-9 && v.y <= b.max.y + 1.0e-9);
        }
    }

    #[test]
    fn ellipse2_as_any_downcasts() {
        let e: &dyn Entity = &Ellipse2;
        assert!(e.as_any().downcast_ref::<Ellipse2>().is_some());
    }
}
