// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/circle.rs
// Назначение: окружность — центр и радиус, вычисление и кривизна.
// Purpose   : a circle — centre and radius, evaluation and curvature.
//
// Математика: MATH.md §2 (Circle: cx, cy, r → 3 DOF), §4 (PointOnCircle,
//             EqualRadius), §8 (нормализация углов)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use crate::queries::eval::CurveEval;
use core::any::Any;
use core::f64::consts::TAU;
use ogcs_core::EPS_GUARD;
use ogcs_math::{Vec2, Vec3};

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Окружность: параметры `cx, cy, r`.
/// A circle: parameters `cx, cy, r`.
///
/// # Математика / Math
/// `MATH.md` §2: `Circle | cx, cy, r | 3 DOF`, внутренних невязок нет;
/// `MATH.md` §4: `PointOnCircle` использует `|p − c| − R`.
/// `MATH.md` §2: `Circle | cx, cy, r | 3 DOF`, no internal residuals;
/// `MATH.md` §4: `PointOnCircle` uses `|p − c| − R`.
///
/// # Параметризация / Parameterization
/// `eval(t) = c + r·(cos t, sin t)`, `t ∈ [0, 2π)`.
/// `eval(t) = c + r·(cos t, sin t)`, `t ∈ [0, 2π)`.
///
/// # Единицы / Units
/// Центр и радиус — безразмерные внутренние единицы длины; `t` в радианах.
/// Centre and radius are dimensionless internal length units; `t` is in radians.
///
/// # Вырождения / Degeneracies
/// `|r| ≤ EPS_GUARD`: кривизна полагается нулевой, точка вырождается в центр.
/// `|r| ≤ EPS_GUARD`: the curvature is set to zero, the point collapses to the centre.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Circle2;

impl Circle2 {
    /// Индекс `cx`. / Index of `cx`.
    const CX: usize = 0;
    /// Индекс `cy`. / Index of `cy`.
    const CY: usize = 1;
    /// Индекс `r`. / Index of `r`.
    const R: usize = 2;

    /// Центр окружности. / The circle centre.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn center(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::CX),
            y: at(p, Self::CY),
        }
    }

    /// Радиус как записан в параметрах (до ренормализации может быть отрицательным).
    /// The radius as stored (may be negative before renormalization).
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn radius(p: &[f64]) -> f64 {
        at(p, Self::R)
    }

    /// Точка окружности при угле `t`. / The circle point at angle `t`.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn eval(p: &[f64], t: f64) -> Vec2 {
        let c = Self::center(p);
        let r = Self::radius(p);
        Vec2 {
            x: c.x + r * t.cos(),
            y: c.y + r * t.sin(),
        }
    }
}

impl Entity for Circle2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Circle
    }

    fn param_count(&self) -> usize {
        3
    }

    fn dof(&self) -> usize {
        3
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Радиус приводится к неотрицательному (идемпотентно).
    /// The radius is made non-negative (idempotent).
    ///
    /// # Математика / Math
    /// `MATH.md` §2: радиус — неотрицательная длина; знак не является ветвью.
    /// `MATH.md` §2: the radius is a non-negative length; its sign is not a branch.
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::R) {
            *slot = slot.abs();
        }
    }

    fn bbox(&self, p: &[f64]) -> BBox {
        let c = Self::center(p);
        let r = Self::radius(p).abs();
        BBox {
            min: Vec3 {
                x: c.x - r,
                y: c.y - r,
                z: 0.0,
            },
            max: Vec3 {
                x: c.x + r,
                y: c.y + r,
                z: 0.0,
            },
        }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

impl CurveEval for Circle2 {
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        Self::eval(p, t)
    }

    /// Единичная касательная `(−sin t, cos t)` (против часовой стрелки).
    /// The unit tangent `(−sin t, cos t)` (counterclockwise).
    fn tangent(&self, _p: &[f64], t: f64) -> Vec2 {
        Vec2 {
            x: -t.sin(),
            y: t.cos(),
        }
    }

    /// Нормаль `perp(T̂)` — внутрь, к центру.
    /// The normal `perp(T̂)` — inward, toward the centre.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна `κ = 1/|r|`; при вырожденном радиусе — `0`.
    /// Curvature `κ = 1/|r|`; zero for a degenerate radius.
    fn curvature(&self, p: &[f64], _t: f64) -> f64 {
        let r = Self::radius(p).abs();
        if r > EPS_GUARD {
            1.0 / r
        } else {
            0.0
        }
    }

    /// Полный оборот `[0, 2π]`. / The full turn `[0, 2π]`.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        (0.0, TAU)
    }
}

#[cfg(test)]
mod tests {
    use super::Circle2;
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use core::f64::consts::{FRAC_PI_2, PI, TAU};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> [f64; 3] {
        [1.0, 2.0, 3.0]
    }

    #[test]
    fn circle2_center_and_radius_read_parameters() {
        let p = sample();
        let c = Circle2::center(&p);
        assert!(close(c.x, 1.0));
        assert!(close(c.y, 2.0));
        assert!(close(Circle2::radius(&p), 3.0));
    }

    #[test]
    fn circle2_eval_at_zero_is_rightmost_point() {
        let v = Circle2::eval(&sample(), 0.0);
        assert!(close(v.x, 4.0));
        assert!(close(v.y, 2.0));
    }

    #[test]
    fn circle2_eval_at_quarter_turn_is_top_point() {
        let v = Circle2::eval(&sample(), FRAC_PI_2);
        assert!(close(v.x, 1.0));
        assert!(close(v.y, 5.0));
    }

    #[test]
    fn circle2_eval_stays_on_circle() {
        let p = sample();
        let c = Circle2::center(&p);
        for k in 0..8 {
            let t = TAU * f64::from(k) / 8.0;
            assert!(close((Circle2::eval(&p, t) - c).norm(), 3.0));
        }
    }

    #[test]
    fn circle2_param_count_and_dof_match_math_table() {
        assert_eq!(Circle2.param_count(), 3);
        assert_eq!(Circle2.dof(), 3);
        assert_eq!(Circle2.kind(), EntityKind::Circle);
    }

    #[test]
    fn circle2_has_no_internal_residuals() {
        let mut r = [4.0; 1];
        assert_eq!(Circle2.internal_residuals(&sample(), &mut r), 0);
        assert!(close(r[0], 4.0));
    }

    #[test]
    fn circle2_normalize_makes_radius_non_negative() {
        let mut p = [0.0, 0.0, -5.0];
        Circle2.normalize(&mut p);
        assert!(close(p[2], 5.0));
    }

    #[test]
    fn circle2_normalize_is_idempotent() {
        let mut p = [0.0, 0.0, -5.0];
        Circle2.normalize(&mut p);
        let once = p;
        Circle2.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn circle2_bbox_is_centre_plus_minus_radius() {
        let b = Circle2.bbox(&sample());
        assert!(close(b.min.x, -2.0));
        assert!(close(b.max.x, 4.0));
        assert!(close(b.min.y, -1.0));
        assert!(close(b.max.y, 5.0));
    }

    #[test]
    fn circle2_curvature_is_inverse_radius() {
        assert!(close(Circle2.curvature(&sample(), 0.0), 1.0 / 3.0));
    }

    #[test]
    fn circle2_curvature_of_zero_radius_is_zero() {
        assert!(close(Circle2.curvature(&[0.0, 0.0, 0.0], 0.0), 0.0));
    }

    #[test]
    fn circle2_eval_of_zero_radius_is_centre() {
        let v = Circle2::eval(&[1.0, 2.0, 0.0], PI);
        assert!(close(v.x, 1.0));
        assert!(close(v.y, 2.0));
    }

    #[test]
    fn circle2_tangent_and_normal_are_orthonormal() {
        let p = sample();
        let t = Circle2.tangent(&p, 0.7);
        let n = Circle2.normal(&p, 0.7);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn circle2_normal_points_to_centre() {
        let p = sample();
        let t = 0.0;
        let v = Circle2::eval(&p, t);
        let n = Circle2.normal(&p, t);
        let to_center = Circle2::center(&p) - v;
        assert!(n.dot(to_center) > 0.0);
    }

    #[test]
    fn circle2_domain_is_full_turn() {
        assert_eq!(Circle2.domain(&sample()), (0.0, TAU));
    }

    #[test]
    fn circle2_curve_point_matches_inherent_eval() {
        let p = sample();
        assert_eq!(CurveEval::point(&Circle2, &p, 1.0), Circle2::eval(&p, 1.0));
    }
}
