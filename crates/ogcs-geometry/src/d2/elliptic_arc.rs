// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/elliptic_arc.rs
// Назначение: эллиптическая дуга — эллипс плюс начальный и конечный параметры.
// Purpose   : an elliptic arc — the ellipse plus start and end parameters.
//
// Математика: MATH.md §2 (EllipticArc: +θ₀, θ₁ → 7 DOF), §4 (ArcLength: wrap_2π),
//             §8 (нормализация углов)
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

/// Приводит угол к `[0, 2π)`. / Wraps an angle into `[0, 2π)`.
fn wrap_2pi(a: f64) -> f64 {
    if !a.is_finite() {
        return 0.0;
    }
    let mut r = a - TAU * (a / TAU).floor();
    if r < 0.0 {
        r += TAU;
    }
    if r >= TAU {
        r = 0.0;
    }
    r
}

/// Эллиптическая дуга: параметры `cx, cy, a, b, θ, θ₀, θ₁`.
/// An elliptic arc: parameters `cx, cy, a, b, θ, θ₀, θ₁`.
///
/// # Математика / Math
/// `MATH.md` §2: `EllipticArc | +θ₀, θ₁ | 7 DOF`, внутренних невязок нет;
/// обход `Δθ = wrap_2π(θ₁ − θ₀)` (`MATH.md` §4, ArcLength).
/// `MATH.md` §2: `EllipticArc | +θ₀, θ₁ | 7 DOF`, no internal residuals; the
/// sweep is `Δθ = wrap_2π(θ₁ − θ₀)` (`MATH.md` §4, ArcLength).
///
/// # Параметризация / Parameterization
/// `P(t) = c + Rot(θ)·(a·cos φ, b·sin φ)`, `φ = θ₀ + t·Δθ`, `t ∈ [0, 1]`.
/// `P(t) = c + Rot(θ)·(a·cos φ, b·sin φ)`, `φ = θ₀ + t·Δθ`, `t ∈ [0, 1]`.
///
/// # Единицы / Units
/// Координаты и полуоси — безразмерные внутренние; углы в радианах.
/// Coordinates and semi-axes are dimensionless internal; angles in radians.
///
/// # Вырождения / Degeneracies
/// Нулевые полуоси или совпадающие концы: обход `0`, кривизна `0`.
/// Zero semi-axes or coincident ends: zero sweep, zero curvature.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct EllipticArc2;

impl EllipticArc2 {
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
    /// Индекс `θ₀`. / Index of `θ₀`.
    const T0: usize = 5;
    /// Индекс `θ₁`. / Index of `θ₁`.
    const T1: usize = 6;

    /// Центр дуги. / The arc centre.
    fn center(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::CX),
            y: at(p, Self::CY),
        }
    }

    /// Угловой обход `Δθ = wrap_2π(θ₁ − θ₀)`.
    /// The angular sweep `Δθ = wrap_2π(θ₁ − θ₀)`.
    fn sweep(p: &[f64]) -> f64 {
        wrap_2pi(at(p, Self::T1) - at(p, Self::T0))
    }

    /// Угол эллипса при нормированном параметре дуги.
    /// The ellipse angle at the normalized arc parameter.
    fn angle(p: &[f64], t: f64) -> f64 {
        at(p, Self::T0) + t * Self::sweep(p)
    }

    /// Точка, первая и вторая производные по углу эллипса.
    /// The point, first and second derivatives by the ellipse angle.
    fn jet(p: &[f64], t: f64) -> (Vec2, Vec2, Vec2) {
        let a = at(p, Self::A);
        let b = at(p, Self::B);
        let rot = Rot2::from_angle(at(p, Self::THETA));
        let phi = Self::angle(p, t);
        let (s, c) = (phi.sin(), phi.cos());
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
}

impl Entity for EllipticArc2 {
    fn kind(&self) -> EntityKind {
        EntityKind::EllipticArc2
    }

    fn param_count(&self) -> usize {
        7
    }

    fn dof(&self) -> usize {
        7
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Полуоси неотрицательны, все углы нормализованы (идемпотентно).
    /// Semi-axes are non-negative, all angles are normalized (idempotent).
    ///
    /// # Математика / Math
    /// `MATH.md` §8: `wrap_pi` для ориентации, `wrap_2π` для параметров обхода;
    /// разность углов сохраняется по модулю `2π`.
    /// `MATH.md` §8: `wrap_pi` for the orientation, `wrap_2π` for the sweep
    /// parameters; the angle difference is preserved modulo `2π`.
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
        if let Some(slot) = p.get_mut(Self::T0) {
            *slot = wrap_2pi(*slot);
        }
        if let Some(slot) = p.get_mut(Self::T1) {
            *slot = wrap_2pi(*slot);
        }
    }

    /// Габариты полного эллипса — консервативная надстройка над дугой.
    /// Bounds of the full ellipse — a conservative superset of the arc.
    ///
    /// Точные экстремумы повёрнутой дуги требуют решения трансцендентного
    /// уравнения; для характерного масштаба модели важна консервативность.
    /// Exact extrema of a rotated arc need a transcendental solve; for the
    /// characteristic model scale conservatism is what matters.
    fn bbox(&self, p: &[f64]) -> BBox {
        let c = Self::center(p);
        let a = at(p, Self::A).abs();
        let b = at(p, Self::B).abs();
        let th = at(p, Self::THETA);
        let (s, co) = (th.sin(), th.cos());
        let hx = (a * co).hypot(b * s);
        let hy = (a * s).hypot(b * co);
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

impl CurveEval for EllipticArc2 {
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

    /// Нормаль `perp(T̂)`. / The normal `perp(T̂)`.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна `κ = |cross(P′, P″)| / |P′|³`.
    /// Curvature `κ = |cross(P′, P″)| / |P′|³`.
    fn curvature(&self, p: &[f64], t: f64) -> f64 {
        let (_, d1, d2) = Self::jet(p, t);
        let n = d1.norm();
        if !(n > EPS_GUARD) {
            return 0.0;
        }
        d1.cross(d2).abs() / (n * n * n)
    }

    /// Нормированный обход `[0, 1]`. / The normalized sweep `[0, 1]`.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        (0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::EllipticArc2;
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use core::f64::consts::{FRAC_PI_2, PI};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    /// Четверть эллипса против часовой стрелки.
    /// A counterclockwise quarter of the ellipse.
    fn quarter() -> [f64; 7] {
        [0.0, 0.0, 3.0, 2.0, 0.0, 0.0, FRAC_PI_2]
    }

    #[test]
    fn elliptic_arc2_param_count_and_dof_match_math_table() {
        assert_eq!(EllipticArc2.param_count(), 7);
        assert_eq!(EllipticArc2.dof(), 7);
        assert_eq!(EllipticArc2.kind(), EntityKind::EllipticArc2);
    }

    #[test]
    fn elliptic_arc2_endpoints_match_ellipse_axes() {
        let p = quarter();
        let a = EllipticArc2.point(&p, 0.0);
        let b = EllipticArc2.point(&p, 1.0);
        assert!(close(a.x, 3.0));
        assert!(close(a.y, 0.0));
        assert!(close(b.x, 0.0));
        assert!(close(b.y, 2.0));
    }

    #[test]
    fn elliptic_arc2_sweep_wraps_across_zero() {
        let p = [0.0, 0.0, 3.0, 2.0, 0.0, 3.0 * FRAC_PI_2, FRAC_PI_2];
        let a = EllipticArc2.point(&p, 0.0);
        let b = EllipticArc2.point(&p, 1.0);
        assert!(close(a.y, -2.0));
        assert!(close(b.y, 2.0));
    }

    #[test]
    fn elliptic_arc2_has_no_internal_residuals() {
        let mut r = [2.0; 1];
        assert_eq!(EllipticArc2.internal_residuals(&quarter(), &mut r), 0);
        assert!(close(r[0], 2.0));
    }

    #[test]
    fn elliptic_arc2_normalize_makes_axes_non_negative() {
        let mut p = [0.0, 0.0, -3.0, -2.0, 0.0, 0.0, FRAC_PI_2];
        EllipticArc2.normalize(&mut p);
        assert!(close(p[2], 3.0));
        assert!(close(p[3], 2.0));
    }

    #[test]
    fn elliptic_arc2_normalize_preserves_sweep() {
        let mut p = [0.0, 0.0, 3.0, 2.0, 0.0, -FRAC_PI_2, FRAC_PI_2];
        let before = EllipticArc2.point(&p, 1.0);
        EllipticArc2.normalize(&mut p);
        let after = EllipticArc2.point(&p, 1.0);
        assert!(close(before.x, after.x));
        assert!(close(before.y, after.y));
    }

    #[test]
    fn elliptic_arc2_normalize_is_idempotent() {
        let mut p = [1.0, 2.0, -3.0, -2.0, 5.0, -1.0, 7.0];
        EllipticArc2.normalize(&mut p);
        let once = p;
        EllipticArc2.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn elliptic_arc2_bbox_covers_endpoints() {
        let p = quarter();
        let b = EllipticArc2.bbox(&p);
        for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let v = EllipticArc2.point(&p, t);
            assert!(v.x >= b.min.x - 1.0e-9 && v.x <= b.max.x + 1.0e-9);
            assert!(v.y >= b.min.y - 1.0e-9 && v.y <= b.max.y + 1.0e-9);
        }
    }

    #[test]
    fn elliptic_arc2_curvature_at_start_matches_ellipse_formula() {
        // κ = a / b² = 3 / 4
        assert!(close(EllipticArc2.curvature(&quarter(), 0.0), 0.75));
    }

    #[test]
    fn elliptic_arc2_curvature_of_degenerate_axes_is_zero() {
        assert!(close(EllipticArc2.curvature(&[0.0; 7], 0.5), 0.0));
    }

    #[test]
    fn elliptic_arc2_tangent_and_normal_are_orthonormal() {
        let p = quarter();
        let t = EllipticArc2.tangent(&p, 0.4);
        let n = EllipticArc2.normal(&p, 0.4);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn elliptic_arc2_domain_is_normalized_sweep() {
        assert_eq!(EllipticArc2.domain(&quarter()), (0.0, 1.0));
    }

    #[test]
    fn elliptic_arc2_zero_sweep_gives_constant_point() {
        let p = [0.0, 0.0, 3.0, 2.0, 0.0, PI, PI];
        let a = EllipticArc2.point(&p, 0.0);
        let b = EllipticArc2.point(&p, 1.0);
        assert!(close(a.x, b.x));
        assert!(close(a.y, b.y));
    }

    #[test]
    fn elliptic_arc2_as_any_downcasts() {
        let e: &dyn Entity = &EllipticArc2;
        assert!(e.as_any().downcast_ref::<EllipticArc2>().is_some());
    }
}
