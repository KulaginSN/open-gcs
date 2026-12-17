// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/arc.rs
// Назначение: дуга окружности через центр и две точки; внутреннее равенство радиусов.
// Purpose   : a circular arc through a centre and two points; the internal equal-radius condition.
//
// Математика: MATH.md §2 (Arc: 6 параметров, 5 DOF, |p₀−c| − |p₁−c| = 0),
//             §4 (ArcLength: Δθ = wrap_2π(θ₁−θ₀)), §8 (углы), §16 (orient2d)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use crate::queries::eval::CurveEval;
use core::any::Any;
use core::f64::consts::{FRAC_PI_2, TAU};
use ogcs_core::EPS_GUARD;
use ogcs_math::{orient2d_sign, Sign, Vec2, Vec3};

/// Число квадрантных экстремумов окружности.
/// Number of quadrant extrema of a circle.
const QUADRANTS: u32 = 4;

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

/// Дуга окружности: параметры `cx, cy, x₀, y₀, x₁, y₁`.
/// A circular arc: parameters `cx, cy, x₀, y₀, x₁, y₁`.
///
/// # Математика / Math
/// `MATH.md` §2: 6 параметров, 5 DOF, внутренняя невязка
/// `|p₀ − c| − |p₁ − c| = 0` (одна).
/// `MATH.md` §2: 6 parameters, 5 DOF, one internal residual
/// `|p₀ − c| − |p₁ − c| = 0`.
///
/// # Параметризация / Parameterization
/// `eval(t) = c + R·(cos(θ₀ + t·Δθ), sin(θ₀ + t·Δθ))`, `t ∈ [0, 1]`,
/// `Δθ = wrap_2π(θ₁ − θ₀)` — обход против часовой стрелки (`MATH.md` §4).
/// `eval(t) = c + R·(cos(θ₀ + t·Δθ), sin(θ₀ + t·Δθ))`, `t ∈ [0, 1]`,
/// `Δθ = wrap_2π(θ₁ − θ₀)` — counterclockwise traversal (`MATH.md` §4).
///
/// # Единицы / Units
/// Координаты и радиус — безразмерные внутренние; углы в радианах.
/// Coordinates and radius are dimensionless internal; angles in radians.
///
/// # Вырождения / Degeneracies
/// Нулевой радиус или совпадающие концы: обход `0`, кривива `0`, точка — центр.
/// A zero radius or coincident endpoints: zero sweep, zero curvature, the centre point.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Arc2;

impl Arc2 {
    /// Индекс `cx`. / Index of `cx`.
    const CX: usize = 0;
    /// Индекс `cy`. / Index of `cy`.
    const CY: usize = 1;
    /// Индекс `x₀`. / Index of `x₀`.
    const X0: usize = 2;
    /// Индекс `y₀`. / Index of `y₀`.
    const Y0: usize = 3;
    /// Индекс `x₁`. / Index of `x₁`.
    const Y1: usize = 5;
    /// Индекс `x₁`. / Index of `x₁`.
    const X1: usize = 4;

    /// Центр дуги. / The arc centre.
    fn center(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::CX),
            y: at(p, Self::CY),
        }
    }

    /// Начальная точка дуги. / The arc start point.
    fn p0(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::X0),
            y: at(p, Self::Y0),
        }
    }

    /// Конечная точка дуги. / The arc end point.
    fn p1(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::X1),
            y: at(p, Self::Y1),
        }
    }

    /// Радиус по начальной точке. / The radius from the start point.
    fn r0(p: &[f64]) -> f64 {
        (Self::p0(p) - Self::center(p)).norm()
    }

    /// Начальный угол `θ₀`. / The start angle `θ₀`.
    fn theta0(p: &[f64]) -> f64 {
        let d = Self::p0(p) - Self::center(p);
        d.angle()
    }

    /// Угловой обход `Δθ = wrap_2π(θ₁ − θ₀)` в `[0, 2π)`.
    /// The angular sweep `Δθ = wrap_2π(θ₁ − θ₀)` in `[0, 2π)`.
    ///
    /// # Математика / Math
    /// `MATH.md` §4 (ArcLength): `Δθ = wrap_2π(θ₁ − θ₀)`.
    /// `MATH.md` §4 (ArcLength): the same formula.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn sweep(p: &[f64]) -> f64 {
        let c = Self::center(p);
        let d0 = Self::p0(p) - c;
        let d1 = Self::p1(p) - c;
        if d0.norm() <= EPS_GUARD || d1.norm() <= EPS_GUARD {
            return 0.0;
        }
        wrap_2pi(d1.angle() - d0.angle())
    }

    /// Признак обхода против часовой стрелки для короткой дуги.
    /// Whether the short arc runs counterclockwise.
    ///
    /// # Математика / Math
    /// `MATH.md` §16: знак точного предиката `orient2d(c, p₀, p₁)`;
    /// `Pos` ⟺ обход против часовой стрелки меньше `π`.
    /// `MATH.md` §16: the sign of the exact predicate `orient2d(c, p₀, p₁)`;
    /// `Pos` ⟺ the counterclockwise sweep is below `π`.
    ///
    /// # Вырождения / Degeneracies
    /// Коллинеарность или нулевой радиус → `false`.
    /// Collinearity or a zero radius yields `false`.
    ///
    /// # Сложность / Complexity
    /// O(1); точный предикат при почти-коллинеарных точках.
    /// O(1); the exact predicate handles nearly collinear points.
    pub fn is_ccw(p: &[f64]) -> bool {
        orient2d_sign(Self::center(p), Self::p0(p), Self::p1(p)) == Sign::Pos
    }
}

impl Entity for Arc2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Arc
    }

    fn param_count(&self) -> usize {
        6
    }

    /// DOF 5: одна внутренняя связь равенства радиусов.
    /// DOF 5: one internal equal-radius relation.
    fn dof(&self) -> usize {
        5
    }

    /// Внутренняя невязка `|p₀ − c| − |p₁ − c|`.
    /// The internal residual `|p₀ − c| − |p₁ − c|`.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: единственная внутренняя невязка дуги.
    /// `MATH.md` §2: the arc's only internal residual.
    fn internal_residuals(&self, p: &[f64], r: &mut [f64]) -> usize {
        let c = Self::center(p);
        let d = (Self::p0(p) - c).norm() - (Self::p1(p) - c).norm();
        if let Some(slot) = r.get_mut(0) {
            *slot = d;
        }
        1
    }

    /// Дуга не требует ренормализации: равенство радиусов — невязка решателя.
    /// The arc needs no renormalization: the equal-radius condition is a solver residual.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Габариты дуги: концы и квадрантные экстремумы внутри обхода.
    /// Arc bounds: the endpoints and the quadrant extrema inside the sweep.
    ///
    /// Радиус берётся максимальный из двух — консервативно до сходимости невязки.
    /// The larger of the two radii is used — conservative until the residual converges.
    fn bbox(&self, p: &[f64]) -> BBox {
        let c = Self::center(p);
        let a = Self::p0(p);
        let b = Self::p1(p);
        let r = Self::r0(p).max((b - c).norm());
        let mut out = BBox {
            min: Vec3 {
                x: a.x.min(b.x),
                y: a.y.min(b.y),
                z: 0.0,
            },
            max: Vec3 {
                x: a.x.max(b.x),
                y: a.y.max(b.y),
                z: 0.0,
            },
        };
        let t0 = Self::theta0(p);
        let sweep = Self::sweep(p);
        for k in 0..QUADRANTS {
            let angle = FRAC_PI_2 * f64::from(k);
            let delta = wrap_2pi(angle - t0);
            if delta > sweep {
                continue;
            }
            let e = Vec2 {
                x: c.x + r * angle.cos(),
                y: c.y + r * angle.sin(),
            };
            out.union(&BBox {
                min: Vec3 {
                    x: e.x,
                    y: e.y,
                    z: 0.0,
                },
                max: Vec3 {
                    x: e.x,
                    y: e.y,
                    z: 0.0,
                },
            });
        }
        out
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

impl CurveEval for Arc2 {
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        let c = Self::center(p);
        let r = Self::r0(p);
        let a = Self::theta0(p) + t * Self::sweep(p);
        Vec2 {
            x: c.x + r * a.cos(),
            y: c.y + r * a.sin(),
        }
    }

    /// Единичная касательная против часовой стрелки.
    /// The counterclockwise unit tangent.
    fn tangent(&self, p: &[f64], t: f64) -> Vec2 {
        let a = Self::theta0(p) + t * Self::sweep(p);
        Vec2 {
            x: -a.sin(),
            y: a.cos(),
        }
    }

    /// Нормаль `perp(T̂)` — внутрь, к центру.
    /// The normal `perp(T̂)` — inward, toward the centre.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна `κ = 1/R`; при вырожденном радиусе — `0`.
    /// Curvature `κ = 1/R`; zero for a degenerate radius.
    fn curvature(&self, p: &[f64], _t: f64) -> f64 {
        let r = Self::r0(p);
        if r > EPS_GUARD {
            1.0 / r
        } else {
            0.0
        }
    }

    /// Нормированный обход `[0, 1]`. / The normalized sweep `[0, 1]`.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        (0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::Arc2;
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use core::f64::consts::FRAC_PI_2;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    /// Четверть окружности против часовой стрелки.
    /// A counterclockwise quarter circle.
    fn quarter() -> [f64; 6] {
        [0.0, 0.0, 2.0, 0.0, 0.0, 2.0]
    }

    #[test]
    fn arc2_sweep_of_quarter_is_right_angle() {
        assert!(close(Arc2::sweep(&quarter()), FRAC_PI_2));
    }

    #[test]
    fn arc2_is_ccw_true_for_counterclockwise_quarter() {
        assert!(Arc2::is_ccw(&quarter()));
    }

    #[test]
    fn arc2_is_ccw_false_for_clockwise_quarter() {
        let p = [0.0, 0.0, 0.0, 2.0, 2.0, 0.0];
        assert!(!Arc2::is_ccw(&p));
    }

    #[test]
    fn arc2_sweep_of_degenerate_radius_is_zero() {
        let p = [1.0, 1.0, 1.0, 1.0, 2.0, 1.0];
        assert!(close(Arc2::sweep(&p), 0.0));
    }

    #[test]
    fn arc2_param_count_and_dof_match_math_table() {
        assert_eq!(Arc2.param_count(), 6);
        assert_eq!(Arc2.dof(), 5);
        assert_eq!(Arc2.kind(), EntityKind::Arc);
    }

    #[test]
    fn arc2_internal_residual_vanishes_for_equal_radii() {
        let mut r = [9.0; 1];
        assert_eq!(Arc2.internal_residuals(&quarter(), &mut r), 1);
        assert!(close(r[0], 0.0));
    }

    #[test]
    fn arc2_internal_residual_detects_unequal_radii() {
        let p = [0.0, 0.0, 2.0, 0.0, 0.0, 3.0];
        let mut r = [0.0; 1];
        assert_eq!(Arc2.internal_residuals(&p, &mut r), 1);
        assert!(close(r[0], -1.0));
    }

    #[test]
    fn arc2_internal_residual_is_finite_for_zero_radius() {
        let p = [0.0; 6];
        let mut r = [0.0; 1];
        assert_eq!(Arc2.internal_residuals(&p, &mut r), 1);
        assert!(r[0].is_finite());
    }

    #[test]
    fn arc2_normalize_is_idempotent() {
        let mut p = quarter();
        Arc2.normalize(&mut p);
        let once = p;
        Arc2.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn arc2_eval_matches_endpoints() {
        let p = quarter();
        let a = CurveEval::point(&Arc2, &p, 0.0);
        let b = CurveEval::point(&Arc2, &p, 1.0);
        assert!(close(a.x, 2.0));
        assert!(close(a.y, 0.0));
        assert!(close(b.x, 0.0));
        assert!(close(b.y, 2.0));
    }

    #[test]
    fn arc2_eval_stays_on_circle() {
        let p = quarter();
        for k in 0..5 {
            let t = f64::from(k) / 4.0;
            assert!(close(CurveEval::point(&Arc2, &p, t).norm(), 2.0));
        }
    }

    #[test]
    fn arc2_bbox_covers_quadrant_extremum() {
        let b = Arc2.bbox(&quarter());
        assert!(close(b.min.x, 0.0));
        assert!(close(b.max.x, 2.0));
        assert!(close(b.min.y, 0.0));
        assert!(close(b.max.y, 2.0));
    }

    #[test]
    fn arc2_curvature_is_inverse_radius() {
        assert!(close(Arc2.curvature(&quarter(), 0.5), 0.5));
    }

    #[test]
    fn arc2_tangent_and_normal_are_orthonormal() {
        let p = quarter();
        let t = Arc2.tangent(&p, 0.3);
        let n = Arc2.normal(&p, 0.3);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn arc2_domain_is_normalized_sweep() {
        assert_eq!(Arc2.domain(&quarter()), (0.0, 1.0));
    }

    #[test]
    fn arc2_is_ccw_false_for_collinear_points() {
        let p = [0.0, 0.0, 1.0, 0.0, 2.0, 0.0];
        assert!(!Arc2::is_ccw(&p));
    }
}
