// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/direction.rs
// Назначение: направление на сфере — локальная карта из двух углов.
// Purpose   : a direction on the sphere — a local chart of two angles.
//
// Математика: MATH.md §2 (Direction3: 2, локальная карта на S²), §5 (базис
//             дополнения), §7 (повороты без gimbal lock), §8 (wrap_pi)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use core::f64::consts::FRAC_PI_2;
use ogcs_math::{wrap_pi, Vec3};

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Направление: параметры `азимут θ, широта φ` (локальная карта на S²).
/// A direction: parameters `azimuth θ, elevation φ` (a local chart on S²).
///
/// # Математика / Math
/// `MATH.md` §2: `Direction3 | 2 (локальная карта на S²) | 2 DOF`.
/// `d = (cos φ·cos θ, cos φ·sin θ, sin φ)`; углы — в радианах.
/// `MATH.md` §2: the direction uses a two-angle local chart; angles in radians.
///
/// # Единицы / Units
/// Углы в радианах; вектор безразмерный и единичный.
/// Angles in radians; the vector is dimensionless and unit length.
///
/// # Вырождения / Degeneracies
/// Полюса (`|φ| → π/2`) делают азимут неопределённым — это особенность карты,
/// а не направления; верхний уровень детектирует её при необходимости.
/// At the poles (`|φ| → π/2`) the azimuth is undefined — a chart singularity,
/// not a direction degeneracy; the upper level detects it if needed.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Direction3;

impl Direction3 {
    /// Индекс азимута `θ`. / Index of the azimuth `θ`.
    const THETA: usize = 0;
    /// Индекс широты `φ`. / Index of the elevation `φ`.
    const PHI: usize = 1;

    /// Единичный вектор направления. / The unit direction vector.
    fn dir(p: &[f64]) -> Vec3 {
        let th = at(p, Self::THETA);
        let ph = at(p, Self::PHI);
        let cp = ph.cos();
        Vec3 {
            x: cp * th.cos(),
            y: cp * th.sin(),
            z: ph.sin(),
        }
    }
}

impl Entity for Direction3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Direction3
    }

    fn param_count(&self) -> usize {
        2
    }

    fn dof(&self) -> usize {
        2
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Азимут нормализуется в `(−π, π]`, широта зажимается в `[−π/2, π/2]`.
    /// The azimuth is wrapped into `(−π, π]`, the elevation clamped to `[−π/2, π/2]`.
    ///
    /// # Математика / Math
    /// `MATH.md` §8: `wrap_pi`; дрейф нормировки гасится ренормализацией (не
    /// уравнением, D-015). Зажим широты — консервативная стабилизация карты.
    /// `MATH.md` §8: `wrap_pi`; normalization drift is damped by renormalization
    /// (not by an equation, D-015). The elevation clamp conservatively stabilizes the chart.
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::THETA) {
            *slot = wrap_pi(*slot);
        }
        if let Some(slot) = p.get_mut(Self::PHI) {
            if *slot > FRAC_PI_2 {
                *slot = FRAC_PI_2;
            }
            if *slot < -FRAC_PI_2 {
                *slot = -FRAC_PI_2;
            }
        }
    }

    /// Габариты отрезка из начала координат в конец единичного вектора.
    /// Bounds of the segment from the origin to the unit-vector tip.
    fn bbox(&self, p: &[f64]) -> BBox {
        let d = Self::dir(p);
        BBox {
            min: Vec3 {
                x: d.x.min(0.0),
                y: d.y.min(0.0),
                z: d.z.min(0.0),
            },
            max: Vec3 {
                x: d.x.max(0.0),
                y: d.y.max(0.0),
                z: d.z.max(0.0),
            },
        }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Direction3;
    use crate::entity::{Entity, EntityKind};
    use core::f64::consts::{FRAC_PI_2, PI};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn direction3_param_count_and_dof_match_math_table() {
        assert_eq!(Direction3.param_count(), 2);
        assert_eq!(Direction3.dof(), 2);
        assert_eq!(Direction3.kind(), EntityKind::Direction3);
    }

    #[test]
    fn direction3_zero_angles_point_along_x() {
        let b = Direction3.bbox(&[0.0, 0.0]);
        assert!(close(b.max.x, 1.0));
        assert!(close(b.max.y, 0.0));
        assert!(close(b.max.z, 0.0));
    }

    #[test]
    fn direction3_elevation_points_up() {
        let b = Direction3.bbox(&[0.0, FRAC_PI_2]);
        assert!(close(b.max.z, 1.0));
    }

    #[test]
    fn direction3_has_no_internal_residuals() {
        let mut r = [4.0; 1];
        assert_eq!(Direction3.internal_residuals(&[0.3, 0.4], &mut r), 0);
        assert!(close(r[0], 4.0));
    }

    #[test]
    fn direction3_normalize_wraps_azimuth() {
        let mut p = [3.0 * PI, 0.0];
        Direction3.normalize(&mut p);
        assert!(close(p[0], PI));
    }

    #[test]
    fn direction3_normalize_clamps_elevation() {
        let mut p = [0.0, 3.0];
        Direction3.normalize(&mut p);
        assert!(close(p[1], FRAC_PI_2));
        let mut q = [0.0, -3.0];
        Direction3.normalize(&mut q);
        assert!(close(q[1], -FRAC_PI_2));
    }

    #[test]
    fn direction3_normalize_is_idempotent() {
        let mut p = [7.0, 2.0];
        Direction3.normalize(&mut p);
        let once = p;
        Direction3.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn direction3_bbox_is_finite_and_unit_bounded() {
        let b = Direction3.bbox(&[0.7, -0.4]);
        assert!(b.min.x >= -1.0 && b.max.x <= 1.0);
        assert!(b.min.y >= -1.0 && b.max.y <= 1.0);
        assert!(b.min.z >= -1.0 && b.max.z <= 1.0);
        assert!(b.diagonal().is_finite());
    }

    #[test]
    fn direction3_as_any_downcasts() {
        let e: &dyn Entity = &Direction3;
        assert!(e.as_any().downcast_ref::<Direction3>().is_some());
    }
}
