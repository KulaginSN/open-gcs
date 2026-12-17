// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/point.rs
// Назначение: точка в пространстве — три параметра, три степени свободы.
// Purpose   : a point in space — three parameters, three degrees of freedom.
//
// Математика: MATH.md §2 (Point3: x, y, z → 3 DOF), §5 (Coincident3, Distance3)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_math::Vec3;

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Точка в пространстве: параметры `x, y, z`.
/// A point in space: parameters `x, y, z`.
///
/// # Математика / Math
/// `MATH.md` §2: `Point3 | x, y, z | 3 DOF`, внутренних невязок нет.
/// `MATH.md` §2: `Point3 | x, y, z | 3 DOF`, no internal residuals.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины. / Dimensionless internal length units.
///
/// # Ошибки / Errors
/// Паник нет: короткий срез читается как нули, запись вне границ игнорируется.
/// No panics: a short slice reads as zeros, writes out of range are ignored.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Point3;

impl Point3 {
    /// Индекс параметра `x`. / Index of the `x` parameter.
    pub const X: usize = 0;
    /// Индекс параметра `y`. / Index of the `y` parameter.
    pub const Y: usize = 1;
    /// Индекс параметра `z`. / Index of the `z` parameter.
    pub const Z: usize = 2;

    /// Читает координаты точки. / Reads the point coordinates.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn get(p: &[f64]) -> Vec3 {
        Vec3 {
            x: at(p, Self::X),
            y: at(p, Self::Y),
            z: at(p, Self::Z),
        }
    }

    /// Записывает координаты точки. / Writes the point coordinates.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn set(p: &mut [f64], v: Vec3) {
        if let Some(slot) = p.get_mut(Self::X) {
            *slot = v.x;
        }
        if let Some(slot) = p.get_mut(Self::Y) {
            *slot = v.y;
        }
        if let Some(slot) = p.get_mut(Self::Z) {
            *slot = v.z;
        }
    }
}

impl Entity for Point3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Point3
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

    /// Точка не требует ренормализации. / A point needs no renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    fn bbox(&self, p: &[f64]) -> BBox {
        let c = Self::get(p);
        BBox { min: c, max: c }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Point3;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::Vec3;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn point3_get_reads_coordinates() {
        let p = [1.0, -2.0, 3.0];
        let v = Point3::get(&p);
        assert!(close(v.x, 1.0));
        assert!(close(v.y, -2.0));
        assert!(close(v.z, 3.0));
    }

    #[test]
    fn point3_set_writes_coordinates() {
        let mut p = [0.0; 3];
        Point3::set(
            &mut p,
            Vec3 {
                x: 1.5,
                y: 2.5,
                z: -3.5,
            },
        );
        assert!(close(p[Point3::X], 1.5));
        assert!(close(p[Point3::Y], 2.5));
        assert!(close(p[Point3::Z], -3.5));
    }

    #[test]
    fn point3_roundtrip_preserves_values() {
        let mut p = [0.0; 3];
        let v = Vec3 {
            x: -1.25,
            y: 8.75,
            z: 0.5,
        };
        Point3::set(&mut p, v);
        assert_eq!(Point3::get(&p), v);
    }

    #[test]
    fn point3_get_of_short_slice_is_zero() {
        let p = [7.0];
        let v = Point3::get(&p);
        assert!(close(v.x, 7.0));
        assert!(close(v.y, 0.0));
        assert!(close(v.z, 0.0));
    }

    #[test]
    fn point3_set_on_short_slice_is_noop_for_missing() {
        let mut p = [0.0; 2];
        Point3::set(
            &mut p,
            Vec3 {
                x: 1.0,
                y: 2.0,
                z: 3.0,
            },
        );
        assert!(close(p[0], 1.0));
        assert!(close(p[1], 2.0));
    }

    #[test]
    fn point3_param_count_and_dof_match_math_table() {
        assert_eq!(Point3.param_count(), 3);
        assert_eq!(Point3.dof(), 3);
        assert_eq!(Point3.kind(), EntityKind::Point3);
    }

    #[test]
    fn point3_has_no_internal_residuals() {
        let mut r = [9.0; 1];
        assert_eq!(Point3.internal_residuals(&[1.0, 2.0, 3.0], &mut r), 0);
        assert!(close(r[0], 9.0));
    }

    #[test]
    fn point3_normalize_is_idempotent() {
        let mut p = [1.0, -2.0, 3.0];
        Point3.normalize(&mut p);
        let once = p;
        Point3.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn point3_bbox_is_degenerate_box() {
        let b = Point3.bbox(&[2.0, 3.0, -1.0]);
        assert!(close(b.min.x, 2.0));
        assert!(close(b.max.z, -1.0));
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn point3_as_any_downcasts() {
        let e: &dyn Entity = &Point3;
        assert!(e.as_any().downcast_ref::<Point3>().is_some());
        assert!(e
            .as_any()
            .downcast_ref::<crate::d2::point::Point2>()
            .is_none());
    }
}
