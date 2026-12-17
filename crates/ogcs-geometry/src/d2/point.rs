// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/point.rs
// Назначение: точка на плоскости — два параметра, две степени свободы.
// Purpose   : a plane point — two parameters, two degrees of freedom.
//
// Математика: MATH.md §2 (Point: x, y → 2 DOF), §4 (Coincident, Distance)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_math::{Vec2, Vec3};

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Точка на плоскости: параметры `x, y`.
/// A plane point: parameters `x, y`.
///
/// # Математика / Math
/// `MATH.md` §2: `Point | x, y | 2 DOF`, внутренних невязок нет.
/// `MATH.md` §2: `Point | x, y | 2 DOF`, no internal residuals.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины. / Dimensionless internal length units.
///
/// # Ошибки / Errors
/// Паник нет: короткий срез читается как нули, запись вне границ игнорируется.
/// No panics: a short slice reads as zeros, writes out of range are ignored.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Point2;

impl Point2 {
    /// Индекс параметра `x`. / Index of the `x` parameter.
    pub const X: usize = 0;
    /// Индекс параметра `y`. / Index of the `y` parameter.
    pub const Y: usize = 1;

    /// Читает координаты точки. / Reads the point coordinates.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn get(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::X),
            y: at(p, Self::Y),
        }
    }

    /// Записывает координаты точки. / Writes the point coordinates.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn set(p: &mut [f64], v: Vec2) {
        if let Some(slot) = p.get_mut(Self::X) {
            *slot = v.x;
        }
        if let Some(slot) = p.get_mut(Self::Y) {
            *slot = v.y;
        }
    }
}

impl Entity for Point2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Point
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

    /// Точка не требует ренормализации. / A point needs no renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    fn bbox(&self, p: &[f64]) -> BBox {
        let v = Self::get(p);
        let c = Vec3 {
            x: v.x,
            y: v.y,
            z: 0.0,
        };
        BBox { min: c, max: c }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Point2;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::Vec2;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn point2_get_reads_coordinates() {
        let p = [3.0, -4.0];
        let v = Point2::get(&p);
        assert!(close(v.x, 3.0));
        assert!(close(v.y, -4.0));
    }

    #[test]
    fn point2_set_writes_coordinates() {
        let mut p = [0.0; 2];
        Point2::set(&mut p, Vec2 { x: 1.5, y: 2.5 });
        assert!(close(p[Point2::X], 1.5));
        assert!(close(p[Point2::Y], 2.5));
    }

    #[test]
    fn point2_get_of_short_slice_is_zero() {
        let p = [7.0];
        let v = Point2::get(&p);
        assert!(close(v.x, 7.0));
        assert!(close(v.y, 0.0));
    }

    #[test]
    fn point2_set_on_short_slice_is_noop_for_missing() {
        let mut p = [0.0; 1];
        Point2::set(&mut p, Vec2 { x: 1.0, y: 2.0 });
        assert!(close(p[0], 1.0));
    }

    #[test]
    fn point2_roundtrip_preserves_values() {
        let mut p = [0.0; 2];
        let v = Vec2 { x: -1.25, y: 8.75 };
        Point2::set(&mut p, v);
        assert_eq!(Point2::get(&p), v);
    }

    #[test]
    fn point2_param_count_and_dof_match_math_table() {
        assert_eq!(Point2.param_count(), 2);
        assert_eq!(Point2.dof(), 2);
        assert_eq!(Point2.kind(), EntityKind::Point);
    }

    #[test]
    fn point2_has_no_internal_residuals() {
        let mut r = [9.0; 1];
        assert_eq!(Point2.internal_residuals(&[1.0, 2.0], &mut r), 0);
        assert!(close(r[0], 9.0));
    }

    #[test]
    fn point2_normalize_is_idempotent() {
        let mut p = [1.0, -2.0];
        Point2.normalize(&mut p);
        let once = p;
        Point2.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn point2_bbox_is_degenerate_box() {
        let b = Point2.bbox(&[2.0, 3.0]);
        assert!(close(b.min.x, 2.0));
        assert!(close(b.max.y, 3.0));
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn point2_as_any_downcasts() {
        let e: &dyn Entity = &Point2;
        assert!(e.as_any().downcast_ref::<Point2>().is_some());
    }
}
