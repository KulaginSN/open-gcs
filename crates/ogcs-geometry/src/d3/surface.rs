// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/surface.rs
// Назначение: NURBS-поверхность — степени, сетка контрольных точек.
// Purpose   : a NURBS surface — degrees and a control-point grid.
//
// Математика: MATH.md §2 (по образцу BSpline: контрольные точки в блоке),
//             §15 (поверхности в касаниях), §20 (ограничения весов/узлов)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::EntityId;
use ogcs_math::Vec3;

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// NURBS-поверхность: степени `nu`, `nv` и сетка контрольных точек.
/// A NURBS surface: degrees `nu`, `nv` and a control-point grid.
///
/// # Математика / Math
/// По образцу `MATH.md` §2 для B-сплайнов: контрольные точки входят в
/// собственный блок параметров (по три координаты на точку); ссылки `ctrl` —
/// метаданные верхнего уровня. Веса и узлы составом полей не предусмотрены.
/// Mirroring `MATH.md` §2 for B-splines: the control points are part of the own
/// parameter block (three coordinates each); the `ctrl` references are upper-level
/// metadata. Weights and knots are not provided for by the field layout.
///
/// # Единицы / Units
/// Координаты контрольных точек — безразмерные внутренние единицы длины.
/// Control-point coordinates are dimensionless internal length units.
///
/// # Ограничения / Limitations
/// `SurfaceEval` не реализуется: векторы узлов и веса отсутствуют в замороженном
/// составе полей; вычисление требует расширения контракта (запрос).
/// `SurfaceEval` is not implemented: knot vectors and weights are absent from the
/// frozen field layout; evaluation requires a contract extension (a request).
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NurbsSurface {
    /// Степень по `u`. / The degree along `u`.
    pub nu: u8,
    /// Степень по `v`. / The degree along `v`.
    pub nv: u8,
    /// Ссылки на контрольные точки (метаданные верхнего уровня).
    /// References to the control points (upper-level metadata).
    pub ctrl: Vec<EntityId>,
}

impl NurbsSurface {
    /// Контрольная точка по индексу из плоского блока параметров.
    /// A control point by index from the flat parameter block.
    fn ctrl_point(p: &[f64], i: usize) -> Vec3 {
        Vec3 {
            x: at(p, i.saturating_mul(3)),
            y: at(p, i.saturating_mul(3).saturating_add(1)),
            z: at(p, i.saturating_mul(3).saturating_add(2)),
        }
    }
}

impl Entity for NurbsSurface {
    fn kind(&self) -> EntityKind {
        EntityKind::NurbsSurface
    }

    /// `3·#ctrl` — по три координаты на контрольную точку.
    /// `3·#ctrl` — three coordinates per control point.
    fn param_count(&self) -> usize {
        self.ctrl.len().saturating_mul(3)
    }

    fn dof(&self) -> usize {
        self.param_count()
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Поверхность не требует ренормализации параметров.
    /// The surface needs no parameter renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Габариты контрольной сетки: поверхность лежит в выпуклой оболочке
    /// контрольных точек (при положительных весах).
    /// Bounds of the control grid: the surface lies in the convex hull of the
    /// control points (for positive weights).
    fn bbox(&self, p: &[f64]) -> BBox {
        let mut out = BBox::default();
        for i in 0..self.ctrl.len() {
            let v = Self::ctrl_point(p, i);
            out.union(&BBox { min: v, max: v });
        }
        out
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::NurbsSurface;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_ctrl(n: usize) -> Vec<ogcs_core::EntityId> {
        let mut arena = Arena::<EntityTag>::new();
        let mut out = Vec::new();
        for _ in 0..n {
            out.push(arena.insert(EntityTag));
        }
        out
    }

    fn sample() -> NurbsSurface {
        NurbsSurface {
            nu: 2,
            nv: 2,
            ctrl: make_ctrl(4),
        }
    }

    #[test]
    fn nurbs_surface_param_count_and_dof_match_control_grid() {
        let s = sample();
        assert_eq!(s.param_count(), 12);
        assert_eq!(s.dof(), 12);
        assert_eq!(s.kind(), EntityKind::NurbsSurface);
    }

    #[test]
    fn nurbs_surface_empty_grid_has_no_parameters() {
        let s = NurbsSurface {
            nu: 1,
            nv: 1,
            ctrl: Vec::new(),
        };
        assert_eq!(s.param_count(), 0);
        assert_eq!(s.dof(), 0);
    }

    #[test]
    fn nurbs_surface_has_no_internal_residuals() {
        let s = sample();
        let mut r = [7.0; 1];
        assert_eq!(s.internal_residuals(&[0.0; 12], &mut r), 0);
        assert!(close(r[0], 7.0));
    }

    #[test]
    fn nurbs_surface_normalize_is_idempotent() {
        let s = sample();
        let mut p = [1.0; 12];
        s.normalize(&mut p);
        let once = p;
        s.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn nurbs_surface_bbox_is_control_grid_box() {
        let s = NurbsSurface {
            nu: 1,
            nv: 1,
            ctrl: make_ctrl(2),
        };
        let p = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0];
        let b = s.bbox(&p);
        assert!(close(b.min.x, 0.0));
        assert!(close(b.max.x, 1.0));
        assert!(close(b.max.y, 2.0));
        assert!(close(b.max.z, 3.0));
    }

    #[test]
    fn nurbs_surface_bbox_covers_all_control_points() {
        let s = sample();
        let p = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        let b = s.bbox(&p);
        for i in 0..4 {
            let v = NurbsSurface::ctrl_point(&p, i);
            assert!(v.x >= b.min.x && v.x <= b.max.x);
            assert!(v.y >= b.min.y && v.y <= b.max.y);
            assert!(v.z >= b.min.z && v.z <= b.max.z);
        }
    }

    #[test]
    fn nurbs_surface_fields_are_accessible() {
        let s = sample();
        assert_eq!(s.nu, 2);
        assert_eq!(s.nv, 2);
        assert_eq!(s.ctrl.len(), 4);
    }

    #[test]
    fn nurbs_surface_as_any_downcasts() {
        let s = sample();
        let e: &dyn Entity = &s;
        assert!(e.as_any().downcast_ref::<NurbsSurface>().is_some());
    }
}
