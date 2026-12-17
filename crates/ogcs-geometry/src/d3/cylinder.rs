// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/cylinder.rs
// Назначение: цилиндр — ссылка на ось и параметр радиуса.
// Purpose   : a cylinder — an axis reference and a radius parameter.
//
// Математика: MATH.md §2 (Cylinder: ось 4 + r → 5 DOF), §5 (Coaxial)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};

/// Цилиндр: ось — ссылочная `Axis3`, радиус — собственный параметр.
/// A cylinder: the axis is a referenced `Axis3`, the radius an own parameter.
///
/// # Математика / Math
/// `MATH.md` §2: `Cylinder | ось 4 + r | 5`. Ось живёт в ссылочных `Point3` и
/// `Direction3` (5 параметров, 4 геометрических + 1 калибровочный, D-014);
/// собственный параметр один — радиус.
/// `MATH.md` §2: `Cylinder | axis 4 + r | 5`. The axis lives in the referenced
/// `Point3` and `Direction3`; the own parameter is the radius alone.
///
/// # Единицы / Units
/// Радиус — безразмерные внутренние единицы длины.
/// The radius is in dimensionless internal length units.
///
/// # Ограничения / Limitations
/// `SurfaceEval` не реализуется: ось требуется развернуть из ссылок, что
/// невозможно без `Model` (D-008).
/// `SurfaceEval` is not implemented: the axis must be resolved from references,
/// which is impossible without `Model` (D-008).
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Cylinder {
    /// Ось цилиндра (ссылка на `Axis3`). / The cylinder axis (an `Axis3` reference).
    pub axis: EntityId,
    /// Параметр радиуса. / The radius parameter.
    pub radius: ParamId,
}

impl Cylinder {
    /// Индекс радиуса в собственном блоке. / Index of the radius in the own block.
    const RADIUS: usize = 0;
}

impl Entity for Cylinder {
    fn kind(&self) -> EntityKind {
        EntityKind::Cylinder
    }

    fn param_count(&self) -> usize {
        1
    }

    fn dof(&self) -> usize {
        1
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Радиус приводится к неотрицательному (идемпотентно).
    /// The radius is made non-negative (idempotent).
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::RADIUS) {
            *slot = slot.abs();
        }
    }

    /// Пустой бокс: ось неизвестна без `Model`.
    /// An empty box: the axis is unknown without `Model`.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Cylinder;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_cylinder() -> Cylinder {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Cylinder {
            axis: ea.insert(EntityTag),
            radius: pa.insert(ParamTag),
        }
    }

    #[test]
    fn cylinder_param_count_and_dof_are_own_radius() {
        let c = make_cylinder();
        assert_eq!(c.param_count(), 1);
        assert_eq!(c.dof(), 1);
        assert_eq!(c.kind(), EntityKind::Cylinder);
    }

    #[test]
    fn cylinder_has_no_internal_residuals() {
        let c = make_cylinder();
        let mut r = [4.0; 1];
        assert_eq!(c.internal_residuals(&[1.5], &mut r), 0);
        assert!(close(r[0], 4.0));
    }

    #[test]
    fn cylinder_normalize_makes_radius_non_negative() {
        let c = make_cylinder();
        let mut p = [-1.5];
        c.normalize(&mut p);
        assert!(close(p[0], 1.5));
    }

    #[test]
    fn cylinder_normalize_is_idempotent() {
        let c = make_cylinder();
        let mut p = [-1.5];
        c.normalize(&mut p);
        let once = p;
        c.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn cylinder_bbox_is_empty_by_design() {
        let c = make_cylinder();
        let b = c.bbox(&[1.5]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn cylinder_fields_are_accessible() {
        let c = make_cylinder();
        let _ = c.axis;
        let _ = c.radius;
    }

    #[test]
    fn cylinder_as_any_downcasts() {
        let c = make_cylinder();
        let e: &dyn Entity = &c;
        assert!(e.as_any().downcast_ref::<Cylinder>().is_some());
        assert!(e.as_any().downcast_ref::<crate::d3::cone::Cone>().is_none());
    }
}
