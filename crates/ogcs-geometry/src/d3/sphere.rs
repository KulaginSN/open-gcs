// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/sphere.rs
// Назначение: сфера — ссылка на центр и параметр радиуса.
// Purpose   : a sphere — a centre reference and a radius parameter.
//
// Математика: MATH.md §2 (Sphere: центр 3 + r → 4 DOF), §5 (Tangent surf-surf)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};

/// Сфера: центр — ссылочная точка, радиус — собственный параметр.
/// A sphere: the centre is a referenced point, the radius an own parameter.
///
/// # Математика / Math
/// `MATH.md` §2: `Sphere | центр 3 + r | 4`. Центр живёт в ссылочной `Point3`
/// (3 параметра); собственный параметр один — радиус.
/// `MATH.md` §2: `Sphere | centre 3 + r | 4`. The centre lives in the referenced
/// `Point3` (3 parameters); the own parameter is the radius alone.
///
/// # Единицы / Units
/// Радиус — безразмерные внутренние единицы длины.
/// The radius is in dimensionless internal length units.
///
/// # Ограничения / Limitations
/// `SurfaceEval` не реализуется: центр требуется развернуть из ссылки, что
/// невозможно без `Model` (D-008).
/// `SurfaceEval` is not implemented: the centre must be resolved from the
/// reference, which is impossible without `Model` (D-008).
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Sphere {
    /// Центр сферы (ссылка на `Point3`). / The sphere centre (a `Point3` reference).
    pub center: EntityId,
    /// Параметр радиуса. / The radius parameter.
    pub radius: ParamId,
}

impl Sphere {
    /// Индекс радиуса в собственном блоке. / Index of the radius in the own block.
    const RADIUS: usize = 0;
}

impl Entity for Sphere {
    fn kind(&self) -> EntityKind {
        EntityKind::Sphere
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

    /// Пустой бокс: центр неизвестен без `Model`.
    /// An empty box: the centre is unknown without `Model`.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Sphere;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_sphere() -> Sphere {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Sphere {
            center: ea.insert(EntityTag),
            radius: pa.insert(ParamTag),
        }
    }

    #[test]
    fn sphere_param_count_and_dof_are_own_radius() {
        let s = make_sphere();
        assert_eq!(s.param_count(), 1);
        assert_eq!(s.dof(), 1);
        assert_eq!(s.kind(), EntityKind::Sphere);
    }

    #[test]
    fn sphere_has_no_internal_residuals() {
        let s = make_sphere();
        let mut r = [5.0; 1];
        assert_eq!(s.internal_residuals(&[2.0], &mut r), 0);
        assert!(close(r[0], 5.0));
    }

    #[test]
    fn sphere_normalize_makes_radius_non_negative() {
        let s = make_sphere();
        let mut p = [-2.5];
        s.normalize(&mut p);
        assert!(close(p[0], 2.5));
    }

    #[test]
    fn sphere_normalize_is_idempotent() {
        let s = make_sphere();
        let mut p = [-2.5];
        s.normalize(&mut p);
        let once = p;
        s.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn sphere_bbox_is_empty_by_design() {
        let s = make_sphere();
        let b = s.bbox(&[2.0]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn sphere_fields_are_accessible() {
        let s = make_sphere();
        let _ = s.center;
        let _ = s.radius;
    }

    #[test]
    fn sphere_as_any_downcasts() {
        let s = make_sphere();
        let e: &dyn Entity = &s;
        assert!(e.as_any().downcast_ref::<Sphere>().is_some());
        assert!(e
            .as_any()
            .downcast_ref::<crate::d3::circle::Circle3>()
            .is_none());
    }
}
