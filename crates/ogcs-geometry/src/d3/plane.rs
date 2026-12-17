// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/plane.rs
// Назначение: плоскость как ссылка на точку-начало и нормаль.
// Purpose   : a plane as references to an origin point and a normal.
//
// Математика: MATH.md §2 (Plane3: origin 3 + normal 2, 3 геометрических +
//             2 калибровочных), §5 (Coplanar)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::EntityId;

/// Плоскость: точка-начало и нормаль. / A plane: an origin point and a normal.
///
/// # Математика / Math
/// `MATH.md` §2: `Plane3 | origin 3 + normal 2 | 3 геометрических
/// (2 калибровочных: сдвиг в плоскости)`. Параметры живут в ссылочных сущностях
/// (`Point3`, `Direction3`); собственных параметров у плоскости нет.
/// `MATH.md` §2: the parameters live in the referenced entities; the plane
/// itself has no own parameters.
///
/// # Калибровка / Gauge
/// Сдвиг в плоскости — калибровочная свобода; гасится весами (D-014).
/// In-plane shift is a gauge freedom; damped by weights (D-014).
///
/// # Единицы / Units
/// Ссылки безразмерные. / The references are dimensionless.
///
/// # Ограничения / Limitations
/// `SurfaceEval` не реализуется: вычисление требует развернуть ссылки, что
/// невозможно без `Model` (D-008). Запросы — через верхний уровень.
/// `SurfaceEval` is not implemented: evaluation requires resolving references,
/// which is impossible without `Model` (D-008). Queries go through the upper level.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Plane3 {
    /// Точка-начало (ссылка на `Point3`). / The origin (a `Point3` reference).
    pub origin: EntityId,
    /// Нормаль (ссылка на `Direction3`). / The normal (a `Direction3` reference).
    pub normal: EntityId,
}

impl Entity for Plane3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Plane3
    }

    /// Собственных параметров нет: они у ссылочных сущностей.
    /// No own parameters: they belong to the referenced entities.
    fn param_count(&self) -> usize {
        0
    }

    /// Собственных степеней свободы нет. / No own degrees of freedom.
    fn dof(&self) -> usize {
        0
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Плоскость не требует ренормализации собственных параметров.
    /// A plane needs no renormalization of own parameters.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Пустой бокс: габариты ссылок неизвестны на уровне геометрии.
    /// An empty box: the reference bounds are unknown at the geometry level.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Plane3;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_plane() -> Plane3 {
        let mut arena = Arena::<EntityTag>::new();
        Plane3 {
            origin: arena.insert(EntityTag),
            normal: arena.insert(EntityTag),
        }
    }

    #[test]
    fn plane3_param_count_and_dof_are_zero() {
        let p = make_plane();
        assert_eq!(p.param_count(), 0);
        assert_eq!(p.dof(), 0);
        assert_eq!(p.kind(), EntityKind::Plane3);
    }

    #[test]
    fn plane3_has_no_internal_residuals() {
        let p = make_plane();
        let mut r = [2.0; 1];
        assert_eq!(p.internal_residuals(&[], &mut r), 0);
        assert!(close(r[0], 2.0));
    }

    #[test]
    fn plane3_normalize_is_idempotent() {
        let p = make_plane();
        let mut buf: [f64; 0] = [];
        p.normalize(&mut buf);
        assert_eq!(buf.len(), 0);
    }

    #[test]
    fn plane3_bbox_is_empty_by_design() {
        let p = make_plane();
        let b = p.bbox(&[]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn plane3_fields_are_accessible() {
        let p = make_plane();
        let _ = p.origin;
        let _ = p.normal;
        assert_ne!(p.origin, p.normal);
    }

    #[test]
    fn plane3_as_any_downcasts() {
        let p = make_plane();
        let e: &dyn Entity = &p;
        assert!(e.as_any().downcast_ref::<Plane3>().is_some());
    }
}
