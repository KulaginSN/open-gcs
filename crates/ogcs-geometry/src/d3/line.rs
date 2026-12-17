// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/line.rs
// Назначение: ось (прямая в пространстве) как ссылка на начало и направление.
// Purpose   : an axis (a space line) as references to an origin and a direction.
//
// Математика: MATH.md §2 (Axis/Line3: origin 3 + dir 2, 4 геометрических +
//             1 калибровочная), §5 (сопряжения осей)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::EntityId;

/// Ось: начало (точка) и направление. / An axis: an origin (point) and a direction.
///
/// # Математика / Math
/// `MATH.md` §2: `Axis/Line3 | origin 3 + dir 2 | 4 геометрических
/// (1 калибровочный: скольжение вдоль оси)`. Параметры живут в ссылочных
/// сущностях (`Point3`, `Direction3`); собственных параметров у оси нет.
/// `MATH.md` §2: the parameters live in the referenced entities (`Point3`,
/// `Direction3`); the axis itself has no own parameters.
///
/// # Калибровка / Gauge
/// Скольжение вдоль оси — калибровочная свобода; она гасится весами, а не
/// уравнениями (D-014).
/// Sliding along the axis is a gauge freedom; it is damped by weights, not by
/// equations (D-014).
///
/// # Единицы / Units
/// Ссылки безразмерные. / The references are dimensionless.
///
/// # Ограничения / Limitations
/// Вычисление точки и направления требует развернуть ссылки, что невозможно без
/// `Model` (D-008); запросы выполняются верхним уровнем.
/// Evaluating the point and direction requires resolving the references, which is
/// impossible without `Model` (D-008); queries are performed by the upper level.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Axis3 {
    /// Начало оси (ссылка на `Point3`). / The axis origin (a `Point3` reference).
    pub origin: EntityId,
    /// Направление оси (ссылка на `Direction3`). / The axis direction (a `Direction3` reference).
    pub dir: EntityId,
}

impl Entity for Axis3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Axis3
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

    /// Ось не требует ренормализации собственных параметров.
    /// An axis needs no renormalization of own parameters.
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
    use super::Axis3;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_axis() -> Axis3 {
        let mut arena = Arena::<EntityTag>::new();
        Axis3 {
            origin: arena.insert(EntityTag),
            dir: arena.insert(EntityTag),
        }
    }

    #[test]
    fn axis3_param_count_and_dof_are_zero() {
        let a = make_axis();
        assert_eq!(a.param_count(), 0);
        assert_eq!(a.dof(), 0);
        assert_eq!(a.kind(), EntityKind::Axis3);
    }

    #[test]
    fn axis3_has_no_internal_residuals() {
        let a = make_axis();
        let mut r = [5.0; 1];
        assert_eq!(a.internal_residuals(&[], &mut r), 0);
        assert!(close(r[0], 5.0));
    }

    #[test]
    fn axis3_normalize_is_idempotent() {
        let a = make_axis();
        let mut p: [f64; 0] = [];
        a.normalize(&mut p);
        assert_eq!(p.len(), 0);
    }

    #[test]
    fn axis3_bbox_is_empty_by_design() {
        let a = make_axis();
        let b = a.bbox(&[]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn axis3_fields_are_accessible() {
        let a = make_axis();
        let _ = a.origin;
        let _ = a.dir;
        assert_ne!(a.origin, a.dir);
    }

    #[test]
    fn axis3_as_any_downcasts() {
        let a = make_axis();
        let e: &dyn Entity = &a;
        assert!(e.as_any().downcast_ref::<Axis3>().is_some());
    }
}
