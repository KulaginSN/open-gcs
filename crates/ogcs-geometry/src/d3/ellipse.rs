// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/ellipse.rs
// Назначение: эллипс в пространстве — плоскость и две полуоси.
// Purpose   : a space ellipse — a plane and two semi-axes.
//
// Математика: MATH.md §2 (по образцу Ellipse2: полуоси a, b), §8 (нормализация)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};

/// Эллипс в пространстве: плоскость и полуоси `a`, `b`.
/// A space ellipse: a plane and semi-axes `a`, `b`.
///
/// Тип отсутствует в контракте явно; состав полей принят минимально
/// работоспособным по D-018 — по образцу `Ellipse2` (полуоси) и `Circle3` (плоскость).
/// The type is not given explicitly by the contract; the field layout is taken
/// minimal-workable per D-018, mirroring `Ellipse2` (semi-axes) and `Circle3` (plane).
///
/// # Математика / Math
/// Собственные параметры — две полуоси. Ориентация осей в плоскости фиксируется
/// ссылочной плоскостью (её локальным базисом) и отдельным параметром не является.
/// The own parameters are the two semi-axes. The in-plane axis orientation is
/// fixed by the referenced plane (its local basis) and is not a separate parameter.
///
/// # Единицы / Units
/// Полуоси — безразмерные внутренние единицы длины.
/// The semi-axes are in dimensionless internal length units.
///
/// # Ограничения / Limitations
/// `CurveEval` не реализуется: вычисление требует развернуть плоскость (нет
/// `Model`, D-008). / `CurveEval` is not implemented: evaluation needs the plane
/// resolved (no `Model`, D-008).
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Ellipse3 {
    /// Плоскость эллипса (ссылка на `Plane3`).
    /// The ellipse plane (a `Plane3` reference).
    pub plane: EntityId,
    /// Параметр полуоси `a`. / The semi-axis `a` parameter.
    pub a: ParamId,
    /// Параметр полуоси `b`. / The semi-axis `b` parameter.
    pub b: ParamId,
}

impl Ellipse3 {
    /// Индекс полуоси `a`. / Index of the semi-axis `a`.
    const A: usize = 0;
    /// Индекс полуоси `b`. / Index of the semi-axis `b`.
    const B: usize = 1;
}

impl Entity for Ellipse3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Ellipse3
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

    /// Полуоси приводятся к неотрицательным (идемпотентно).
    /// The semi-axes are made non-negative (idempotent).
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::A) {
            *slot = slot.abs();
        }
        if let Some(slot) = p.get_mut(Self::B) {
            *slot = slot.abs();
        }
    }

    /// Пустой бокс: плоскость неизвестна без `Model`.
    /// An empty box: the plane is unknown without `Model`.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Ellipse3;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_ellipse() -> Ellipse3 {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Ellipse3 {
            plane: ea.insert(EntityTag),
            a: pa.insert(ParamTag),
            b: pa.insert(ParamTag),
        }
    }

    #[test]
    fn ellipse3_param_count_and_dof_are_two() {
        let e = make_ellipse();
        assert_eq!(e.param_count(), 2);
        assert_eq!(e.dof(), 2);
        assert_eq!(e.kind(), EntityKind::Ellipse3);
    }

    #[test]
    fn ellipse3_has_no_internal_residuals() {
        let e = make_ellipse();
        let mut r = [8.0; 1];
        assert_eq!(e.internal_residuals(&[3.0, 2.0], &mut r), 0);
        assert!(close(r[0], 8.0));
    }

    #[test]
    fn ellipse3_normalize_makes_axes_non_negative() {
        let e = make_ellipse();
        let mut p = [-3.0, -2.0];
        e.normalize(&mut p);
        assert!(close(p[0], 3.0));
        assert!(close(p[1], 2.0));
    }

    #[test]
    fn ellipse3_normalize_is_idempotent() {
        let e = make_ellipse();
        let mut p = [-3.0, 2.5];
        e.normalize(&mut p);
        let once = p;
        e.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn ellipse3_bbox_is_empty_by_design() {
        let e = make_ellipse();
        let b = e.bbox(&[3.0, 2.0]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn ellipse3_fields_are_accessible() {
        let e = make_ellipse();
        let _ = e.plane;
        assert_ne!(e.a, e.b);
    }

    #[test]
    fn ellipse3_as_any_downcasts() {
        let e = make_ellipse();
        let x: &dyn Entity = &e;
        assert!(x.as_any().downcast_ref::<Ellipse3>().is_some());
    }
}
