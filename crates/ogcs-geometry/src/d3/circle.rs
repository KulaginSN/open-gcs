// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/circle.rs
// Назначение: окружность в пространстве — ссылка на плоскость и параметр радиуса.
// Purpose   : a space circle — a plane reference and a radius parameter.
//
// Математика: MATH.md §2 (Circle3: центр 3 + нормаль 2 + r → 6), §5 (Concentric3)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};

/// Окружность в пространстве: плоскость несёт центр и нормаль, радиус — собственный.
/// A space circle: the plane carries the centre and normal, the radius is own.
///
/// # Математика / Math
/// `MATH.md` §2: `Circle3 | центр 3 + нормаль 2 + r | 6`. Центр и нормаль живут
/// в ссылочной плоскости (`Plane3` → 5 параметров); собственный параметр один —
/// радиус. В сумме раскладка даёт 6.
/// `MATH.md` §2: `Circle3 | centre 3 + normal 2 + r | 6`. The centre and normal
/// live in the referenced plane (`Plane3` → 5 parameters); the own parameter is
/// the radius alone. The layout totals 6.
///
/// # Единицы / Units
/// Радиус — безразмерные внутренние единицы длины.
/// The radius is in dimensionless internal length units.
///
/// # Ограничения / Limitations
/// Вычисление требует развернуть ссылку на плоскость, что невозможно без `Model`
/// (D-008); `CurveEval` не реализуется, запросы — через верхний уровень.
/// Evaluation requires resolving the plane reference, which is impossible without
/// `Model` (D-008); `CurveEval` is not implemented, queries go through the upper level.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Circle3 {
    /// Плоскость окружности (ссылка на `Plane3`).
    /// The circle plane (a `Plane3` reference).
    pub plane: EntityId,
    /// Параметр радиуса. / The radius parameter.
    pub radius: ParamId,
}

impl Circle3 {
    /// Индекс радиуса в собственном блоке параметров.
    /// Index of the radius in the own parameter block.
    const RADIUS: usize = 0;
}

impl Entity for Circle3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Circle3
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
    use super::Circle3;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_circle() -> Circle3 {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Circle3 {
            plane: ea.insert(EntityTag),
            radius: pa.insert(ParamTag),
        }
    }

    #[test]
    fn circle3_param_count_and_dof_are_own_radius() {
        let c = make_circle();
        assert_eq!(c.param_count(), 1);
        assert_eq!(c.dof(), 1);
        assert_eq!(c.kind(), EntityKind::Circle3);
    }

    #[test]
    fn circle3_has_no_internal_residuals() {
        let c = make_circle();
        let mut r = [6.0; 1];
        assert_eq!(c.internal_residuals(&[2.0], &mut r), 0);
        assert!(close(r[0], 6.0));
    }

    #[test]
    fn circle3_normalize_makes_radius_non_negative() {
        let c = make_circle();
        let mut p = [-3.5];
        c.normalize(&mut p);
        assert!(close(p[0], 3.5));
    }

    #[test]
    fn circle3_normalize_is_idempotent() {
        let c = make_circle();
        let mut p = [-3.5];
        c.normalize(&mut p);
        let once = p;
        c.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn circle3_bbox_is_empty_by_design() {
        let c = make_circle();
        let b = c.bbox(&[2.0]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn circle3_fields_are_accessible() {
        let c = make_circle();
        let _ = c.plane;
        let _ = c.radius;
    }

    #[test]
    fn circle3_as_any_downcasts() {
        let c = make_circle();
        let e: &dyn Entity = &c;
        assert!(e.as_any().downcast_ref::<Circle3>().is_some());
        assert!(e
            .as_any()
            .downcast_ref::<crate::d3::sphere::Sphere>()
            .is_none());
    }
}
