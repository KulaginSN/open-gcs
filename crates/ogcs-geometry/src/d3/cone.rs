// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/cone.rs
// Назначение: конус — ссылка на ось и параметр полуугла.
// Purpose   : a cone — an axis reference and a half-angle parameter.
//
// Математика: MATH.md §2 (Cone: ось 4 + полуугол → 5 DOF), §5 (Coaxial)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};

/// Конус: ось — ссылочная `Axis3`, полуугол — собственный параметр.
/// A cone: the axis is a referenced `Axis3`, the half-angle an own parameter.
///
/// # Математика / Math
/// `MATH.md` §2: `Cone | ось 4 + полуугол | 5`. Ось живёт в ссылочных сущностях;
/// собственный параметр один — полуугол раствора.
/// `MATH.md` §2: `Cone | axis 4 + half-angle | 5`. The axis lives in referenced
/// entities; the own parameter is the half opening angle alone.
///
/// # Единицы / Units
/// Полуугол в радианах. / The half-angle is in radians.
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
pub struct Cone {
    /// Ось конуса (ссылка на `Axis3`). / The cone axis (an `Axis3` reference).
    pub axis: EntityId,
    /// Параметр полуугла. / The half-angle parameter.
    pub half_angle: ParamId,
}

impl Cone {
    /// Индекс полуугла в собственном блоке.
    /// Index of the half-angle in the own block.
    const HALF_ANGLE: usize = 0;
}

impl Entity for Cone {
    fn kind(&self) -> EntityKind {
        EntityKind::Cone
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

    /// Полуугол приводится к неотрицательному (идемпотентно).
    /// The half-angle is made non-negative (idempotent).
    ///
    /// # Вырождения / Degeneracies
    /// Нулевой полуугол вырождает конус в ось; детекция — за верхним уровнем.
    /// A zero half-angle degenerates the cone into its axis; detection belongs
    /// to the upper level.
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::HALF_ANGLE) {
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
    use super::Cone;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_cone() -> Cone {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Cone {
            axis: ea.insert(EntityTag),
            half_angle: pa.insert(ParamTag),
        }
    }

    #[test]
    fn cone_param_count_and_dof_are_own_half_angle() {
        let c = make_cone();
        assert_eq!(c.param_count(), 1);
        assert_eq!(c.dof(), 1);
        assert_eq!(c.kind(), EntityKind::Cone);
    }

    #[test]
    fn cone_has_no_internal_residuals() {
        let c = make_cone();
        let mut r = [2.0; 1];
        assert_eq!(c.internal_residuals(&[0.3], &mut r), 0);
        assert!(close(r[0], 2.0));
    }

    #[test]
    fn cone_normalize_makes_half_angle_non_negative() {
        let c = make_cone();
        let mut p = [-0.4];
        c.normalize(&mut p);
        assert!(close(p[0], 0.4));
    }

    #[test]
    fn cone_normalize_is_idempotent() {
        let c = make_cone();
        let mut p = [-0.4];
        c.normalize(&mut p);
        let once = p;
        c.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn cone_bbox_is_empty_by_design() {
        let c = make_cone();
        let b = c.bbox(&[0.4]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn cone_fields_are_accessible() {
        let c = make_cone();
        let _ = c.axis;
        let _ = c.half_angle;
    }

    #[test]
    fn cone_as_any_downcasts() {
        let c = make_cone();
        let e: &dyn Entity = &c;
        assert!(e.as_any().downcast_ref::<Cone>().is_some());
    }
}
