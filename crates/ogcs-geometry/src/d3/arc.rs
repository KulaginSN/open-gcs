// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/arc.rs
// Назначение: дуга в пространстве — плоскость, радиус и два угла обхода.
// Purpose   : a space arc — a plane, a radius and two sweep angles.
//
// Математика: MATH.md §2 (по образцу Circle3/Arc2), §4 (ArcLength), §8 (wrap_pi)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};
use ogcs_math::wrap_pi;

/// Дуга в пространстве: плоскость, радиус и начальный/конечный углы.
/// A space arc: a plane, a radius and start/end angles.
///
/// Тип отсутствует в контракте явно; состав полей принят минимально
/// работоспособным по D-018 — по образцу `Circle3` (плоскость) и `Arc2` (обход).
/// The type is not given explicitly by the contract; the field layout is taken
/// minimal-workable per D-018, mirroring `Circle3` (the plane) and `Arc2` (the sweep).
///
/// # Математика / Math
/// Собственные параметры: радиус и два угла (`3`). Центр и нормаль — в ссылочной
/// плоскости; суммарные 6 + углы даёт раскладка верхнего уровня. Обход
/// `Δθ = wrap_2π(θ₁ − θ₀)` — как в `MATH.md` §4 (ArcLength).
/// Own parameters: the radius and two angles (`3`). The centre and normal live in
/// the referenced plane; the upper-level layout adds them up. The sweep is
/// `Δθ = wrap_2π(θ₁ − θ₀)` as in `MATH.md` §4 (ArcLength).
///
/// # Единицы / Units
/// Радиус — внутренние единицы длины; углы в радианах.
/// The radius is in internal length units; angles in radians.
///
/// # Ограничения / Limitations
/// `CurveEval` не реализуется: вычисление требует развернуть плоскость (нет
/// `Model`, D-008). / `CurveEval` is not implemented: evaluation needs the plane
/// resolved (no `Model`, D-008).
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Arc3 {
    /// Плоскость дуги (ссылка на `Plane3`). / The arc plane (a `Plane3` reference).
    pub plane: EntityId,
    /// Параметр радиуса. / The radius parameter.
    pub radius: ParamId,
    /// Параметр начального угла. / The start-angle parameter.
    pub t0: ParamId,
    /// Параметр конечного угла. / The end-angle parameter.
    pub t1: ParamId,
}

impl Arc3 {
    /// Индекс радиуса в собственном блоке. / Index of the radius in the own block.
    const RADIUS: usize = 0;
    /// Индекс начального угла. / Index of the start angle.
    const T0: usize = 1;
    /// Индекс конечного угла. / Index of the end angle.
    const T1: usize = 2;
}

impl Entity for Arc3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Arc3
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

    /// Радиус неотрицателен, углы нормализованы в `(−π, π]` (идемпотентно).
    /// The radius is non-negative, angles normalized into `(−π, π]` (idempotent).
    ///
    /// # Математика / Math
    /// `MATH.md` §8: `wrap_pi`; разность углов сохраняется по модулю `2π`.
    /// `MATH.md` §8: `wrap_pi`; the angle difference is preserved modulo `2π`.
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::RADIUS) {
            *slot = slot.abs();
        }
        if let Some(slot) = p.get_mut(Self::T0) {
            *slot = wrap_pi(*slot);
        }
        if let Some(slot) = p.get_mut(Self::T1) {
            *slot = wrap_pi(*slot);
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
    use super::Arc3;
    use crate::entity::{Entity, EntityKind};
    use core::f64::consts::PI;
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_arc() -> Arc3 {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Arc3 {
            plane: ea.insert(EntityTag),
            radius: pa.insert(ParamTag),
            t0: pa.insert(ParamTag),
            t1: pa.insert(ParamTag),
        }
    }

    #[test]
    fn arc3_param_count_and_dof_are_three() {
        let a = make_arc();
        assert_eq!(a.param_count(), 3);
        assert_eq!(a.dof(), 3);
        assert_eq!(a.kind(), EntityKind::Arc3);
    }

    #[test]
    fn arc3_has_no_internal_residuals() {
        let a = make_arc();
        let mut r = [1.0; 1];
        assert_eq!(a.internal_residuals(&[2.0, 0.0, 1.0], &mut r), 0);
        assert!(close(r[0], 1.0));
    }

    #[test]
    fn arc3_normalize_makes_radius_non_negative() {
        let a = make_arc();
        let mut p = [-4.0, 0.5, 1.0];
        a.normalize(&mut p);
        assert!(close(p[0], 4.0));
    }

    #[test]
    fn arc3_normalize_wraps_angles() {
        let a = make_arc();
        let mut p = [1.0, 3.0 * PI, -3.0 * PI];
        a.normalize(&mut p);
        assert!(close(p[1], PI));
        assert!(close(p[2], PI));
    }

    #[test]
    fn arc3_normalize_is_idempotent() {
        let a = make_arc();
        let mut p = [-2.0, 7.0, -5.0];
        a.normalize(&mut p);
        let once = p;
        a.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn arc3_bbox_is_empty_by_design() {
        let a = make_arc();
        let b = a.bbox(&[1.0, 0.0, 1.0]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn arc3_fields_are_accessible() {
        let a = make_arc();
        let _ = a.plane;
        let _ = a.radius;
        assert_ne!(a.t0, a.t1);
    }

    #[test]
    fn arc3_as_any_downcasts() {
        let a = make_arc();
        let e: &dyn Entity = &a;
        assert!(e.as_any().downcast_ref::<Arc3>().is_some());
    }
}
