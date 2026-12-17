// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/offset.rs
// Назначение: эквидистанта базовой кривой на подписанное расстояние.
// Purpose   : an offset of a base curve by a signed distance.
//
// Математика: MATH.md §2 (Offset: база + расстояние, DOF(базы)+1),
//             §4 (эквидистанты в касаниях и филлетах)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};

/// Эквидистанта: базовая кривая и подписанное расстояние.
/// An offset: the base curve and a signed distance.
///
/// # Математика / Math
/// `MATH.md` §2: `Offset | база + расстояние | DOF(базы)+1`. Собственный
/// параметр здесь один — расстояние; параметры базы принадлежат базовой
/// сущности и раскладываются отдельно (крейт не знает `Model`, D-008).
/// `MATH.md` §2: `Offset | base + distance | DOF(base)+1`. The own parameter
/// here is the distance alone; the base parameters belong to the base entity
/// and are laid out separately (the crate does not know `Model`, D-008).
///
/// # Единицы / Units
/// Расстояние — безразмерные внутренние единицы длины; знак задаёт сторону.
/// The distance is in dimensionless internal length units; the sign selects the side.
///
/// # Вырождения / Degeneracies
/// Вырождения наследуются от базы (например, самопересечения эквидистанты);
/// детекция — за верхним уровнем при разворачивании базы.
/// Degeneracies are inherited from the base (e.g. offset self-intersections);
/// detection belongs to the upper level when the base is resolved.
///
/// # Ограничения / Limitations
/// `CurveEval` не реализуется: вычисление требует развернуть базовую сущность,
/// что невозможно без `Model`. Запросы — через верхний уровень.
/// `CurveEval` is not implemented: evaluation requires resolving the base entity,
/// which is impossible without `Model`. Queries go through the upper level.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Offset2 {
    /// Базовая кривая. / The base curve.
    pub base: EntityId,
    /// Параметр расстояния. / The distance parameter.
    pub dist: ParamId,
}

impl Entity for Offset2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Offset2
    }

    /// Один собственный параметр — расстояние.
    /// One own parameter — the distance.
    fn param_count(&self) -> usize {
        1
    }

    /// Одна собственная степень свободы.
    /// One own degree of freedom.
    fn dof(&self) -> usize {
        1
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Знак расстояния сохраняется: это сторона эквидистанты, не калибровка.
    /// The sign of the distance is kept: it is the offset side, not a gauge.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Пустой бокс: габариты базы неизвестны на уровне геометрии.
    /// An empty box: the base bounds are unknown at the geometry level.
    ///
    /// Вызывающий обязан объединить результат с габаритами базовой сущности.
    /// The caller must union the result with the base entity bounds.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Offset2;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_offset() -> Offset2 {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Offset2 {
            base: ea.insert(EntityTag),
            dist: pa.insert(ParamTag),
        }
    }

    #[test]
    fn offset2_param_count_and_dof_are_own_distance() {
        let o = make_offset();
        assert_eq!(o.param_count(), 1);
        assert_eq!(o.dof(), 1);
        assert_eq!(o.kind(), EntityKind::Offset2);
    }

    #[test]
    fn offset2_has_no_internal_residuals() {
        let o = make_offset();
        let mut r = [3.0; 1];
        assert_eq!(o.internal_residuals(&[1.5], &mut r), 0);
        assert!(close(r[0], 3.0));
    }

    #[test]
    fn offset2_normalize_keeps_signed_distance() {
        let o = make_offset();
        let mut p = [-2.5];
        o.normalize(&mut p);
        assert!(close(p[0], -2.5));
    }

    #[test]
    fn offset2_normalize_is_idempotent() {
        let o = make_offset();
        let mut p = [1.25];
        o.normalize(&mut p);
        let once = p;
        o.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn offset2_bbox_is_empty_by_design() {
        let o = make_offset();
        let b = o.bbox(&[1.0]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn offset2_fields_are_accessible() {
        let o = make_offset();
        let _ = o.base;
        let _ = o.dist;
    }

    #[test]
    fn offset2_as_any_downcasts() {
        let o = make_offset();
        let e: &dyn Entity = &o;
        assert!(e.as_any().downcast_ref::<Offset2>().is_some());
        assert!(e
            .as_any()
            .downcast_ref::<crate::d2::point::Point2>()
            .is_none());
    }
}
