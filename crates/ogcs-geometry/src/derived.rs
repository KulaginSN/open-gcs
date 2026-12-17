// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/derived.rs
// Назначение: производные сущности — средняя точка, точка на кривой, проекция.
// Purpose   : derived entities — midpoint, point on curve, projection.
//
// Математика: MATH.md §2 (PointOnCurve: t — переменная, +1), §4 (Midpoint,
//             Position), §15 (проекция точки на кривую)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, VarId};
use ogcs_math::Vec3;

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Производная сущность: определяется из других сущностей и/или переменной.
/// A derived entity: defined from other entities and/or a variable.
///
/// # Математика / Math
/// `MATH.md` §2: `PointOnCurve` хранит параметр кривой `t` как переменную
/// решателя — невязка гладкая, без вложенного поиска на каждой итерации
/// (ключевое решение модуля).
/// `MATH.md` §2: `PointOnCurve` stores the curve parameter `t` as a solver
/// variable — the residual stays smooth, with no nested search per iteration
/// (the module's key decision).
///
/// # Единицы / Units
/// Координаты — безразмерные внутренние единицы длины; `t` безразмерный.
/// Coordinates are dimensionless internal length units; `t` is dimensionless.
///
/// # Ограничения / Limitations
/// Позиции `PointOnCurve` и `Projection` требуют развернуть ссылки, что
/// невозможно без `Model` (D-008); собственные параметры — только у результата
/// (`MidPoint`, `Projection`) и у `t` (`PointOnCurve`).
/// The positions of `PointOnCurve` and `Projection` require resolving references,
/// which is impossible without `Model` (D-008); only the result (`MidPoint`,
/// `Projection`) and `t` (`PointOnCurve`) have own parameters.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub enum Derived {
    /// Средняя точка отрезка `a–b`: собственная позиция `(x, y)`.
    /// The midpoint of the segment `a–b`: its own position `(x, y)`.
    MidPoint {
        /// Первый конец. / The first endpoint.
        a: EntityId,
        /// Второй конец. / The second endpoint.
        b: EntityId,
    },
    /// Точка на кривой: `t` — переменная решателя.
    /// A point on a curve: `t` is a solver variable.
    PointOnCurve {
        /// Кривая. / The curve.
        curve: EntityId,
        /// Параметр кривой как переменная. / The curve parameter as a variable.
        t: VarId,
    },
    /// Проекция точки на сущность: собственная позиция результата `(x, y)`.
    /// The projection of a point onto an entity: the result position `(x, y)`.
    Projection {
        /// Проецируемая точка. / The point being projected.
        point: EntityId,
        /// Целевая сущность. / The target entity.
        onto: EntityId,
    },
}

impl Derived {
    /// Число собственных параметров по варианту.
    /// The number of own parameters by variant.
    fn own_params(&self) -> usize {
        match self {
            Derived::MidPoint { .. } => 2,
            Derived::PointOnCurve { .. } => 1,
            Derived::Projection { .. } => 2,
        }
    }
}

impl Entity for Derived {
    fn kind(&self) -> EntityKind {
        EntityKind::Derived
    }

    fn param_count(&self) -> usize {
        self.own_params()
    }

    fn dof(&self) -> usize {
        self.own_params()
    }

    /// Связь с источниками задаётся ограничениями верхнего уровня,
    /// внутренних невязок нет.
    /// The relation to the sources is enforced by upper-level constraints;
    /// there are no internal residuals.
    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Производные сущности не требуют ренормализации.
    /// Derived entities need no renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Для точечных результатов — бокс собственной позиции;
    /// для `PointOnCurve` — пустой бокс (позиция зависит от кривой).
    /// For point results — the box of the own position; for `PointOnCurve` —
    /// an empty box (the position depends on the curve).
    fn bbox(&self, p: &[f64]) -> BBox {
        match self {
            Derived::MidPoint { .. } | Derived::Projection { .. } => {
                let c = Vec3 {
                    x: at(p, 0),
                    y: at(p, 1),
                    z: 0.0,
                };
                BBox { min: c, max: c }
            }
            Derived::PointOnCurve { .. } => BBox::default(),
        }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Derived;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, VarTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn midpoint() -> Derived {
        let mut arena = Arena::<EntityTag>::new();
        Derived::MidPoint {
            a: arena.insert(EntityTag),
            b: arena.insert(EntityTag),
        }
    }

    fn point_on_curve() -> Derived {
        let mut ea = Arena::<EntityTag>::new();
        let mut va = Arena::<VarTag>::new();
        Derived::PointOnCurve {
            curve: ea.insert(EntityTag),
            t: va.insert(VarTag),
        }
    }

    fn projection() -> Derived {
        let mut arena = Arena::<EntityTag>::new();
        Derived::Projection {
            point: arena.insert(EntityTag),
            onto: arena.insert(EntityTag),
        }
    }

    #[test]
    fn derived_midpoint_param_count_and_dof_are_two() {
        let d = midpoint();
        assert_eq!(d.param_count(), 2);
        assert_eq!(d.dof(), 2);
        assert_eq!(d.kind(), EntityKind::Derived);
    }

    #[test]
    fn derived_point_on_curve_param_count_is_one() {
        let d = point_on_curve();
        assert_eq!(d.param_count(), 1);
        assert_eq!(d.dof(), 1);
    }

    #[test]
    fn derived_projection_param_count_is_two() {
        let d = projection();
        assert_eq!(d.param_count(), 2);
        assert_eq!(d.dof(), 2);
    }

    #[test]
    fn derived_has_no_internal_residuals() {
        let mut r = [8.0; 1];
        assert_eq!(midpoint().internal_residuals(&[1.0, 2.0], &mut r), 0);
        assert_eq!(point_on_curve().internal_residuals(&[0.5], &mut r), 0);
        assert!(close(r[0], 8.0));
    }

    #[test]
    fn derived_normalize_is_idempotent() {
        let mut p = [1.0, 2.0];
        midpoint().normalize(&mut p);
        let once = p;
        midpoint().normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn derived_midpoint_bbox_is_own_position() {
        let b = midpoint().bbox(&[3.0, -4.0]);
        assert!(close(b.min.x, 3.0));
        assert!(close(b.max.y, -4.0));
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn derived_projection_bbox_is_own_position() {
        let b = projection().bbox(&[1.5, 2.5]);
        assert!(close(b.min.x, 1.5));
        assert!(close(b.max.y, 2.5));
    }

    #[test]
    fn derived_point_on_curve_bbox_is_empty_by_design() {
        let b = point_on_curve().bbox(&[0.5]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn derived_variants_are_distinguishable() {
        assert!(matches!(midpoint(), Derived::MidPoint { .. }));
        assert!(matches!(point_on_curve(), Derived::PointOnCurve { .. }));
        assert!(matches!(projection(), Derived::Projection { .. }));
    }

    #[test]
    fn derived_fields_are_accessible() {
        if let Derived::PointOnCurve { curve: _, t } = point_on_curve() {
            let _ = t;
        }
        if let Derived::Projection { point, onto } = projection() {
            assert_ne!(point, onto);
        }
    }

    #[test]
    fn derived_as_any_downcasts() {
        let d = midpoint();
        let e: &dyn Entity = &d;
        assert!(e.as_any().downcast_ref::<Derived>().is_some());
    }
}
