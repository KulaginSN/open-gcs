// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/entity.rs
// Назначение: общий контракт геометрической сущности и перечень видов.
// Purpose   : the common geometric-entity contract and the kind catalogue.
//
// Математика: MATH.md §2 (параметризации, DOF, внутренние невязки), §7 (нормализация)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use core::any::Any;

/// Вид геометрической сущности. / The kind of a geometric entity.
///
/// Тип не задан контрактом явно; перечислены все сущности дерева модуля.
/// The type is not given explicitly by the contract; all entities of the module
/// tree are listed.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: an enumeration.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum EntityKind {
    /// Точка плоскости. / A plane point.
    Point,
    /// Прямая, луч или отрезок. / A line, ray or segment.
    Line,
    /// Окружность. / A circle.
    Circle,
    /// Дуга окружности. / A circular arc.
    Arc,
    /// Эллипс. / An ellipse.
    Ellipse2,
    /// Эллиптическая дуга. / An elliptic arc.
    EllipticArc2,
    /// Парабола или гипербола. / A parabola or hyperbola.
    Conic2,
    /// Кривая Безье. / A Bézier curve.
    Bezier2,
    /// B-сплайн. / A B-spline.
    BSpline,
    /// NURBS-кривая. / A NURBS curve.
    Nurbs2,
    /// Эквидистанта. / An offset curve.
    Offset2,
    /// Точка в пространстве. / A space point.
    Point3,
    /// Направление. / A direction.
    Direction3,
    /// Ось. / An axis.
    Axis3,
    /// Плоскость. / A plane.
    Plane3,
    /// Окружность в пространстве. / A space circle.
    Circle3,
    /// Дуга в пространстве. / A space arc.
    Arc3,
    /// Эллипс в пространстве. / A space ellipse.
    Ellipse3,
    /// Составная пространственная кривая. / A composite space curve.
    Curve3,
    /// Сфера. / A sphere.
    Sphere,
    /// Цилиндр. / A cylinder.
    Cylinder,
    /// Конус. / A cone.
    Cone,
    /// Тор. / A torus.
    Torus,
    /// NURBS-поверхность. / A NURBS surface.
    NurbsSurface,
    /// Локальная система координат. / A local coordinate frame.
    Frame3,
    /// Жёсткое тело. / A rigid body.
    Body,
    /// Рабочая плоскость эскиза. / A sketch work plane.
    WorkPlane,
    /// Производная сущность. / A derived entity.
    Derived,
}

/// Общий контракт сущности: вид, параметры, DOF, внутренние связи, габариты.
/// The common entity contract: kind, parameters, DOF, internal relations, bounds.
///
/// # Математика / Math
/// `MATH.md` §2: таблицы параметров и DOF; внутренние невязки (например, равенство
/// радиусов дуги) входят в систему, калибровочные свободы — нет (D-014).
/// `MATH.md` §2: parameter and DOF tables; internal residuals (e.g. the arc's
/// equal-radius condition) enter the system, gauge freedoms do not (D-014).
///
/// # Единицы / Units
/// Все параметры — безразмерные внутренние величины; углы в радианах.
/// All parameters are dimensionless internal quantities; angles in radians.
///
/// # Semantics / Семантика
/// `param_count` и `dof` учитывают **собственные** параметры сущности: ссылочные
/// сущности (`Axis3`, `Sphere`, …) не разворачивают параметры соседей, так как
/// крейт не знает `Model` (D-008).
/// `param_count` and `dof` count the entity's **own** parameters: referencing
/// entities (`Axis3`, `Sphere`, …) do not expand their neighbours' parameters
/// because the crate does not know `Model` (D-008).
///
/// # Ошибки / Errors
/// Паник нет: короткие срезы трактуются как нули, лишние элементы не трогаются.
/// No panics: short slices are treated as zeros, extra entries are untouched.
pub trait Entity: Send + Sync {
    /// Вид сущности. / The entity kind.
    fn kind(&self) -> EntityKind;

    /// Число собственных параметров в глобальном векторе `x`.
    /// The number of own parameters in the global vector `x`.
    fn param_count(&self) -> usize;

    /// Число собственных степеней свободы. / The number of own degrees of freedom.
    fn dof(&self) -> usize;

    /// Записывает внутренние невязки и возвращает их число.
    /// Writes the internal residuals and returns their count.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: например, дуга — `|p₀−c| − |p₁−c| = 0`.
    /// `MATH.md` §2: e.g. the arc condition `|p₀−c| − |p₁−c| = 0`.
    fn internal_residuals(&self, p: &[f64], r: &mut [f64]) -> usize;

    /// Ренормализация параметров после шага решателя (идемпотентна).
    /// Renormalization of parameters after a solver step (idempotent).
    ///
    /// # Математика / Math
    /// `MATH.md` §7–§8: нормализация углов и поворотов; уравнение нормировки
    /// как ограничение не вводится (D-015).
    /// `MATH.md` §7–§8: angle and rotation normalization; no normalization
    /// equation is added as a constraint (D-015).
    fn normalize(&self, p: &mut [f64]);

    /// Габаритный параллелепипед при данных параметрах.
    /// The bounding box at the given parameters.
    fn bbox(&self, p: &[f64]) -> BBox;

    /// Приведение к конкретному типу. / Downcasting to the concrete type.
    fn as_any(&self) -> &dyn Any;
}

#[cfg(test)]
mod tests {
    use super::{Entity, EntityKind};
    use crate::d2::point::Point2;

    #[test]
    fn entity_kind_variants_are_distinct() {
        let all = [
            EntityKind::Point,
            EntityKind::Line,
            EntityKind::Circle,
            EntityKind::Arc,
            EntityKind::Ellipse2,
            EntityKind::EllipticArc2,
            EntityKind::Conic2,
            EntityKind::Bezier2,
            EntityKind::BSpline,
            EntityKind::Nurbs2,
            EntityKind::Offset2,
            EntityKind::Point3,
            EntityKind::Direction3,
            EntityKind::Axis3,
            EntityKind::Plane3,
            EntityKind::Circle3,
            EntityKind::Arc3,
            EntityKind::Ellipse3,
            EntityKind::Curve3,
            EntityKind::Sphere,
            EntityKind::Cylinder,
            EntityKind::Cone,
            EntityKind::Torus,
            EntityKind::NurbsSurface,
            EntityKind::Frame3,
            EntityKind::Body,
            EntityKind::WorkPlane,
            EntityKind::Derived,
        ];
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate() {
                assert_eq!(a == b, i == j);
            }
        }
    }

    #[test]
    fn entity_is_object_safe_and_send_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<Point2>();
        let e: &dyn Entity = &Point2;
        assert_eq!(e.kind(), EntityKind::Point);
    }

    #[test]
    fn entity_as_any_downcasts_to_concrete_type() {
        let e: &dyn Entity = &Point2;
        assert!(e.as_any().downcast_ref::<Point2>().is_some());
    }
}
