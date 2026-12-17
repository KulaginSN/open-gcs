// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/handles.rs
// Назначение: непрозрачные дескрипторы сущностей, ограничений, эскизов, тел и параметров.
// Purpose   : opaque handles for entities, constraints, sketches, bodies and parameters.
//
// Математика: MATH.md — (дескрипторы, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: идентификаторы ядра копируемы и имеют Default (нулевой дескриптор-заглушка
//            возвращается при отказе создания; ошибка фиксируется в транзакции).
// Assumption: core identifiers are Copy and implement Default (a placeholder handle is
//             returned when creation fails; the error is recorded in the transaction).

use ogcs_core::{BodyId, ConstraintId, EntityId, ParamId, SketchId};

/// Дескриптор сущности любого типа. / A handle of an entity of any kind.
///
/// # Математика / Math
/// `MATH.md` §2: тип сущности определяет число параметров и DOF.
/// `MATH.md` §2: the entity kind defines the parameter count and DOF.
///
/// # Единицы / Units
/// Безразмерный идентификатор. / A dimensionless identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EntityHandle(pub(crate) EntityId);

/// Дескриптор ограничения. / A constraint handle.
///
/// # Математика / Math
/// `MATH.md` §3–§5: каталог невязок и снимаемых DOF.
/// `MATH.md` §3–§5: the catalog of residuals and removed DOF.
///
/// # Единицы / Units
/// Безразмерный идентификатор. / A dimensionless identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ConstraintHandle(pub(crate) ConstraintId);

/// Дескриптор эскиза. / A sketch handle.
///
/// # Математика / Math
/// `MATH.md` §2: плоский эскиз — 2D-сущности в локальной плоскости.
/// `MATH.md` §2: a planar sketch — 2D entities in a local plane.
///
/// # Единицы / Units
/// Безразмерный идентификатор. / A dimensionless identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SketchHandle(pub(crate) SketchId);

/// Дескриптор тела сборки. / An assembly body handle.
///
/// # Математика / Math
/// `MATH.md` §2: тело — ссылка на frame, 6 DOF, собственных параметров нет.
/// `MATH.md` §2: a body references a frame, 6 DOF, no own parameters.
///
/// # Единицы / Units
/// Безразмерный идентификатор. / A dimensionless identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct BodyHandle(pub(crate) BodyId);

/// Дескриптор параметра-выражения. / A parameter-expression handle.
///
/// # Математика / Math
/// `MATH.md` §1: параметр хранится во внутренних безразмерных единицах.
/// `MATH.md` §1: a parameter is stored in internal dimensionless units.
///
/// # Единицы / Units
/// Безразмерный идентификатор. / A dimensionless identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ParamHandle(pub(crate) ParamId);

/// Дескриптор точки. / A point handle.
///
/// # Математика / Math
/// `MATH.md` §2: Point — 2 параметра, 2 DOF. / `MATH.md` §2: Point — 2 parameters, 2 DOF.
///
/// # Единицы / Units
/// Координаты — внутренние безразмерные. / Coordinates are internal dimensionless.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct PointHandle(pub(crate) EntityId);

/// Дескриптор прямой (отрезка). / A line (segment) handle.
///
/// # Математика / Math
/// `MATH.md` §2: Line — 4 параметра; §0: `û = (b−a)/|b−a|`.
/// `MATH.md` §2: Line — 4 parameters; §0: `û = (b−a)/|b−a|`.
///
/// # Единицы / Units
/// Координаты — внутренние безразмерные. / Coordinates are internal dimensionless.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct LineHandle(pub(crate) EntityId);

/// Опорная плоскость эскиза. / The supporting plane of a sketch.
///
/// # Математика / Math
/// `MATH.md` §15: базис плоскости строится из нормали устойчивым выбором оси.
/// `MATH.md` §15: the plane basis is built from the normal by a stable axis choice.
///
/// # Единицы / Units
/// Базис безразмерен (единичные векторы). / The basis is dimensionless (unit vectors).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PlaneRef {
    /// Координатная плоскость XY. / The XY coordinate plane.
    XY,
    /// Координатная плоскость YZ. / The YZ coordinate plane.
    YZ,
    /// Координатная плоскость ZX. / The ZX coordinate plane.
    ZX,
    /// Плоскость существующей сущности. / The plane of an existing entity.
    Entity(EntityHandle),
}

impl EntityHandle {
    /// Упаковка дескриптора в `u64` для внешних привязок.
    /// Packs the handle into a `u64` for external bindings.
    ///
    /// # Единицы / Units
    /// Безразмерное целое. / A dimensionless integer.
    pub fn as_u64(self) -> u64 {
        self.0.to_u64()
    }

    /// Распаковка дескриптора из `u64` (обратна `as_u64`).
    /// Unpacks the handle from a `u64` (inverse of `as_u64`).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: неизвестный код не найдёт сущность в модели.
    /// No errors: an unknown code simply will not find an entity in the model.
    pub fn from_u64(bits: u64) -> Self {
        Self(EntityId::from_u64(bits))
    }
}

impl ConstraintHandle {
    /// Упаковка дескриптора в `u64` для внешних привязок.
    /// Packs the handle into a `u64` for external bindings.
    ///
    /// # Единицы / Units
    /// Безразмерное целое. / A dimensionless integer.
    pub fn as_u64(self) -> u64 {
        self.0.to_u64()
    }

    /// Распаковка дескриптора из `u64` (обратна `as_u64`).
    /// Unpacks the handle from a `u64` (inverse of `as_u64`).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: неизвестный код не найдёт ограничение в модели.
    /// No errors: an unknown code simply will not find a constraint in the model.
    pub fn from_u64(bits: u64) -> Self {
        Self(ConstraintId::from_u64(bits))
    }
}

impl PointHandle {
    /// Упаковка дескриптора в `u64` для внешних привязок.
    /// Packs the handle into a `u64` for external bindings.
    ///
    /// # Единицы / Units
    /// Безразмерное целое. / A dimensionless integer.
    pub fn as_u64(self) -> u64 {
        self.0.to_u64()
    }

    /// Распаковка дескриптора из `u64` (обратна `as_u64`).
    /// Unpacks the handle from a `u64` (inverse of `as_u64`).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: неизвестный код не найдёт точку в модели.
    /// No errors: an unknown code simply will not find a point in the model.
    pub fn from_u64(bits: u64) -> Self {
        Self(EntityId::from_u64(bits))
    }
}

impl LineHandle {
    /// Упаковка дескриптора в `u64` для внешних привязок.
    /// Packs the handle into a `u64` for external bindings.
    ///
    /// # Единицы / Units
    /// Безразмерное целое. / A dimensionless integer.
    pub fn as_u64(self) -> u64 {
        self.0.to_u64()
    }

    /// Распаковка дескриптора из `u64` (обратна `as_u64`).
    /// Unpacks the handle from a `u64` (inverse of `as_u64`).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: неизвестный код не найдёт прямую в модели.
    /// No errors: an unknown code simply will not find a line in the model.
    pub fn from_u64(bits: u64) -> Self {
        Self(EntityId::from_u64(bits))
    }
}

impl From<PointHandle> for EntityHandle {
    /// Точка как сущность. / A point as an entity.
    fn from(p: PointHandle) -> Self {
        Self(p.0)
    }
}

impl From<LineHandle> for EntityHandle {
    /// Прямая как сущность. / A line as an entity.
    fn from(l: LineHandle) -> Self {
        Self(l.0)
    }
}

impl PlaneRef {
    /// Базис плоскости: начало и два единичных направления.
    /// The plane basis: origin and two unit directions.
    ///
    /// # Математика / Math
    /// `MATH.md` §15: правый ортонормированный базис, `z = x × y`.
    /// `MATH.md` §15: a right-handed orthonormal basis, `z = x × y`.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — сущность не задаёт плоскость. / `InvalidModel` — the entity defines no plane.
    pub(crate) fn basis(
        self,
        model: &ogcs_model::Model,
    ) -> ogcs_core::Result<([f64; 3], [f64; 3], [f64; 3])> {
        match self {
            PlaneRef::XY => Ok(([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])),
            PlaneRef::YZ => Ok(([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0])),
            PlaneRef::ZX => Ok(([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])),
            PlaneRef::Entity(h) => model.plane_basis(h.0),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn handles_are_copy_and_comparable() {
        let a = EntityHandle(EntityId::default());
        let b = a;
        assert_eq!(a, b);
        let p = PointHandle(a.0);
        assert_eq!(p.0, a.0);
    }

    #[test]
    fn coordinate_planes_have_orthonormal_right_handed_bases() {
        let model = ogcs_model::Model::default();
        for plane in [PlaneRef::XY, PlaneRef::YZ, PlaneRef::ZX] {
            let (o, x, y) = plane.basis(&model).unwrap();
            assert_eq!(o, [0.0, 0.0, 0.0]);
            let dot = x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
            assert!(dot.abs() <= 1.0e-15);
            let nx = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            let ny = y.iter().map(|v| v * v).sum::<f64>().sqrt();
            assert!((nx - 1.0).abs() <= 1.0e-15);
            assert!((ny - 1.0).abs() <= 1.0e-15);
        }
    }

    #[test]
    fn plane_refs_are_distinguishable() {
        assert_ne!(PlaneRef::XY, PlaneRef::YZ);
        assert_ne!(PlaneRef::YZ, PlaneRef::ZX);
        let h = EntityHandle(EntityId::default());
        assert_ne!(PlaneRef::XY, PlaneRef::Entity(h));
    }
}
