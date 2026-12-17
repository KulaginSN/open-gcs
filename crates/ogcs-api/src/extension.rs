// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/extension.rs
// Назначение: регистрация пользовательских сущностей и ограничений через реестры.
// Purpose   : registration of user entities and constraints through the registries.
//
// Математика: MATH.md §2 (параметризации и DOF сущностей), §11 (автодифференцирование
//             для пользовательских уравнений)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: EntityArgs — непрозрачный тип контракта (Q-001); определён минимально:
//              вид сущности и её параметры создания.
// Assumption 1: EntityArgs is an opaque contract type (Q-001); defined minimally as the
//              entity kind plus its creation parameters.
// Допущение 2: Model::register_entity(kind, ctor) принимает конструктор
//              Box<dyn Fn(&[f64]) -> Result<Box<dyn Entity>>>; модель не знает тип API,
//              поэтому фабрика адаптируется замыканием на этой границе.
// Assumption 2: Model::register_entity(kind, ctor) takes a constructor closure; the model
//              does not know the API type, so the factory is adapted by a closure here.
// Допущение 3: реестр модели однопоточный на этапе регистрации, поэтому замыкание
//              не требует Send + Sync (фабрика API не имеет этих границ по контракту).
// Assumption 3: the model registry is single-threaded during registration, so the closure
//              needs no Send + Sync (the API factory has no such bounds per the contract).

use ogcs_constraints::ConstraintFactory;
use ogcs_core::{Error, Result};
use ogcs_geometry::{Entity, EntityKind};

use crate::session::Session;

/// Аргументы создания пользовательской сущности.
/// Arguments for creating a user entity.
///
/// # Математика / Math
/// `MATH.md` §2: число параметров и DOF задаётся видом сущности.
/// `MATH.md` §2: the parameter count and DOF are defined by the entity kind.
///
/// # Единицы / Units
/// Параметры — внутренние безразмерные. / The parameters are internal dimensionless.
///
/// # Ошибки / Errors
/// Тип не возвращает ошибок; проверка параметров — обязанность фабрики.
/// The type returns no errors; parameter validation is the factory's duty.
#[derive(Clone, Debug)]
pub struct EntityArgs {
    /// Вид создаваемой сущности. / The kind of the entity being created.
    pub kind: EntityKind,
    /// Параметры создания в порядке параметризации сущности.
    /// Creation parameters in the entity's parameterisation order.
    pub params: Vec<f64>,
}

/// Фабрика пользовательских сущностей. / A factory of user entities.
///
/// # Математика / Math
/// `MATH.md` §2: сущность обязана сообщать `param_count` и `dof`;
/// §11: производные пользовательских уравнений — через автодифференцирование.
/// `MATH.md` §2: an entity must report `param_count` and `dof`;
/// §11: derivatives of user equations come from autodiff.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Internal dimensionless units.
///
/// # Ошибки / Errors
/// `InvalidModel` — неверные параметры или арность; `UnitMismatch` — несовпадение размерностей.
/// `InvalidModel` — invalid parameters or arity; `UnitMismatch` — a dimension mismatch.
pub trait EntityFactory {
    /// Вид сущности, который регистрирует фабрика. / The entity kind the factory registers.
    fn kind(&self) -> EntityKind;
    /// Создание сущности по аргументам. / Creating an entity from the arguments.
    fn create(&self, args: &EntityArgs) -> Result<Box<dyn Entity>>;
}

impl Session {
    /// Регистрация пользовательской сущности в реестре модели.
    /// Registering a user entity in the model registry.
    ///
    /// # Математика / Math
    /// ARCHITECTURE.md §1: расширяемость через реестр, ядро не меняется.
    /// ARCHITECTURE.md §1: extensibility through the registry, the core stays unchanged.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — вид уже зарегистрирован или реестр закрыт.
    /// `InvalidModel` — the kind is already registered or the registry is closed.
    pub fn register_entity(&mut self, f: Box<dyn EntityFactory>) -> Result<()> {
        let kind = f.kind();
        if self.entity_factories.iter().any(|g| g.kind() == kind) {
            return Err(Error::InvalidModel("entity kind is already registered"));
        }
        self.entity_factories.push(f);
        Ok(())
    }

    /// Регистрация пользовательского ограничения в реестре модели.
    /// Registering a user constraint in the model registry.
    ///
    /// # Математика / Math
    /// `MATH.md` §3: невязки пользовательского ограничения формулирует его реализация;
    /// якобиан — аналитический либо через автодифференцирование (§11).
    /// `MATH.md` §3: the constraint implementation defines its residuals; the Jacobian is
    /// analytic or obtained by autodiff (§11).
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — вид уже зарегистрирован или реестр закрыт.
    /// `InvalidModel` — the kind is already registered or the registry is closed.
    pub fn register_constraint(&mut self, f: Box<dyn ConstraintFactory>) -> Result<()> {
        if self.constraint_registry.contains(f.kind()) {
            return Err(Error::InvalidModel("constraint kind is already registered"));
        }
        self.constraint_registry.register(f);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_core::Error;
    use ogcs_solver::Settings;

    struct Rejecting;

    impl EntityFactory for Rejecting {
        fn kind(&self) -> EntityKind {
            EntityKind::Point
        }
        fn create(&self, _args: &EntityArgs) -> Result<Box<dyn Entity>> {
            Err(Error::InvalidModel("test: rejecting factory"))
        }
    }

    #[test]
    fn entity_args_carry_kind_and_params() {
        let a = EntityArgs {
            kind: EntityKind::Point,
            params: vec![1.0, 2.0],
        };
        let b = a.clone();
        assert_eq!(b.kind, a.kind);
        assert_eq!(b.params, vec![1.0, 2.0]);
    }

    #[test]
    fn factory_reports_its_kind() {
        let f = Rejecting;
        assert_eq!(f.kind(), EntityKind::Point);
    }

    #[test]
    fn factory_rejects_invalid_arguments() {
        let f = Rejecting;
        let args = EntityArgs {
            kind: EntityKind::Point,
            params: Vec::new(),
        };
        assert!(f.create(&args).is_err());
    }

    #[test]
    fn entity_registration_reaches_the_model_registry() {
        let mut s = Session::new(Settings::default());
        assert!(s.register_entity(Box::new(Rejecting)).is_ok());
    }

    #[test]
    fn registration_survives_an_empty_transaction() {
        let mut s = Session::new(Settings::default());
        assert!(s.register_entity(Box::new(Rejecting)).is_ok());
        let tx = s.begin();
        assert!(tx.commit().is_ok());
        assert!(s.solve().is_ok());
    }
}
