// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/registry.rs
// Назначение: фабрика ограничений и реестр встроенных видов и плагинов.
// Purpose   : the constraint factory and the registry of built-in kinds and plugins.
//
// Математика: нет (организация каталога). / None (catalogue organization).
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core.

use crate::constraint::{Constraint, ConstraintKind};
use crate::d2;
use ogcs_core::{DetMap, EntityId, Error, Result};

/// Аргументы создания ограничения из реестра.
/// The arguments for creating a constraint from the registry.
///
/// # Единицы / Units
/// `value` — внутренние безразмерные единицы модели (длина или радианы).
/// `value` is in internal dimensionless model units (length or radians).
///
/// # Допущение / Assumption
/// Состав полей контрактом не фиксирован (D-018): минимальный набор для встроенных
/// 2D-видов. Составные 3D-сопряжения и обёртки создаются напрямую своими
/// конструкторами, так как требуют развёрнутых ссылок на компоненты.
/// The field set is not fixed by the contract (D-018): a minimal set for the
/// built-in 2D kinds. Composite 3D mates and wrappers are constructed directly
/// because they need resolved component references.
#[derive(Clone, Debug, Default)]
pub struct ConstraintArgs {
    /// Сущности-операнды в порядке вызова. / Operand entities in call order.
    pub entities: Vec<EntityId>,
    /// Значение размера (длина/угол/радиус). / The dimension value (length/angle/radius).
    pub value: Option<f64>,
    /// Число копий для массивов. / The copy count for patterns.
    pub count: u16,
    /// Индекс контрольной точки. / The control-point index.
    pub index: u16,
    /// Целевые значения параметров для фиксации (`Fix2`). Вызывающий код задаёт их
    /// явно, например текущими координатами сущности. / The target parameter values for
    /// a fix (`Fix2`). The caller sets them explicitly, e.g. to the entity's current
    /// coordinates.
    pub targets: Vec<f64>,
}

/// Фабрика ограничения заданного вида.
/// A factory for a constraint of a given kind.
///
/// # Ошибки / Errors
/// `create` возвращает типизированную ошибку при несовпадении арности или
/// отсутствии обязательного значения.
/// `create` returns a typed error on arity mismatch or a missing required value.
pub trait ConstraintFactory: Send + Sync {
    /// Вид создаваемого ограничения. / The produced constraint kind.
    fn kind(&self) -> ConstraintKind;
    /// Создаёт ограничение. / Creates a constraint.
    fn create(&self, args: &ConstraintArgs) -> Result<Box<dyn Constraint>>;
}

/// Реестр фабрик по виду ограничения.
/// The registry of factories keyed by constraint kind.
///
/// # Детерминизм / Determinism
/// Хранение в `DetMap` даёт стабильный порядок перечисления видов.
/// `DetMap` storage yields a stable enumeration order of kinds.
pub struct Registry {
    factories: DetMap<ConstraintKind, Box<dyn ConstraintFactory>>,
}

impl Registry {
    /// Реестр со встроенными 2D- и 3D-видами каталога.
    /// A registry preloaded with the built-in 2D and 3D catalogue kinds.
    ///
    /// Сопряжения тел, уравнения, неравенства и обёртки требуют дополнительных
    /// данных (ссылки на компоненты, `Program`, границы) и создаются напрямую.
    /// Body mates, equations, inequalities and wrappers need extra data (component
    /// references, a `Program`, bounds) and are constructed directly.
    pub fn builtin() -> Self {
        let mut r = Self {
            factories: DetMap::new(),
        };
        for kind in [
            ConstraintKind::Coincident,
            ConstraintKind::Distance,
            ConstraintKind::Angle,
            ConstraintKind::Horizontal,
            ConstraintKind::Vertical,
            ConstraintKind::Parallel,
            ConstraintKind::Perpendicular,
            ConstraintKind::Tangent,
            ConstraintKind::Concentric,
            ConstraintKind::EqualLength,
            ConstraintKind::EqualRadius,
            ConstraintKind::EqualCurvature,
            ConstraintKind::Symmetric,
            ConstraintKind::Midpoint,
            ConstraintKind::Radius,
            ConstraintKind::Diameter,
            ConstraintKind::ArcLength,
            ConstraintKind::Fix,
            ConstraintKind::Collinear,
            ConstraintKind::Coincident3,
            ConstraintKind::Distance3,
            ConstraintKind::Angle3,
            ConstraintKind::Parallel3,
            ConstraintKind::Perpendicular3,
            ConstraintKind::Concentric3,
            ConstraintKind::Symmetric3,
            ConstraintKind::Tangent3,
        ] {
            r.register(Box::new(BuiltinFactory { kind }));
        }
        r
    }

    /// Регистрирует фабрику под её видом (повторная регистрация заменяет запись).
    /// Registers a factory under its kind (a repeated registration replaces it).
    pub fn register(&mut self, f: Box<dyn ConstraintFactory>) {
        self.factories.insert(f.kind(), f);
    }

    /// Наличие вида в реестре. / Whether the kind is registered.
    pub fn contains(&self, kind: ConstraintKind) -> bool {
        self.factories.contains_key(&kind)
    }

    /// Создаёт ограничение по виду. / Creates a constraint by kind.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` при неизвестном виде. / `InvalidModel` for an unknown kind.
    pub fn create(&self, kind: ConstraintKind, a: &ConstraintArgs) -> Result<Box<dyn Constraint>> {
        let f = self
            .factories
            .get(&kind)
            .ok_or(Error::InvalidModel("unknown constraint kind"))?;
        f.create(a)
    }
}

/// Встроенная фабрика: диспетчеризация по виду на конструкторы каталога 2D.
/// The built-in factory: kind dispatch onto the 2D catalogue constructors.
struct BuiltinFactory {
    kind: ConstraintKind,
}

/// Ожидаемая арность встроенного вида. / The expected arity of a built-in kind.
fn expected_arity(kind: ConstraintKind) -> usize {
    match kind {
        ConstraintKind::Symmetric | ConstraintKind::Midpoint | ConstraintKind::Symmetric3 => 3,
        ConstraintKind::Radius
        | ConstraintKind::Diameter
        | ConstraintKind::ArcLength
        | ConstraintKind::Horizontal
        | ConstraintKind::Vertical
        | ConstraintKind::Fix
        | ConstraintKind::Collinear => {
            if kind == ConstraintKind::Collinear {
                2
            } else {
                1
            }
        }
        _ => 2,
    }
}

/// Совпадение из аргументов: пустые `targets` — точка–точка, `[0.0]`/`[1.0]` — конец отрезка.
/// Coincidence from arguments: empty `targets` — point–point, `[0.0]`/`[1.0]` — line endpoint.
fn coincident_from_targets(e: &[EntityId], targets: &[f64]) -> Result<d2::coincident::Coincident2> {
    use d2::coincident::{Coincident2, LineEnd};
    match targets {
        [] => Ok(Coincident2::new(e[0], e[1])),
        [t] if *t == 0.0 => Ok(Coincident2::at_line_end(e[0], e[1], LineEnd::Start)),
        [t] if *t == 1.0 => Ok(Coincident2::at_line_end(e[0], e[1], LineEnd::End)),
        _ => Err(Error::InvalidModel(
            "coincident: unsupported endpoint selector",
        )),
    }
}

impl ConstraintFactory for BuiltinFactory {
    fn kind(&self) -> ConstraintKind {
        self.kind
    }

    fn create(&self, args: &ConstraintArgs) -> Result<Box<dyn Constraint>> {
        let e = &args.entities;
        if e.len() != expected_arity(self.kind) {
            return Err(Error::InvalidModel("constraint arity mismatch"));
        }
        let value = || {
            args.value
                .ok_or(Error::InvalidModel("constraint value missing"))
        };
        let c: Box<dyn Constraint> = match self.kind {
            ConstraintKind::Coincident => Box::new(coincident_from_targets(e, &args.targets)?),
            ConstraintKind::Distance => Box::new(d2::distance::Distance2::new(
                e[0],
                e[1],
                d2::distance::Value::Const(value()?),
            )),
            ConstraintKind::Angle => Box::new(d2::angle::Angle2::new(
                e[0],
                e[1],
                d2::distance::Value::Const(value()?),
                true,
            )),
            ConstraintKind::Horizontal => Box::new(d2::orientation::Horizontal2::new(e[0])),
            ConstraintKind::Vertical => Box::new(d2::orientation::Vertical2::new(e[0])),
            ConstraintKind::Parallel => Box::new(d2::orientation::Parallel2::new(e[0], e[1])),
            ConstraintKind::Perpendicular => {
                Box::new(d2::orientation::Perpendicular2::new(e[0], e[1]))
            }
            ConstraintKind::Tangent => Box::new(d2::tangent::Tangent2::new(
                e[0],
                e[1],
                d2::tangent::TangentSide::Auto,
            )),
            ConstraintKind::Concentric => Box::new(d2::concentric::Concentric2::new(e[0], e[1])),
            ConstraintKind::EqualLength => Box::new(d2::equal::EqualLength::new(e[0], e[1])),
            ConstraintKind::EqualRadius => Box::new(d2::equal::EqualRadius::new(e[0], e[1])),
            ConstraintKind::EqualCurvature => Box::new(d2::equal::EqualCurvature::new(e[0], e[1])),
            ConstraintKind::Symmetric => Box::new(d2::symmetric::Symmetric2::new(e[0], e[1], e[2])),
            ConstraintKind::Midpoint => Box::new(d2::midpoint::Midpoint2::new(e[0], e[1], e[2])),
            ConstraintKind::Radius => Box::new(d2::radius::Radius::new(
                e[0],
                d2::distance::Value::Const(value()?),
            )),
            ConstraintKind::Diameter => Box::new(d2::radius::Diameter::new(
                e[0],
                d2::distance::Value::Const(value()?),
            )),
            ConstraintKind::ArcLength => Box::new(d2::length::ArcLength::new(
                e[0],
                d2::distance::Value::Const(value()?),
            )),
            ConstraintKind::Fix => {
                if args.targets.is_empty() {
                    return Err(Error::InvalidModel("Fix2 requires target values"));
                }
                Box::new(d2::fix::Fix2::new(
                    e[0],
                    d2::fix::FixMode::Full,
                    &args.targets,
                ))
            }
            ConstraintKind::Collinear => Box::new(d2::orientation::Collinear2::new(e[0], e[1])),
            ConstraintKind::Coincident3 => {
                Box::new(crate::d3::coincident::Coincident3::new(e[0], e[1]))
            }
            ConstraintKind::Distance3 => Box::new(crate::d3::distance::Distance3::new(
                e[0],
                e[1],
                d2::distance::Value::Const(value()?),
            )),
            ConstraintKind::Angle3 => Box::new(crate::d3::angle::Angle3::new(
                e[0],
                e[1],
                d2::distance::Value::Const(value()?),
            )),
            ConstraintKind::Parallel3 => Box::new(crate::d3::parallel::Parallel3::new(e[0], e[1])),
            ConstraintKind::Perpendicular3 => {
                Box::new(crate::d3::perpendicular::Perpendicular3::new(e[0], e[1]))
            }
            ConstraintKind::Concentric3 => {
                Box::new(crate::d3::concentric::Concentric3::new(e[0], e[1]))
            }
            ConstraintKind::Symmetric3 => {
                Box::new(crate::d3::symmetric::Symmetric3::new(e[0], e[1], e[2]))
            }
            ConstraintKind::Tangent3 => Box::new(crate::d3::tangent::Tangent3::new(
                e[0],
                e[1],
                d2::tangent::TangentSide::Auto,
            )),
            _ => return Err(Error::InvalidModel("kind is not a built-in factory")),
        };
        Ok(c)
    }
}

#[cfg(test)]
mod tests {
    use super::{ConstraintArgs, Registry};
    use crate::constraint::ConstraintKind;
    use crate::testutil::eids;

    #[test]
    fn registry_builtin_creates_coincident_normal() {
        let r = Registry::builtin();
        let id = eids(2);
        let args = ConstraintArgs {
            entities: id.clone(),
            ..Default::default()
        };
        let c = r.create(ConstraintKind::Coincident, &args).unwrap();
        assert_eq!(c.kind(), ConstraintKind::Coincident);
        assert_eq!(c.entities(), id.as_slice());
        assert_eq!(c.residual_count(), 2);
    }

    #[test]
    fn registry_register_replaces_factory_boundary() {
        let mut r = Registry::builtin();
        assert!(r.contains(ConstraintKind::Parallel));
        // Повторная регистрация тем же встроенным видом не ломает реестр.
        // Re-registering the same built-in kind keeps the registry consistent.
        r.register(Box::new(super::BuiltinFactory {
            kind: ConstraintKind::Parallel,
        }));
        let id = eids(2);
        let args = ConstraintArgs {
            entities: id,
            ..Default::default()
        };
        assert!(r.create(ConstraintKind::Parallel, &args).is_ok());
    }

    #[test]
    fn registry_unknown_kind_errors() {
        let r = Registry::builtin();
        let args = ConstraintArgs::default();
        assert!(r.create(ConstraintKind::Equation, &args).is_err());
    }

    #[test]
    fn registry_arity_mismatch_errors() {
        let r = Registry::builtin();
        let id = eids(1);
        let args = ConstraintArgs {
            entities: id,
            ..Default::default()
        };
        assert!(r.create(ConstraintKind::Coincident, &args).is_err());
    }

    #[test]
    fn registry_missing_value_errors() {
        let r = Registry::builtin();
        let id = eids(2);
        let args = ConstraintArgs {
            entities: id,
            value: None,
            ..Default::default()
        };
        assert!(r.create(ConstraintKind::Distance, &args).is_err());
    }
}
