// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/validation.rs
// Назначение: проверка целостности модели — висячие ссылки, NaN, ошибки типов.
// Purpose   : model integrity checks — dangling references, NaN values, type errors.
//
// Математика: MATH.md §13 (целостность ссылок), §8 (конечность величин)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, constraints.

use crate::model::Model;
use ogcs_core::{ConstraintId, DetMap, EntityId, Result, VarId};

/// Отчёт валидации: найденные проблемы модели.
/// A validation report: the problems found in a model.
///
/// # Детерминизм / Determinism
/// Списки собраны из `DetMap`/обхода арен по возрастанию индексов — порядок
/// воспроизводим.
/// Lists are collected from `DetMap`/ascending-index arena walks — the order is
/// reproducible.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ValidationReport {
    /// Сущности, на которые есть ссылки, но которых нет в модели.
    /// Entities that are referenced but missing from the model.
    pub dangling: Vec<EntityId>,
    /// Переменные с не-конечным (NaN/±∞) значением.
    /// Variables with a non-finite (NaN/±∞) value.
    pub nan_vars: Vec<VarId>,
    /// Ограничения с ошибкой типа (арность/число невязок).
    /// Constraints with a type error (arity/residual count).
    pub type_errors: Vec<(ConstraintId, &'static str)>,
}

impl ValidationReport {
    /// Пуст ли отчёт (нет ни одной проблемы).
    /// Whether the report is empty (no problems at all).
    pub fn is_empty(&self) -> bool {
        self.dangling.is_empty() && self.nan_vars.is_empty() && self.type_errors.is_empty()
    }
}

/// Проверяет целостность модели и возвращает отчёт.
/// Validates the model's integrity and returns a report.
///
/// # Математика / Math
/// `MATH.md` §13: ссылки должны разрешаться; `MATH.md` §8: величины конечны.
/// `MATH.md` §13: references must resolve; `MATH.md` §8: quantities are finite.
///
/// # Детерминизм / Determinism
/// Обход арен по возрастанию индексов, дедупликация через `DetMap`.
/// Arenas are walked in ascending index order, deduplicated via `DetMap`.
///
/// # Ошибки / Errors
/// Функция не падает: проблемы собираются в отчёт, а не выбрасываются. `Err`
/// зарезервирован для фатальной несогласованности структуры (не используется
/// при обычной проверке).
/// The function does not fail: problems are accumulated into the report, not
/// thrown. `Err` is reserved for a fatal structural inconsistency (not used
/// during the ordinary check).
pub fn validate(m: &Model) -> Result<ValidationReport> {
    let mut report = ValidationReport::default();

    // Висячие ссылки сущностей: из ограничений и эскизов (плоскость + сущности).
    // Dangling entity references: from constraints and sketches (plane + entities).
    let mut dangling_set: DetMap<EntityId, ()> = DetMap::new();
    let mark = |id: EntityId, set: &mut DetMap<EntityId, ()>| {
        if !m.entities.contains(id) {
            set.insert(id, ());
        }
    };
    for (_, rec) in m.constraints.iter() {
        for &e in &rec.entities {
            mark(e, &mut dangling_set);
        }
    }
    for (_, sketch) in m.sketches.iter() {
        mark(sketch.plane, &mut dangling_set);
        for &e in &sketch.entities {
            mark(e, &mut dangling_set);
        }
    }
    report.dangling = dangling_set.keys().copied().collect();

    // NaN/∞ переменные: обход живых переменных по возрастанию индексов.
    // NaN/∞ variables: walk the live variables in ascending index order.
    for id in m.variables.iter_ids() {
        let bad = match m.variables.value_of(id) {
            None => true,
            Some(v) => !v.is_finite(),
        };
        if bad {
            report.nan_vars.push(id);
        }
    }

    // Ошибки типов ограничений: арность и число невязок.
    // Constraint type errors: arity and residual count.
    for (cid, rec) in m.constraints.iter() {
        let arity = rec.constraint.arity();
        if arity != rec.entities.len() {
            report.type_errors.push((cid, "constraint arity mismatch"));
        } else if rec.constraint.residual_count() == 0 && !rec.constraint.is_driven() {
            report
                .type_errors
                .push((cid, "constraint has no residuals"));
        }
    }

    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::{validate, ValidationReport};
    use crate::model::Model;
    use crate::variable::{VarStatus, Variable};
    use ogcs_autodiff::JacobianBlock;
    use ogcs_constraints::{AnalyticPattern, Constraint, ConstraintKind, Degeneracy, EvalCtx};
    use ogcs_core::{EntityId, Result};

    /// Фиксированное ограничение для тестов валидации.
    /// A fixture constraint for validation tests.
    struct MockConstraint {
        ents: Vec<EntityId>,
        arity: usize,
        residuals: usize,
    }

    impl Constraint for MockConstraint {
        fn kind(&self) -> ConstraintKind {
            ConstraintKind::Coincident
        }
        fn arity(&self) -> usize {
            self.arity
        }
        fn entities(&self) -> &[EntityId] {
            &self.ents
        }
        fn residual_count(&self) -> usize {
            self.residuals
        }
        fn residuals(&self, _ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
            for slot in out.iter_mut() {
                *slot = 1.0;
            }
            Ok(())
        }
        fn jacobian(&self, _ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
            out.row0 = 0;
            Ok(())
        }
        fn dof_removed(&self) -> usize {
            self.residuals
        }
        fn scale(&self, _ctx: &EvalCtx) -> f64 {
            1.0
        }
        fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
            None
        }
        fn analytic_hint(&self) -> Option<AnalyticPattern> {
            None
        }
        fn is_driven(&self) -> bool {
            false
        }
    }

    fn entity_ids() -> Vec<EntityId> {
        let mut arena = ogcs_core::Arena::<ogcs_core::EntityTag>::new();
        let mut out = Vec::new();
        for _ in 0..4 {
            out.push(arena.insert(ogcs_core::EntityTag));
        }
        out
    }

    fn var(value: f64) -> Variable {
        Variable {
            value,
            status: VarStatus::Free,
            scale: 1.0,
            bounds: (1.0, -1.0),
        }
    }

    #[test]
    fn validate_empty_model_reports_nothing() {
        let m = Model::new();
        let report = validate(&m).unwrap();
        assert!(report.is_empty());
    }

    #[test]
    fn validate_nan_variable_is_reported() {
        let mut m = Model::new();
        m.variables.alloc(var(f64::NAN));
        let report = validate(&m).unwrap();
        assert_eq!(report.nan_vars.len(), 1);
        assert!(report.dangling.is_empty());
    }

    #[test]
    fn validate_dangling_constraint_entity_is_reported() {
        let ids = entity_ids();
        let mut m = Model::new();
        // Сущность id[0] отсутствует в модели; ограничение ссылается на неё.
        // Entity id[0] is missing from the model; the constraint references it.
        let c = MockConstraint {
            ents: vec![ids[0]],
            arity: 1,
            residuals: 1,
        };
        m.add_constraint_obj(Box::new(c));
        let report = validate(&m).unwrap();
        assert!(report.dangling.contains(&ids[0]));
    }

    #[test]
    fn validate_arity_mismatch_is_reported() {
        let ids = entity_ids();
        let mut m = Model::new();
        // Арность 2 при одной сущности в записи → ошибка типа.
        // Arity 2 with a single recorded entity → type error.
        let c = MockConstraint {
            ents: vec![ids[0]],
            arity: 2,
            residuals: 1,
        };
        m.add_constraint_obj(Box::new(c));
        let report = validate(&m).unwrap();
        assert_eq!(report.type_errors.len(), 1);
    }

    #[test]
    fn validation_report_is_empty_when_clean() {
        let r = ValidationReport::default();
        assert!(r.is_empty());
    }
}
