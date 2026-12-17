// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/suggestions.rs
// Назначение: предложения по исправлению модели на основе анализа.
// Purpose   : model repair suggestions based on the analysis.
//
// Математика: MATH.md §13 (DOF), §6 (справочные/driven ограничения), §4 (Distance)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: для `AddDimension` используется `ConstraintKind::Distance` — самый
// нейтральный размерный тип каталога §4; выбор конкретного типа — за интерфейсом.
// Assumption: `AddDimension` uses `ConstraintKind::Distance`, the most neutral
// dimensional type of the §4 catalogue; the concrete choice belongs to the UI.

use ogcs_constraints::ConstraintKind;
use ogcs_core::{ConstraintId, EntityId, Ids};
use ogcs_model::Model;

use crate::dof::{constraint_ids, constraint_of, entities};
use crate::explanation::Analysis;

/// Предложение по исправлению. / Repair suggestion.
///
/// # Математика / Math
/// `MATH.md` §13: недоопределённость устраняется размером или фиксацией;
/// избыточность — удалением; конфликт — переводом в справочное (§6).
/// `MATH.md` §13: under-definition is cured by a dimension or a fix; redundancy by
/// removal; a conflict by relaxing to a reference constraint (§6).
pub enum Suggestion {
    /// Добавить размер между сущностями. / Add a dimension between entities.
    AddDimension {
        /// Сущности. / Entities.
        entities: Ids,
        /// Тип ограничения. / Constraint kind.
        kind: ConstraintKind,
    },
    /// Удалить избыточное ограничение. / Remove a redundant constraint.
    RemoveConstraint(ConstraintId),
    /// Перевести конфликтное ограничение в справочное.
    /// Relax a conflicting constraint to a reference one.
    RelaxToDriven(ConstraintId),
    /// Зафиксировать свободную сущность. / Fix a free entity.
    FixEntity(EntityId),
}

/// Сформировать предложения по результатам анализа.
/// Build suggestions from the analysis results.
///
/// # Математика / Math
/// `MATH.md` §13, §6: порядок детерминирован — сначала конфликты, затем
/// избыточность, затем недоопределённость (по возрастанию ключей `DetMap`).
/// `MATH.md` §13, §6: the order is deterministic — conflicts first, then redundancy,
/// then under-definition (ascending `DetMap` keys).
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
pub fn suggest(m: &Model, a: &Analysis) -> Vec<Suggestion> {
    let mut out = Vec::new();

    for mus in a.conflicts.mus.iter() {
        if let Some(&last) = mus.last() {
            out.push(Suggestion::RelaxToDriven(last));
        }
    }
    for &cid in a.redundant.iter() {
        out.push(Suggestion::RemoveConstraint(cid));
    }

    let mut constrained: ogcs_core::DetMap<EntityId, ()> = ogcs_core::DetMap::new();
    for cid in constraint_ids(m) {
        if let Some(c) = constraint_of(m, cid) {
            for &e in c.entities() {
                constrained.insert(e, ());
            }
        }
    }

    for e in entities(m) {
        let dof = a.dof.per_entity.get(&e).copied().unwrap_or(0);
        if dof <= 0 {
            continue;
        }
        if constrained.contains_key(&e) {
            let mut ids = Ids::new();
            ids.push(e);
            out.push(Suggestion::AddDimension {
                entities: ids,
                kind: ConstraintKind::Distance,
            });
        } else {
            out.push(Suggestion::FixEntity(e));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn suggestion_variants_are_constructible() {
        let mut ids = Ids::new();
        let s = Suggestion::AddDimension {
            entities: ids.clone(),
            kind: ConstraintKind::Distance,
        };
        ids.push(EntityId::default());
        assert!(matches!(s, Suggestion::AddDimension { .. }));
    }
}
