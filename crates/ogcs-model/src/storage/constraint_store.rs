// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/storage/constraint_store.rs
// Назначение: арена ограничений с индексом по затронутой сущности.
// Purpose   : the constraint arena with an index by touched entity.
//
// Математика: MATH.md §13 (структурные индексы, O(1) доступ)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::model::ConstraintRec;
use ogcs_core::{Arena, ConstraintId, ConstraintTag, DetMap, EntityId};

/// Хранилище ограничений: арена записей плюс индекс «сущность → ограничения».
/// Constraint storage: the record arena plus an "entity → constraints" index.
///
/// # Детерминизм / Determinism
/// Индекс — `DetMap` со списками в порядке добавления; обход по возрастанию ключа.
/// The index is a `DetMap` with insertion-ordered lists; iteration is by ascending key.
#[derive(Debug, Default)]
pub struct ConstraintStore {
    /// Арена записей ограничений. / The constraint-record arena.
    pub records: Arena<ConstraintRec, ConstraintTag>,
    /// Индекс по затронутой сущности. / Index by touched entity.
    by_entity: DetMap<EntityId, Vec<ConstraintId>>,
}

impl ConstraintStore {
    /// Пустое хранилище. / An empty store.
    pub fn new() -> Self {
        Self::default()
    }

    /// Добавляет запись, обновляя индекс по всем затронутым сущностям.
    /// Adds a record, updating the index for every touched entity.
    pub fn insert(&mut self, rec: ConstraintRec) -> ConstraintId {
        let entities = rec.entities.clone();
        let id = self.records.insert(rec);
        for e in entities {
            let list = self.by_entity.entry(e).or_default();
            if !list.contains(&id) {
                list.push(id);
            }
        }
        id
    }

    /// Удаляет запись из арены и индекса.
    /// Removes a record from the arena and the index.
    pub fn remove(&mut self, c: ConstraintId) -> bool {
        let Some(rec) = self.records.remove(c) else {
            return false;
        };
        for e in rec.entities {
            if let Some(list) = self.by_entity.get_mut(&e) {
                list.retain(|&id| id != c);
            }
        }
        true
    }

    /// Ограничения, касающиеся сущности; неизвестная сущность → пустой срез.
    /// Constraints touching the entity; an unknown entity yields an empty slice.
    pub fn touching(&self, e: EntityId) -> &[ConstraintId] {
        self.by_entity.get(&e).map(|v| v.as_slice()).unwrap_or(&[])
    }
}

#[cfg(test)]
mod tests {
    use super::ConstraintStore;
    use crate::model::ConstraintRec;
    use ogcs_autodiff::JacobianBlock;
    use ogcs_constraints::{AnalyticPattern, Constraint, ConstraintKind, Degeneracy, EvalCtx};
    use ogcs_core::{Arena, EntityTag, Result};

    struct TestFix {
        entities: Vec<ogcs_core::EntityId>,
    }

    impl Constraint for TestFix {
        fn kind(&self) -> ConstraintKind {
            ConstraintKind::Fix
        }
        fn arity(&self) -> usize {
            self.entities.len()
        }
        fn entities(&self) -> &[ogcs_core::EntityId] {
            &self.entities
        }
        fn residual_count(&self) -> usize {
            2
        }
        fn residuals(&self, _ctx: &EvalCtx, _out: &mut [f64]) -> Result<()> {
            Ok(())
        }
        fn jacobian(&self, _ctx: &EvalCtx, _out: &mut JacobianBlock) -> Result<()> {
            Ok(())
        }
        fn dof_removed(&self) -> usize {
            2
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
    }

    fn rec(entities: Vec<ogcs_core::EntityId>) -> ConstraintRec {
        ConstraintRec {
            constraint: std::sync::Arc::new(TestFix {
                entities: entities.clone(),
            }),
            entities,
        }
    }

    #[test]
    fn touching_lists_constraints_per_entity() {
        let mut ea: Arena<EntityTag> = Arena::new();
        let a = ea.insert(EntityTag);
        let b = ea.insert(EntityTag);
        let mut s = ConstraintStore::new();
        let c1 = s.insert(rec(vec![a]));
        let c2 = s.insert(rec(vec![a, b]));
        assert_eq!(s.touching(a), &[c1, c2]);
        assert_eq!(s.touching(b), &[c2]);
    }

    #[test]
    fn touching_unknown_entity_is_empty() {
        let mut ea: Arena<EntityTag> = Arena::new();
        let a = ea.insert(EntityTag);
        let s = ConstraintStore::new();
        assert!(s.touching(a).is_empty());
    }

    #[test]
    fn remove_scrubs_index() {
        let mut ea: Arena<EntityTag> = Arena::new();
        let a = ea.insert(EntityTag);
        let mut s = ConstraintStore::new();
        let c = s.insert(rec(vec![a]));
        assert!(s.remove(c));
        assert!(s.touching(a).is_empty());
        assert!(!s.remove(c));
    }
}
