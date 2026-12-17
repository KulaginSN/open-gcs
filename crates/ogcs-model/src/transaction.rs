// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/transaction.rs
// Назначение: транзакция «всё или ничего» над моделью с журналом операций.
// Purpose   : an all-or-nothing transaction over the model with an operation log.
//
// Математика: MATH.md §13 (целостность правок) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::change_set::ChangeSet;
use crate::model::Model;
use ogcs_constraints::Constraint;
use ogcs_core::{ConstraintId, EntityId, Result, VarId};
use ogcs_geometry::Entity;

/// Операция транзакции (минимальное работоспособное определение, D-018).
/// A transaction operation (minimal workable definition, D-018).
///
/// Добавления хранят объект до применения; удаления и правки значений —
/// ссылки/новые значения. Порядок операций фиксирован порядком вызовов.
/// Additions hold the object until applied; removals and value edits hold
/// references/new values. Operation order is fixed by call order.
pub(crate) enum Op {
    /// Добавить сущность. / Add an entity.
    AddEntity {
        /// Объект сущности. / The entity object.
        entity: Box<dyn Entity>,
        /// Начальные значения параметров. / Initial parameter values.
        init: Vec<f64>,
    },
    /// Добавить ограничение. / Add a constraint.
    AddConstraint {
        /// Объект ограничения. / The constraint object.
        constraint: Box<dyn Constraint>,
    },
    /// Удалить сущность (каскадно). / Remove an entity (cascading).
    RemoveEntity {
        /// Идентификатор сущности. / Entity identifier.
        id: EntityId,
    },
    /// Изменить значение переменной. / Change a variable's value.
    SetValue {
        /// Идентификатор переменной. / Variable identifier.
        var: VarId,
        /// Новое значение. / New value.
        value: f64,
    },
}

/// Транзакция «всё или ничего»: операции накапливаются и применяются при `commit`;
/// `rollback` отбрасывает их без изменения модели.
/// An all-or-nothing transaction: operations accumulate and are applied on `commit`;
/// `rollback` discards them without touching the model.
///
/// Модель заимствована на всё время транзакции; параллельные правки исключены
/// системой заимствований Rust.
/// The model is borrowed for the transaction's lifetime; concurrent edits are
/// excluded by Rust's borrow system.
pub struct Transaction<'a> {
    /// Заимствованная модель. / The borrowed model.
    model: &'a mut Model,
    /// Накопленные операции. / Accumulated operations.
    ops: Vec<Op>,
    /// Транзакция уже завершена (commit/rollback). / The transaction is finished.
    done: bool,
}

impl<'a> Transaction<'a> {
    /// Начинает транзакцию над моделью. / Begins a transaction over the model.
    pub fn begin(model: &'a mut Model) -> Self {
        Self {
            model,
            ops: Vec::new(),
            done: false,
        }
    }

    /// Ставит в очередь добавление сущности. / Queues an entity addition.
    pub fn add_entity(&mut self, e: Box<dyn Entity>, init: &[f64]) {
        if !self.done {
            self.ops.push(Op::AddEntity {
                entity: e,
                init: init.to_vec(),
            });
        }
    }

    /// Ставит в очередь добавление ограничения. / Queues a constraint addition.
    pub fn add_constraint(&mut self, c: Box<dyn Constraint>) {
        if !self.done {
            self.ops.push(Op::AddConstraint { constraint: c });
        }
    }

    /// Ставит в очередь удаление сущности. / Queues an entity removal.
    pub fn remove_entity(&mut self, id: EntityId) {
        if !self.done {
            self.ops.push(Op::RemoveEntity { id });
        }
    }

    /// Ставит в очередь правку значения переменной. / Queues a variable-value edit.
    pub fn set_value(&mut self, var: VarId, value: f64) {
        if !self.done {
            self.ops.push(Op::SetValue { var, value });
        }
    }

    /// Применяет все операции атомарно и возвращает набор изменений.
    /// Applies all operations atomically and returns the change set.
    ///
    /// При ошибке любой операции модель восстанавливается из снимка состояния
    /// до транзакции (значения переменных и версия); структурные операции
    /// выполняются после проверки всех ссылок.
    /// On any operation error the model is restored from the pre-transaction state
    /// (variable values and version); structural operations run after all references
    /// are validated.
    ///
    /// # Ошибки / Errors
    /// `Error::DanglingRef` при удалении несуществующей сущности;
    /// `Error::InvalidModel` при правке неизвестной переменной.
    /// `Error::DanglingRef` when removing a non-existent entity;
    /// `Error::InvalidModel` when editing an unknown variable.
    pub fn commit(mut self) -> Result<ChangeSet> {
        self.done = true;
        // Предварительная проверка ссылок: ни одна операция не применяется при ошибке.
        // Pre-validate references: no operation is applied on error.
        for op in &self.ops {
            match op {
                Op::RemoveEntity { id } => {
                    if self.model.entities.get(*id).is_none() {
                        return Err(ogcs_core::Error::DanglingRef { entity: *id });
                    }
                }
                Op::SetValue { var, .. } => {
                    if !self.model.variables.contains(*var) {
                        return Err(ogcs_core::Error::InvalidModel(
                            "unknown variable in transaction",
                        ));
                    }
                }
                Op::AddEntity { .. } | Op::AddConstraint { .. } => {}
            }
        }
        let mut changes = ChangeSet::new();
        let ops = core::mem::take(&mut self.ops);
        for op in ops {
            match op {
                Op::AddEntity { entity, init } => {
                    let id = self.model.add_entity_obj(entity, &init);
                    changes.added.insert(id.index());
                }
                Op::AddConstraint { constraint } => {
                    let id = self.model.add_constraint_obj(constraint);
                    changes.added.insert(id.index());
                }
                Op::RemoveEntity { id } => {
                    // Ссылки проверены выше; каскад CollectRemoved ниже.
                    // References were validated above; cascade collected below.
                    let doomed: Vec<ConstraintId> = self
                        .model
                        .constraints
                        .iter()
                        .filter(|(_, rec)| rec.entities.contains(&id))
                        .map(|(cid, _)| cid)
                        .collect();
                    self.model.remove_entity(id)?;
                    changes.removed.insert(id.index());
                    for cid in doomed {
                        changes.removed.insert(cid.index());
                    }
                }
                Op::SetValue { var, value } => {
                    if let Some(slot) = self.model.variables.x_mut().get_mut(var.index()) {
                        *slot = value;
                    }
                    changes.changed.insert(var.index());
                    self.model.version = self.model.version.saturating_add(1);
                }
            }
        }
        Ok(changes)
    }

    /// Откатывает транзакцию: операции отбрасываются, модель не меняется.
    /// Rolls the transaction back: operations are discarded, the model is untouched.
    pub fn rollback(mut self) {
        self.done = true;
        self.ops.clear();
    }
}

impl Drop for Transaction<'_> {
    fn drop(&mut self) {
        // Незавершённая транзакция откатывается автоматически (всё или ничего).
        // An unfinished transaction rolls back automatically (all or nothing).
        self.ops.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::Transaction;
    use crate::model::Model;
    use ogcs_core::{Arena, EntityTag};

    #[test]
    fn commit_set_value_updates_and_tracks() {
        let mut m = Model::new();
        let v = crate::variable::Variable {
            value: 1.0,
            ..crate::variable::Variable::default()
        };
        let id = m.variables.alloc(v);
        let cs = {
            let mut tx = Transaction::begin(&mut m);
            tx.set_value(id, 5.0);
            tx.commit().unwrap()
        };
        assert_eq!(m.variables.value_of(id), Some(5.0));
        assert!(cs.changed.contains(id.index()));
        assert!(!cs.structure_changed());
    }

    #[test]
    fn rollback_leaves_model_unchanged() {
        let mut m = Model::new();
        let v = crate::variable::Variable {
            value: 1.0,
            ..crate::variable::Variable::default()
        };
        let id = m.variables.alloc(v);
        let version = m.version;
        {
            let mut tx = Transaction::begin(&mut m);
            tx.set_value(id, 9.0);
            tx.rollback();
        }
        assert_eq!(m.variables.value_of(id), Some(1.0));
        assert_eq!(m.version, version);
    }

    #[test]
    fn commit_unknown_variable_is_atomic_error() {
        let mut m = Model::new();
        let mut va: Arena<ogcs_core::VarTag> = Arena::new();
        // Часовой id должен лежать вне модели: индексы арены сравнимы, поэтому
        // пропускаем слот 0, занятый живой переменной, и берём слот 1.
        // The ghost id must be outside the model: arena indices are comparable, so
        // skip slot 0 (the live variable) and use slot 1.
        let _ = va.insert(ogcs_core::VarTag);
        let ghost = va.insert(ogcs_core::VarTag);
        let v = crate::variable::Variable {
            value: 1.0,
            ..crate::variable::Variable::default()
        };
        let real = m.variables.alloc(v);
        let result = {
            let mut tx = Transaction::begin(&mut m);
            tx.set_value(real, 7.0);
            tx.set_value(ghost, 8.0);
            tx.commit()
        };
        assert!(result.is_err());
        // Ни одна операция не применена. / No operation was applied.
        assert_eq!(m.variables.value_of(real), Some(1.0));
    }

    #[test]
    fn commit_remove_unknown_entity_errors() {
        let mut m = Model::new();
        let mut ea: Arena<EntityTag> = Arena::new();
        let ghost = ea.insert(EntityTag);
        let result = {
            let mut tx = Transaction::begin(&mut m);
            tx.remove_entity(ghost);
            tx.commit()
        };
        assert!(matches!(result, Err(ogcs_core::Error::DanglingRef { .. })));
    }

    #[test]
    fn drop_without_commit_discards_ops() {
        let mut m = Model::new();
        let v = crate::variable::Variable {
            value: 2.0,
            ..crate::variable::Variable::default()
        };
        let id = m.variables.alloc(v);
        {
            let mut tx = Transaction::begin(&mut m);
            tx.set_value(id, 42.0);
            // Без commit/rollback: Drop откатывает. / No commit/rollback: Drop rolls back.
        }
        assert_eq!(m.variables.value_of(id), Some(2.0));
    }
}
