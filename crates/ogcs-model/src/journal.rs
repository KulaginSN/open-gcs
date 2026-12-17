// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/journal.rs
// Назначение: журнал undo/redo — обратимые записи правок модели.
// Purpose   : an undo/redo journal — reversible records of model edits.
//
// Математика: MATH.md §13 (целостность истории правок) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::model::Model;
use ogcs_core::{Error, Result, VarId};

/// Запись журнала undo/redo. / An undo/redo journal entry.
///
/// # Допущение / Assumption
/// Контракт не задаёт поля записи (`JournalEntry` — непрозрачный тип, D-018).
/// Реализован обратимо-минимальный вариант: изменение значения переменной.
/// Структурные операции (добавление/удаление сущностей) не записываются, так как
/// трейты `Entity`/`Constraint` не требуют `Clone` и объект нельзя восстановить
/// после удаления без расширения их контрактов (см. «Запросы» модуля).
/// The contract leaves the entry fields open (`JournalEntry` is opaque, D-018).
/// The minimally reversible variant is implemented: a variable-value change.
/// Structural operations (entity add/remove) are not recorded, since the
/// `Entity`/`Constraint` traits do not require `Clone` and a removed object cannot
/// be restored without extending their contracts (see the module "Requests").
///
/// # Единицы / Units
/// Значения во внутренних безразмерных единицах. / Values in internal units.
#[derive(Debug, Clone, PartialEq)]
pub enum JournalEntry {
    /// Значение переменной изменено с `from` на `to`.
    /// A variable's value changed from `from` to `to`.
    ///
    /// # Откат / Rollback
    /// `undo` записывает `from`, `redo` — `to`.
    /// `undo` writes `from`, `redo` writes `to`.
    SetValue {
        /// Идентификатор переменной. / The variable identifier.
        var: VarId,
        /// Прежнее значение. / The previous value.
        from: f64,
        /// Новое значение. / The new value.
        to: f64,
    },
}

/// Журнал undo/redo с курсором позиции. / An undo/redo journal with a position cursor.
///
/// # Семантика / Semantics
/// `push` отсекает «красную» ветку после курсора (линейная история); `undo`/`redo`
/// перемещают курсор влево/вправо и применяют обратную/прямую запись.
/// `push` truncates the redo tail past the cursor (linear history); `undo`/`redo`
/// move the cursor left/right and apply the inverse/forward entry.
///
/// # Детерминизм / Determinism
/// Порядок записей фиксирован порядком вставки; курсор — монотонный счётчик.
/// Entry order is fixed by insertion order; the cursor is a monotone counter.
#[derive(Debug, Default)]
pub struct Journal {
    /// Записи в порядке вставки. / Entries in insertion order.
    entries: Vec<JournalEntry>,
    /// Позиция курсора (число записей, доступных для undo).
    /// The cursor position (number of entries available for undo).
    cursor: usize,
}

impl Journal {
    /// Пустой журнал. / An empty journal.
    pub fn new() -> Self {
        Self::default()
    }

    /// Число записей журнала. / The number of journal entries.
    #[inline]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Пуст ли журнал. / Whether the journal is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Записи в порядке вставки. / The entries in insertion order.
    #[inline]
    pub fn entries(&self) -> &[JournalEntry] {
        self.entries.as_slice()
    }

    /// Позиция курсора. / The cursor position.
    #[inline]
    pub fn cursor(&self) -> usize {
        self.cursor
    }

    /// Журнал из готовых записей и курсора — для сериализации и восстановления.
    /// A journal from prepared entries and a cursor — for serialization and restore.
    ///
    /// # Допущение / Assumption
    /// Вызывающий сам гарантирует `cursor ≤ entries.len()`; при несоблюдении курсор
    /// ограничивается длиной, чтобы инвариант `undo`/`redo` не нарушался.
    /// The caller guarantees `cursor ≤ entries.len()`; otherwise the cursor is
    /// clamped to the length, so the `undo`/`redo` invariant cannot break.
    pub fn from_parts(entries: Vec<JournalEntry>, cursor: usize) -> Self {
        let n = entries.len();
        Self {
            entries,
            cursor: cursor.min(n),
        }
    }

    /// Доступен ли откат. / Whether an undo is available.
    #[inline]
    pub fn can_undo(&self) -> bool {
        self.cursor > 0
    }

    /// Доступен ли возврат. / Whether a redo is available.
    #[inline]
    pub fn can_redo(&self) -> bool {
        self.cursor < self.entries.len()
    }

    /// Добавляет запись, отсекая ветку «redo» после курсора.
    /// Adds an entry, truncating the redo tail past the cursor.
    ///
    /// # Сложность / Complexity
    /// O(отсечённого хвоста) плюс O(1) на вставку; вне горячего цикла.
    /// O(truncated tail) plus O(1) per insert; outside the hot loop.
    pub fn push(&mut self, e: JournalEntry) {
        self.entries.truncate(self.cursor);
        self.entries.push(e);
        self.cursor = self.entries.len();
    }

    /// Откатывает последнюю запись. / Undoes the last entry.
    ///
    /// # Ошибки / Errors
    /// `Error::InvalidModel` — переменная записи исчезла из модели.
    /// `Error::InvalidModel` — the entry's variable is no longer in the model.
    pub fn undo(&mut self, m: &mut Model) -> Result<()> {
        if !self.can_undo() {
            return Ok(());
        }
        self.cursor -= 1;
        self.apply(m, self.entries[self.cursor].clone(), false)
    }

    /// Повторно применяет следующую запись. / Redoes the next entry.
    ///
    /// # Ошибки / Errors
    /// `Error::InvalidModel` — переменная записи исчезла из модели.
    /// `Error::InvalidModel` — the entry's variable is no longer in the model.
    pub fn redo(&mut self, m: &mut Model) -> Result<()> {
        if !self.can_redo() {
            return Ok(());
        }
        self.apply(m, self.entries[self.cursor].clone(), true)?;
        self.cursor += 1;
        Ok(())
    }

    /// Применяет запись в прямом или обратном направлении.
    /// Applies an entry in the forward or inverse direction.
    fn apply(&self, m: &mut Model, e: JournalEntry, forward: bool) -> Result<()> {
        match e {
            JournalEntry::SetValue { var, from, to } => {
                let value = if forward { to } else { from };
                set_variable(m, var, value)
            }
        }
    }
}

/// Записывает значение переменной, проверяя её валидность.
/// Writes a variable's value, checking its validity.
///
/// # Ошибки / Errors
/// `Error::InvalidModel`, если переменная неизвестна (устарела или удалена).
/// `Error::InvalidModel` if the variable is unknown (stale or removed).
fn set_variable(m: &mut Model, var: VarId, value: f64) -> Result<()> {
    if !m.variables.contains(var) {
        return Err(Error::InvalidModel("journal: unknown variable"));
    }
    if let Some(slot) = m.variables.x_mut().get_mut(var.index()) {
        *slot = value;
    }
    m.version = m.version.saturating_add(1);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Journal, JournalEntry};
    use crate::model::Model;
    use crate::variable::{VarStatus, Variable};
    use ogcs_core::{Arena, VarTag};

    fn var(value: f64) -> Variable {
        Variable {
            value,
            status: VarStatus::Free,
            scale: 1.0,
            bounds: (1.0, -1.0),
        }
    }

    #[test]
    fn journal_undo_redo_roundtrip_restores_values() {
        let mut m = Model::new();
        let id = m.variables.alloc(var(1.0));
        let mut j = Journal::new();
        j.push(JournalEntry::SetValue {
            var: id,
            from: 1.0,
            to: 2.0,
        });
        assert_eq!(m.variables.value_of(id), Some(1.0));
        // Имитируем, что правка уже применена к модели перед записью в журнал.
        // Emulate that the edit was already applied to the model before journaling.
        if let Some(slot) = m.variables.x_mut().get_mut(id.index()) {
            *slot = 2.0;
        }
        assert_eq!(m.variables.value_of(id), Some(2.0));
        assert!(j.undo(&mut m).is_ok());
        assert_eq!(m.variables.value_of(id), Some(1.0));
        assert!(j.redo(&mut m).is_ok());
        assert_eq!(m.variables.value_of(id), Some(2.0));
    }

    #[test]
    fn journal_undo_at_empty_is_noop() {
        let mut m = Model::new();
        let mut j = Journal::new();
        assert!(j.undo(&mut m).is_ok());
        assert!(j.redo(&mut m).is_ok());
    }

    #[test]
    fn journal_push_after_undo_truncates_redo_tail() {
        let mut m = Model::new();
        let id = m.variables.alloc(var(0.0));
        let mut j = Journal::new();
        j.push(JournalEntry::SetValue {
            var: id,
            from: 0.0,
            to: 1.0,
        });
        j.push(JournalEntry::SetValue {
            var: id,
            from: 1.0,
            to: 2.0,
        });
        assert!(j.undo(&mut m).is_ok());
        assert!(j.can_redo());
        j.push(JournalEntry::SetValue {
            var: id,
            from: 1.0,
            to: 3.0,
        });
        assert!(!j.can_redo());
        assert_eq!(j.len(), 2);
    }

    #[test]
    fn journal_undo_unknown_variable_errors() {
        let mut m = Model::new();
        let mut arena = Arena::<VarTag>::new();
        let ghost = arena.insert(VarTag);
        let mut j = Journal::new();
        j.push(JournalEntry::SetValue {
            var: ghost,
            from: 1.0,
            to: 2.0,
        });
        assert!(matches!(
            j.undo(&mut m),
            Err(ogcs_core::Error::InvalidModel(_))
        ));
    }

    #[test]
    fn journal_new_is_empty() {
        let j = Journal::new();
        assert!(j.is_empty());
        assert!(!j.can_undo());
        assert!(!j.can_redo());
    }
}
