// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/change_set.rs
// Назначение: dirty-трекинг изменений модели битовыми множествами.
// Purpose   : dirty tracking of model changes with bit sets.
//
// Математика: MATH.md §13 (инкрементальный пересчёт по затронутым компонентам)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::BitSet;

/// Набор изменений модели: добавленные, удалённые, изменённые индексы слотов и
/// изменённые параметры. Отображение change_set → компоненты выполняет
/// `ogcs-solver::incremental`.
/// A model change set: added, removed and changed slot indices plus changed
/// parameters. Mapping change_set → components is done by `ogcs-solver::incremental`.
///
/// # Детерминизм / Determinism
/// `BitSet` обходится по возрастанию индексов; слияние — поразрядное ИЛИ.
/// `BitSet` iterates in ascending index order; merging is word-wise OR.
#[derive(Debug, Clone, Default)]
pub struct ChangeSet {
    /// Индексы добавленных записей. / Indices of added records.
    pub added: BitSet,
    /// Индексы удалённых записей. / Indices of removed records.
    pub removed: BitSet,
    /// Индексы изменённых записей. / Indices of changed records.
    pub changed: BitSet,
    /// Индексы изменённых параметров. / Indices of changed parameters.
    pub params_changed: BitSet,
}

impl ChangeSet {
    /// Пустой набор изменений. / An empty change set.
    pub fn new() -> Self {
        Self::default()
    }

    /// Сливает другой набор в этот (объединение всех множеств).
    /// Merges another set into this one (union of all sets).
    ///
    /// # Сложность / Complexity
    /// O(числа слов), без аллокаций при достаточной ёмкости.
    /// O(number of words), allocation-free with sufficient capacity.
    pub fn merge(&mut self, o: &ChangeSet) {
        self.added.union_with(&o.added);
        self.removed.union_with(&o.removed);
        self.changed.union_with(&o.changed);
        self.params_changed.union_with(&o.params_changed);
    }

    /// Менялась ли структура модели (добавления или удаления).
    /// Whether the model structure changed (additions or removals).
    pub fn structure_changed(&self) -> bool {
        self.added.iter().next().is_some() || self.removed.iter().next().is_some()
    }

    /// Пуст ли набор (нет ни одного изменения).
    /// Whether the set is empty (no changes at all).
    pub fn is_empty(&self) -> bool {
        self.added.iter().next().is_none()
            && self.removed.iter().next().is_none()
            && self.changed.iter().next().is_none()
            && self.params_changed.iter().next().is_none()
    }
}

#[cfg(test)]
mod tests {
    use super::ChangeSet;

    #[test]
    fn new_is_empty_and_structure_unchanged() {
        let c = ChangeSet::new();
        assert!(c.is_empty());
        assert!(!c.structure_changed());
    }

    #[test]
    fn added_marks_structure_change() {
        let mut c = ChangeSet::new();
        assert!(c.added.insert(3));
        assert!(!c.is_empty());
        assert!(c.structure_changed());
    }

    #[test]
    fn changed_values_alone_do_not_change_structure() {
        let mut c = ChangeSet::new();
        assert!(c.changed.insert(1));
        assert!(!c.is_empty());
        assert!(!c.structure_changed());
    }

    #[test]
    fn params_changed_counts_as_non_empty() {
        let mut c = ChangeSet::new();
        assert!(c.params_changed.insert(7));
        assert!(!c.is_empty());
        assert!(!c.structure_changed());
    }

    #[test]
    fn merge_unions_all_sets() {
        let mut a = ChangeSet::new();
        assert!(a.added.insert(1));
        let mut b = ChangeSet::new();
        assert!(b.removed.insert(2));
        assert!(b.changed.insert(3));
        assert!(b.params_changed.insert(4));
        a.merge(&b);
        assert!(a.added.contains(1));
        assert!(a.removed.contains(2));
        assert!(a.changed.contains(3));
        assert!(a.params_changed.contains(4));
        assert!(a.structure_changed());
    }

    #[test]
    fn merge_is_idempotent() {
        let mut a = ChangeSet::new();
        assert!(a.changed.insert(5));
        let b = a.clone();
        a.merge(&b);
        assert!(a.changed.contains(5));
        assert_eq!(a.changed.iter().count(), 1);
    }
}
