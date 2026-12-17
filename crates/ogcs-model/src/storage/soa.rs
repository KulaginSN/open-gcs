// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/storage/soa.rs
// Назначение: structure-of-arrays хранилище переменных для горячих циклов решателя.
// Purpose   : structure-of-arrays variable storage for the solver's hot loops.
//
// Математика: MATH.md §19 (непрерывные массивы), §3 (масштабирование)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::variable::{VarStatus, Variable};
use ogcs_core::{Arena, VarId, VarTag};

/// SoA-хранилище переменных: непрерывные массивы значений, статусов, масштабов и границ.
/// SoA variable storage: contiguous arrays of values, statuses, scales and bounds.
///
/// Индекс слота арены совпадает с индексом во всех массивах; `VarId` выдаётся ареной.
/// The arena slot index equals the index in every array; `VarId`s are issued by the arena.
///
/// # Детерминизм / Determinism
/// Порядок элементов фиксирован порядком аллокации (возрастание индексов).
/// Element order is fixed by allocation order (ascending indices).
#[derive(Debug, Clone, Default)]
pub struct VarStore {
    /// Значения переменных. / Variable values.
    pub values: Vec<f64>,
    /// Статусы переменных. / Variable statuses.
    pub status: Vec<VarStatus>,
    /// Масштабы переменных. / Variable scales.
    pub scale: Vec<f64>,
    /// Нижние границы. / Lower bounds.
    pub lo: Vec<f64>,
    /// Верхние границы. / Upper bounds.
    pub hi: Vec<f64>,
    /// Арена идентификаторов (поколения против устаревших ID).
    /// Identifier arena (generations guard against stale IDs).
    ids: Arena<VarTag>,
}

impl VarStore {
    /// Пустое хранилище без аллокаций. / Empty store without allocations.
    pub fn new() -> Self {
        Self::default()
    }

    /// Срез значений для решателя. / Value slice for the solver.
    #[inline]
    pub fn x(&self) -> &[f64] {
        &self.values
    }

    /// Изменяемый срез значений (горячий цикл решателя).
    /// Mutable value slice (the solver's hot loop).
    #[inline]
    pub fn x_mut(&mut self) -> &mut [f64] {
        &mut self.values
    }

    /// Число выделенных слотов. / Number of allocated slots.
    #[inline]
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Есть ли живые переменные. / Whether any live variable exists.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// Зафиксирована ли переменная; устаревший/невалидный ID → `false`.
    /// Whether a variable is fixed; a stale/invalid ID yields `false`.
    pub fn is_fixed(&self, v: VarId) -> bool {
        if !self.ids.contains(v) {
            return false;
        }
        self.status
            .get(v.index())
            .is_some_and(|&s| s == VarStatus::Fixed)
    }

    /// Выделяет переменную, возвращая стабильный `VarId`.
    /// Allocates a variable, returning a stable `VarId`.
    ///
    /// # Ошибки / Errors
    /// Паник нет; при исчерпании индексного пространства арена выдаёт невалидный ID,
    /// массивы при этом не растут (рассогласование исключено проверкой поколения).
    /// No panics; on index-space exhaustion the arena issues an invalid ID and the
    /// arrays do not grow (mismatch is excluded by the generation check).
    pub fn alloc(&mut self, v: Variable) -> VarId {
        let id = self.ids.insert(VarTag);
        if id.generation() == 0 {
            return id;
        }
        let idx = id.index();
        if idx >= self.values.len() {
            self.values.resize(idx.saturating_add(1), 0.0);
            self.status.resize(idx.saturating_add(1), VarStatus::Free);
            self.scale.resize(idx.saturating_add(1), 1.0);
            self.lo.resize(idx.saturating_add(1), 1.0);
            self.hi.resize(idx.saturating_add(1), -1.0);
        }
        if let Some(slot) = self.values.get_mut(idx) {
            *slot = v.value;
        }
        if let Some(slot) = self.status.get_mut(idx) {
            *slot = v.status;
        }
        if let Some(slot) = self.scale.get_mut(idx) {
            *slot = v.scale;
        }
        if let Some(slot) = self.lo.get_mut(idx) {
            *slot = v.bounds.0;
        }
        if let Some(slot) = self.hi.get_mut(idx) {
            *slot = v.bounds.1;
        }
        id
    }

    /// Удаляет переменную; устаревший ID игнорируется.
    /// Removes a variable; a stale ID is ignored.
    pub fn remove(&mut self, v: VarId) -> bool {
        self.ids.remove(v).is_some()
    }

    /// Проверяет валидность ID. / Checks ID validity.
    #[inline]
    pub fn contains(&self, v: VarId) -> bool {
        self.ids.contains(v)
    }

    /// Обход живых переменных по возрастанию индексов.
    /// Iterates live variables in ascending index order.
    pub fn iter_ids(&self) -> impl Iterator<Item = VarId> + '_ {
        self.ids.iter().map(|(id, _)| id)
    }

    /// Читает значение переменной; устаревший ID → `None`.
    /// Reads a variable's value; a stale ID yields `None`.
    pub fn value_of(&self, v: VarId) -> Option<f64> {
        if !self.ids.contains(v) {
            return None;
        }
        self.values.get(v.index()).copied()
    }

    /// Читает переменную целиком (значение, статус, масштаб, границы).
    /// Reads the whole variable (value, status, scale, bounds).
    ///
    /// # Вырождения / Degeneracies
    /// Устаревший ID → `None`. / A stale ID yields `None`.
    ///
    /// # Сложность / Complexity
    /// O(1). / O(1).
    pub fn get(&self, v: VarId) -> Option<Variable> {
        if !self.ids.contains(v) {
            return None;
        }
        let i = v.index();
        Some(Variable {
            value: self.values.get(i).copied()?,
            status: self.status.get(i).copied()?,
            scale: self.scale.get(i).copied()?,
            bounds: (self.lo.get(i).copied()?, self.hi.get(i).copied()?),
        })
    }

    /// Изменяет переменную целиком; устаревший ID → `false`.
    /// Overwrites the whole variable; a stale ID yields `false`.
    ///
    /// # Сложность / Complexity
    /// O(1). / O(1).
    pub fn set(&mut self, v: VarId, x: Variable) -> bool {
        if !self.ids.contains(v) {
            return false;
        }
        let i = v.index();
        if let Some(slot) = self.values.get_mut(i) {
            *slot = x.value;
        }
        if let Some(slot) = self.status.get_mut(i) {
            *slot = x.status;
        }
        if let Some(slot) = self.scale.get_mut(i) {
            *slot = x.scale;
        }
        if let Some(slot) = self.lo.get_mut(i) {
            *slot = x.bounds.0;
        }
        if let Some(slot) = self.hi.get_mut(i) {
            *slot = x.bounds.1;
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::VarStore;
    use crate::variable::{VarStatus, Variable};

    fn var(value: f64, status: VarStatus) -> Variable {
        Variable {
            value,
            status,
            scale: 1.0,
            bounds: (-10.0, 10.0),
        }
    }

    #[test]
    fn alloc_returns_valid_id_and_fills_arrays() {
        let mut s = VarStore::new();
        let id = s.alloc(var(3.0, VarStatus::Free));
        assert!(s.contains(id));
        assert_eq!(s.x()[id.index()], 3.0);
        assert_eq!(s.lo[id.index()], -10.0);
        assert_eq!(s.hi[id.index()], 10.0);
        assert_eq!(s.len(), 1);
    }

    #[test]
    fn is_fixed_checks_status_and_generation() {
        let mut s = VarStore::new();
        let free = s.alloc(var(1.0, VarStatus::Free));
        let fixed = s.alloc(var(2.0, VarStatus::Fixed));
        assert!(!s.is_fixed(free));
        assert!(s.is_fixed(fixed));
        assert!(s.remove(fixed));
        assert!(!s.is_fixed(fixed));
    }

    #[test]
    fn x_mut_updates_values_in_place() {
        let mut s = VarStore::new();
        let id = s.alloc(var(0.0, VarStatus::Free));
        if let Some(slot) = s.x_mut().get_mut(id.index()) {
            *slot = 5.0;
        }
        assert_eq!(s.value_of(id), Some(5.0));
    }

    #[test]
    fn stale_id_after_remove_is_not_fixed() {
        let mut s = VarStore::new();
        let old = s.alloc(var(1.0, VarStatus::Fixed));
        assert!(s.remove(old));
        let fresh = s.alloc(var(2.0, VarStatus::Free));
        assert_eq!(fresh.index(), old.index());
        assert!(!s.is_fixed(old));
        assert!(!s.is_fixed(fresh));
    }

    #[test]
    fn iter_ids_ascending() {
        let mut s = VarStore::new();
        let a = s.alloc(var(1.0, VarStatus::Free));
        let b = s.alloc(var(2.0, VarStatus::Free));
        let c = s.alloc(var(3.0, VarStatus::Free));
        assert!(s.remove(b));
        let ids: Vec<usize> = s.iter_ids().map(|i| i.index()).collect();
        assert_eq!(ids, vec![a.index(), c.index()]);
    }

    #[test]
    fn get_reads_all_variable_fields() {
        let mut s = VarStore::new();
        let id = s.alloc(Variable {
            value: 2.5,
            status: VarStatus::Driven,
            scale: 0.5,
            bounds: (-1.0, 7.0),
        });
        let got = s.get(id).expect("live variable");
        assert_eq!(got.value, 2.5);
        assert_eq!(got.status, VarStatus::Driven);
        assert_eq!(got.scale, 0.5);
        assert_eq!(got.bounds, (-1.0, 7.0));
    }

    #[test]
    fn get_unknown_or_stale_id_is_none() {
        let mut s = VarStore::new();
        let id = s.alloc(var(1.0, VarStatus::Free));
        assert!(s.remove(id));
        assert!(s.get(id).is_none());
    }

    #[test]
    fn set_overwrites_all_fields_and_reports_success() {
        let mut s = VarStore::new();
        let id = s.alloc(var(1.0, VarStatus::Free));
        let next = Variable {
            value: -4.0,
            status: VarStatus::Fixed,
            scale: 3.0,
            bounds: (0.0, 0.0),
        };
        assert!(s.set(id, next));
        assert_eq!(s.get(id), Some(next));
        assert_eq!(s.x()[id.index()], -4.0);
        assert!(s.is_fixed(id));
    }

    #[test]
    fn set_stale_id_is_rejected_without_touching_data() {
        let mut s = VarStore::new();
        let id = s.alloc(var(1.0, VarStatus::Free));
        assert!(s.remove(id));
        assert!(!s.set(id, var(9.0, VarStatus::Fixed)));
        // Слоты не переиспользуются удалением, живых переменных нет.
        // Slots are not reclaimed by removal; there are no live variables.
        assert_eq!(s.len(), 1);
        assert!(s.is_empty());
        assert!(s.get(id).is_none());
    }

    #[test]
    fn empty_store_defaults() {
        let mut s = VarStore::new();
        assert!(s.is_empty());
        assert!(s.x().is_empty());
        // Устаревший ID: выдан и удалён. / Stale ID: issued then removed.
        let id = s.alloc(var(1.0, VarStatus::Free));
        assert!(s.remove(id));
        assert_eq!(s.value_of(id), None);
        assert!(!s.is_fixed(id));
    }
}
