// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/arena.rs
// Назначение: slot-map арена — O(1) вставка/удаление, стабильные ID с поколениями.
// Purpose   : slot-map arena — O(1) insert/remove, stable generational IDs.
//
// Математика: MATH.md — (структуры данных, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — alloc.

use crate::id::{Id, FIRST_GENERATION, INVALID_GENERATION, INVALID_INDEX, LAST_GENERATION};
use alloc::vec::Vec;
use core::fmt;
use core::marker::PhantomData;

/// Максимум слотов: индекс `u32::MAX` зарезервирован под невалидный ID.
/// Slot limit: the index `u32::MAX` is reserved for the invalid ID.
const MAX_SLOTS: usize = u32::MAX as usize;

/// Слот арены: поколение и значение (`None` — свободен).
/// Arena slot: generation and value (`None` means free).
#[derive(Clone)]
struct Slot<T> {
    /// Поколение, выдаваемое текущему/следующему жильцу.
    /// Generation issued to the current/next occupant.
    gen: u32,
    /// Значение либо пусто. / Value or empty.
    value: Option<T>,
}

/// Арена со стабильными идентификаторами: удаление повышает поколение слота,
/// поэтому устаревший ID никогда не адресует новое значение.
/// Arena with stable identifiers: removal bumps the slot generation, so a stale
/// ID can never address a new value.
///
/// # Сложность / Complexity
/// `insert`/`remove`/`get` — O(1) амортизированно; `iter` — O(числа слотов).
/// `insert`/`remove`/`get` — amortised O(1); `iter` — O(number of slots).
///
/// # Единицы / Units
/// Не применимо: контейнер безразмерных данных. / Not applicable: dimensionless container.
///
/// # Ошибки / Errors
/// Паник нет. При исчерпании индексного пространства `insert` отбрасывает
/// значение и возвращает невалидный ID (`generation() == 0`).
/// No panics. When the index space is exhausted `insert` drops the value and
/// returns an invalid ID (`generation() == 0`).
pub struct Arena<T, Tag = T> {
    /// Слоты в порядке индексов. / Slots in index order.
    slots: Vec<Slot<T>>,
    /// Стек свободных индексов (LIFO, детерминирован).
    /// Stack of free indices (LIFO, deterministic).
    free: Vec<u32>,
    /// Число занятых слотов. / Number of occupied slots.
    len: u32,
    /// Метка типа идентификаторов (фантом). / Identifier type tag (phantom).
    _tag: PhantomData<Tag>,
}

impl<T, Tag> Arena<T, Tag> {
    /// Пустая арена без аллокаций. / Empty arena without allocations.
    #[inline]
    pub fn new() -> Self {
        Self {
            slots: Vec::new(),
            free: Vec::new(),
            len: 0,
            _tag: PhantomData,
        }
    }

    /// Пустая арена с резервом слотов (для горячих путей).
    /// Empty arena with reserved slots (for hot paths).
    #[inline]
    pub fn with_capacity(cap: usize) -> Self {
        Self {
            slots: Vec::with_capacity(cap),
            free: Vec::new(),
            len: 0,
            _tag: PhantomData,
        }
    }

    /// Вставляет значение, переиспользуя свободный слот с новым поколением.
    /// Inserts a value, reusing a free slot with a bumped generation.
    pub fn insert(&mut self, value: T) -> Id<Tag> {
        if let Some(idx) = self.free.pop() {
            match self.slots.get_mut(idx as usize) {
                Some(slot) if slot.value.is_none() => {
                    let gen = slot.gen;
                    slot.value = Some(value);
                    self.len = self.len.saturating_add(1);
                    return Id::from_raw(idx, gen);
                }
                // Повреждённый свободный список: значение отбрасывается.
                // Corrupted free list: the value is dropped.
                _ => return Id::from_raw(INVALID_INDEX, INVALID_GENERATION),
            }
        }
        if self.slots.len() >= MAX_SLOTS {
            return Id::from_raw(INVALID_INDEX, INVALID_GENERATION);
        }
        let idx = match u32::try_from(self.slots.len()) {
            Ok(i) => i,
            Err(_) => return Id::from_raw(INVALID_INDEX, INVALID_GENERATION),
        };
        self.slots.push(Slot {
            gen: FIRST_GENERATION,
            value: Some(value),
        });
        self.len = self.len.saturating_add(1);
        Id::from_raw(idx, FIRST_GENERATION)
    }

    /// Удаляет значение, если ID валиден; поколение слота повышается.
    /// Removes the value if the ID is valid; the slot generation is bumped.
    pub fn remove(&mut self, id: Id<Tag>) -> Option<T> {
        let slot = self.slots.get_mut(id.index())?;
        if slot.gen != id.generation() {
            return None;
        }
        let value = slot.value.take()?;
        self.len = self.len.saturating_sub(1);
        slot.gen = slot.gen.saturating_add(1);
        // Исчерпание поколений: слот больше не переиспользуется.
        // Generation exhaustion: the slot is never reused again.
        if slot.gen != LAST_GENERATION {
            self.free.push(id.raw_index());
        }
        Some(value)
    }

    /// Читает значение по ID с проверкой поколения.
    /// Reads a value by ID with a generation check.
    #[inline]
    pub fn get(&self, id: Id<Tag>) -> Option<&T> {
        let slot = self.slots.get(id.index())?;
        if slot.gen != id.generation() {
            return None;
        }
        slot.value.as_ref()
    }

    /// Изменяет значение по ID с проверкой поколения.
    /// Mutates a value by ID with a generation check.
    #[inline]
    pub fn get_mut(&mut self, id: Id<Tag>) -> Option<&mut T> {
        let slot = self.slots.get_mut(id.index())?;
        if slot.gen != id.generation() {
            return None;
        }
        slot.value.as_mut()
    }

    /// Проверяет валидность ID (индекс и поколение).
    /// Checks ID validity (index and generation).
    #[inline]
    pub fn contains(&self, id: Id<Tag>) -> bool {
        self.get(id).is_some()
    }

    /// Обход занятых слотов в порядке возрастания индексов.
    /// Iterates occupied slots in ascending index order.
    pub fn iter(&self) -> impl Iterator<Item = (Id<Tag>, &T)> {
        self.slots.iter().enumerate().filter_map(|(i, slot)| {
            let value = slot.value.as_ref()?;
            let idx = u32::try_from(i).ok()?;
            Some((Id::from_raw(idx, slot.gen), value))
        })
    }

    /// Число занятых слотов. / Number of occupied slots.
    #[inline]
    pub fn len(&self) -> usize {
        self.len as usize
    }

    /// Есть ли живые значения. / Whether any live value exists.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

impl<T: Clone, Tag> Clone for Arena<T, Tag> {
    fn clone(&self) -> Self {
        Self {
            slots: self.slots.clone(),
            free: self.free.clone(),
            len: self.len,
            _tag: PhantomData,
        }
    }
}

impl<T, Tag> Arena<T, Tag> {
    /// Изменяемый обход занятых слотов в порядке возрастания индексов.
    /// Mutable walk over occupied slots in ascending index order.
    pub fn iter_mut(&mut self) -> impl Iterator<Item = (Id<Tag>, &mut T)> {
        self.slots.iter_mut().enumerate().filter_map(|(i, slot)| {
            let gen = slot.gen;
            let value = slot.value.as_mut()?;
            let idx = u32::try_from(i).ok()?;
            Some((Id::from_raw(idx, gen), value))
        })
    }
}

impl<T, Tag> Default for Arena<T, Tag> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: fmt::Debug, Tag> fmt::Debug for Arena<T, Tag> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_map().entries(self.iter()).finish()
    }
}

#[cfg(test)]
mod tests {
    use super::Arena;
    use crate::id::Id;
    use alloc::format;
    use alloc::vec::Vec;
    use proptest::prelude::*;

    #[test]
    fn arena_insert_get_returns_value() {
        let mut a = Arena::<u32>::new();
        let id = a.insert(42);
        assert_eq!(a.get(id), Some(&42));
        assert!(a.contains(id));
    }

    #[test]
    fn arena_remove_then_insert_invalidates_old_id() {
        let mut a = Arena::<u32>::new();
        let old = a.insert(10);
        assert_eq!(a.remove(old), Some(10));
        let fresh = a.insert(20);
        assert_eq!(fresh.index(), old.index());
        assert_ne!(fresh.generation(), old.generation());
        assert!(!a.contains(old));
        assert_eq!(a.get(old), None);
        assert_eq!(a.get(fresh), Some(&20));
    }

    #[test]
    fn arena_remove_with_stale_id_returns_none() {
        let mut a = Arena::<u32>::new();
        let old = a.insert(1);
        assert_eq!(a.remove(old), Some(1));
        let fresh = a.insert(2);
        assert_eq!(a.remove(old), None);
        assert_eq!(a.get(fresh), Some(&2));
    }

    #[test]
    fn arena_len_and_is_empty_track_occupancy() {
        let mut a = Arena::<u32>::new();
        assert!(a.is_empty());
        let id = a.insert(7);
        assert_eq!(a.len(), 1);
        assert_eq!(a.remove(id), Some(7));
        assert!(a.is_empty());
        assert_eq!(a.len(), 0);
    }

    #[test]
    fn arena_get_mut_updates_in_place() {
        let mut a = Arena::<u32>::new();
        let id = a.insert(1);
        let got = a.get_mut(id);
        assert!(got.is_some());
        if let Some(v) = got {
            *v = 5;
        }
        assert_eq!(a.get(id), Some(&5));
    }

    #[test]
    fn arena_iter_is_ordered_by_index() {
        let mut a = Arena::<u32>::new();
        let mut ids = Vec::new();
        for i in 0..5u32 {
            ids.push(a.insert(i));
        }
        assert_eq!(a.remove(ids[1]), Some(1));
        assert_eq!(a.remove(ids[3]), Some(3));
        let indices: Vec<usize> = a.iter().map(|(id, _)| id.index()).collect();
        assert_eq!(indices, alloc::vec![0usize, 2, 4]);
    }

    #[test]
    fn arena_with_capacity_and_default_are_empty() {
        let a = Arena::<u32>::with_capacity(16);
        assert!(a.is_empty());
        let b = Arena::<u32>::default();
        assert!(b.is_empty());
    }

    #[test]
    fn arena_debug_contains_entries() {
        let mut a = Arena::<u32>::new();
        let _id = a.insert(9);
        let s = format!("{a:?}");
        assert!(s.contains("idx="));
    }

    #[test]
    fn arena_supports_separate_id_tag() {
        struct Value(u32);
        struct Tag;
        let mut a: Arena<Value, Tag> = Arena::new();
        let id: Id<Tag> = a.insert(Value(7));
        assert_eq!(a.get(id).map(|v| v.0), Some(7));
        assert_eq!(a.remove(id).map(|v| v.0), Some(7));
        assert!(!a.contains(id));
    }

    proptest! {
        #[test]
        fn arena_live_ids_are_unique(n in 1usize..64) {
            let mut a = Arena::<usize>::new();
            let mut ids = Vec::new();
            for i in 0..n {
                ids.push(a.insert(i));
            }
            prop_assert_eq!(a.len(), n);
            for (k, id) in ids.iter().enumerate() {
                prop_assert!(a.contains(*id));
                prop_assert_eq!(a.get(*id), Some(&k));
            }
            for (i, id_i) in ids.iter().enumerate() {
                for id_j in ids.iter().skip(i.saturating_add(1)) {
                    prop_assert!(id_i != id_j);
                }
            }
        }
    }
}
