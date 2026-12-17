// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/small.rs
// Назначение: inline-хранилища малых списков без аллокаций в горячем цикле.
// Purpose   : inline storage for small lists, allocation-free in hot loops.
//
// Математика: MATH.md §19 (малые блоки) — контекст производительности
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — smallvec.

use crate::id::EntityId;

/// Список с inline-ёмкостью `N`: до `N` элементов хранится на стеке.
/// List with inline capacity `N`: up to `N` elements live on the stack.
///
/// # Сложность / Complexity
/// `push` — O(1) амортизированно; первые `N` вставок без аллокаций.
/// `push` — amortised O(1); the first `N` insertions allocate nothing.
///
/// # Единицы / Units
/// Не применимо. / Not applicable.
pub type SmallVec<T, const N: usize> = smallvec::SmallVec<[T; N]>;

/// Типовой малый список идентификаторов сущностей (арность ≤ 8).
/// Typical small list of entity identifiers (arity ≤ 8).
pub type Ids = SmallVec<EntityId, 8>;

#[cfg(test)]
mod tests {
    use super::{Ids, SmallVec};
    use crate::id::EntityId;

    #[test]
    fn ids_stay_inline_up_to_capacity() {
        let mut ids = Ids::new();
        for i in 0..8u32 {
            ids.push(EntityId::from_raw(i, 1));
        }
        assert!(!ids.spilled());
        assert_eq!(ids.len(), 8);
    }

    #[test]
    fn ids_spill_beyond_capacity() {
        let mut ids = Ids::new();
        for i in 0..9u32 {
            ids.push(EntityId::from_raw(i, 1));
        }
        assert!(ids.spilled());
        assert_eq!(ids.len(), 9);
    }

    #[test]
    fn smallvec_push_pop_roundtrip() {
        let mut v: SmallVec<f64, 4> = SmallVec::new();
        v.push(1.0);
        v.push(2.0);
        assert_eq!(v.pop(), Some(2.0));
        assert_eq!(v.pop(), Some(1.0));
        assert_eq!(v.pop(), None);
        assert!(v.is_empty());
    }

    #[test]
    fn smallvec_clear_keeps_usable_buffer() {
        let mut v: SmallVec<u32, 2> = SmallVec::new();
        v.push(3);
        v.clear();
        assert!(v.is_empty());
        v.push(4);
        assert_eq!(v.first(), Some(&4));
    }
}
