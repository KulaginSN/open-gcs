// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/determinism.rs
// Назначение: детерминированные контейнеры, устойчивая сортировка, стабильный хеш.
// Purpose   : deterministic containers, stable sorting, stable hashing.
//
// Математика: MATH.md §10 (Pattern::hash — ключ кэша структуры), §16 (подписи)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — alloc.

use alloc::collections::BTreeMap;

/// Детерминированный ассоциативный контейнер (обход по возрастанию ключа).
/// Deterministic associative container (ascending key order).
pub type DetMap<K, V> = BTreeMap<K, V>;

/// Фиксированный seed проекта: золотое сечение 2^64 (`MATH.md`/D-016).
/// Fixed project seed: golden ratio of 2^64 (`MATH.md`/D-016).
pub const FIXED_SEED: u64 = 0x9E37_79B9_7F4A_7C15;

/// Простой множитель FNV-1a 64 (стандартный, не криптографический).
/// Standard FNV-1a 64 prime (non-cryptographic).
const FNV_PRIME: u64 = 0x0000_0100_0000_01B3;

/// Устойчивая сортировка по ключу: при равных ключах порядок сохраняется.
/// Stable sort by key: equal keys preserve the original order.
///
/// # Сложность / Complexity
/// O(n log n), устойчивая (аллокация внутри `alloc`-сортировки).
/// O(n log n), stable (allocation inside the `alloc` sort).
///
/// # Детерминизм / Determinism
/// Ключ обязан быть полным: при равенстве добавляйте ID (A6).
/// The key must be total: include the ID on ties (A6).
pub fn stable_sort_by<T>(v: &mut [T], key: impl Fn(&T) -> u64) {
    v.sort_by_key(|item| key(item));
}

/// Хеш байтов FNV-1a 64 с начальным состоянием `FIXED_SEED`.
/// FNV-1a 64 byte hash seeded with `FIXED_SEED`.
///
/// # Детерминизм / Determinism
/// Не зависит от платформы, порядка потоков и адресов; для кэшей структуры.
/// Independent of platform, thread order and addresses; for structure caches.
///
/// # Единицы / Units
/// Безразмерный результат. / Dimensionless result.
pub fn hash_bytes(b: &[u8]) -> u64 {
    let mut h = FIXED_SEED;
    for &byte in b {
        h ^= u64::from(byte);
        h = h.wrapping_mul(FNV_PRIME);
    }
    h
}

#[cfg(test)]
mod tests {
    use super::{hash_bytes, stable_sort_by, DetMap, FIXED_SEED};
    use alloc::vec;
    use alloc::vec::Vec;

    struct Item {
        key: u64,
        tag: u32,
    }

    #[test]
    fn stable_sort_orders_by_key() {
        let mut v = vec![
            Item { key: 3, tag: 0 },
            Item { key: 1, tag: 1 },
            Item { key: 2, tag: 2 },
        ];
        stable_sort_by(&mut v, |i| i.key);
        let keys: Vec<u64> = v.iter().map(|i| i.key).collect();
        assert_eq!(keys, vec![1u64, 2, 3]);
    }

    #[test]
    fn stable_sort_preserves_equal_key_order() {
        let mut v = vec![
            Item { key: 7, tag: 10 },
            Item { key: 7, tag: 11 },
            Item { key: 5, tag: 12 },
            Item { key: 7, tag: 13 },
        ];
        stable_sort_by(&mut v, |i| i.key);
        let tags: Vec<u32> = v.iter().map(|i| i.tag).collect();
        assert_eq!(tags, vec![12u32, 10, 11, 13]);
    }

    #[test]
    fn hash_bytes_is_repeatable() {
        let data = [1u8, 2, 3, 250];
        assert_eq!(hash_bytes(&data), hash_bytes(&data));
    }

    #[test]
    fn hash_bytes_distinguishes_inputs() {
        assert_ne!(hash_bytes(&[1u8, 2]), hash_bytes(&[2u8, 1]));
        assert_ne!(hash_bytes(&[]), hash_bytes(&[0u8]));
    }

    #[test]
    fn hash_bytes_of_empty_is_seed() {
        assert_eq!(hash_bytes(&[]), FIXED_SEED);
    }

    #[test]
    fn det_map_iterates_in_key_order() {
        let mut m: DetMap<u32, u32> = DetMap::new();
        assert!(m.insert(3, 30).is_none());
        assert!(m.insert(1, 10).is_none());
        assert!(m.insert(2, 20).is_none());
        let keys: Vec<u32> = m.keys().copied().collect();
        assert_eq!(keys, vec![1u32, 2, 3]);
    }
}
