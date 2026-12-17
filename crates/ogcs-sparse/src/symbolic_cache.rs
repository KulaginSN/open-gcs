// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/symbolic_cache.rs
// Назначение: кэш символьной факторизации по хешу структуры якобиана.
// Purpose   : the symbolic-factorization cache keyed by the Jacobian structure hash.
//
// Математика: MATH.md §10 (Pattern: hash структуры — ключ кэша; символьная фаза
//             один раз), §9 (кэш символьной фазы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::factor::sparse_cholesky::SymbolicChol;
use crate::pattern::Pattern;
use ogcs_core::{DetMap, Result};
use std::sync::Arc;

/// Кэш символьных факторизаций: ключ — `Pattern::hash`, значение — общий `Arc`.
/// Cache of symbolic factorizations: the key is `Pattern::hash`, the value a shared `Arc`.
///
/// # Математика / Math
/// `MATH.md` §10: символьный анализ выполняется один раз на структуру; при
/// перетаскивании меняются только значения, поэтому кэш срабатывает и выполняется
/// лишь численная фаза.
/// `MATH.md` §10: the symbolic analysis runs once per structure; dragging changes
/// only values, so the cache hits and only the numeric phase runs.
///
/// # Детерминизм / Determinism
/// `DetMap` (упорядоченный обход), хеш структуры не зависит от значений.
/// `DetMap` (ordered traversal); the structure hash does not depend on values.
///
/// # Единицы / Units
/// Счётчики безразмерные. / The counters are dimensionless.
///
/// # Ошибки / Errors
/// Ошибка построителя propagate вызывающему; запись при этом не создаётся.
/// A builder error is propagated to the caller; no entry is created in that case.
#[derive(Clone, Debug, Default)]
pub struct SymbolicCache {
    /// Отображение хеша структуры на символьный анализ.
    /// Map from the structure hash to the symbolic analysis.
    map: DetMap<u64, Arc<SymbolicChol>>,
    /// Число попаданий. / Number of hits.
    hits: u64,
    /// Число промахов (попыток построения). / Number of misses (build attempts).
    misses: u64,
}

impl SymbolicCache {
    /// Возвращает символьный анализ для паттерна, строя его при промахе.
    /// Returns the symbolic analysis for a pattern, building it on a miss.
    ///
    /// # Сложность / Complexity
    /// O(nnz) на хеширование плюс O(log n) на поиск; построение — по стоимости
    /// `build`. Аллокации — только при промахе.
    /// O(nnz) for hashing plus O(log n) for the lookup; building costs whatever
    /// `build` costs. Allocations happen only on a miss.
    ///
    /// # Единицы / Units
    /// Безразмерные ключи и счётчики. / Dimensionless keys and counters.
    ///
    /// # Ошибки / Errors
    /// Ошибка `build` возвращается как есть; промах при этом засчитывается.
    /// A `build` error is returned unchanged; the miss is still counted.
    pub fn get_or_build(
        &mut self,
        p: &Pattern,
        build: impl FnOnce() -> Result<SymbolicChol>,
    ) -> Result<Arc<SymbolicChol>> {
        let hash = p.hash();
        if let Some(found) = self.map.get(&hash) {
            self.hits = self.hits.saturating_add(1);
            return Ok(Arc::clone(found));
        }
        self.misses = self.misses.saturating_add(1);
        let built = Arc::new(build()?);
        self.map.insert(hash, Arc::clone(&built));
        Ok(built)
    }

    /// Удаляет запись по хешу структуры. / Removes the entry by structure hash.
    ///
    /// Счётчики попаданий и промахов не сбрасываются (накопленная статистика).
    /// The hit and miss counters are not reset (accumulated statistics).
    ///
    /// # Сложность / Complexity
    /// O(log n), без аллокаций. / O(log n), allocation-free.
    pub fn invalidate(&mut self, hash: u64) {
        self.map.remove(&hash);
    }

    /// Доля попаданий `hits / (hits + misses)`; без наблюдений — `0.0`.
    /// Hit ratio `hits / (hits + misses)`; `0.0` when there are no observations.
    ///
    /// # Единицы / Units
    /// Безразмерная доля в `[0, 1]`. / A dimensionless ratio in `[0, 1]`.
    ///
    /// # Сложность / Complexity
    /// O(1). / O(1).
    pub fn hit_rate(&self) -> f64 {
        let total = self.hits.saturating_add(self.misses);
        if total == 0 {
            return 0.0;
        }
        self.hits as f64 / total as f64
    }
}

#[cfg(test)]
mod tests {
    use super::SymbolicCache;
    use crate::factor::sparse_cholesky::symbolic;
    use crate::pattern::Pattern;
    use crate::triplet::Coo;
    use ogcs_core::{Error, TAU_RELATIVE};
    use std::cell::Cell;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn pattern() -> Pattern {
        let mut coo = Coo::default();
        for (i, j, v) in [(0, 0, 4.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)] {
            coo.push(i, j, v);
        }
        Pattern::of(&coo.to_csr())
    }

    fn other_pattern() -> Pattern {
        let mut coo = Coo::default();
        coo.push(0, 0, 4.0);
        coo.push(1, 1, 3.0);
        coo.push(2, 2, 5.0);
        Pattern::of(&coo.to_csr())
    }

    #[test]
    fn cache_builds_once_and_then_hits() {
        let p = pattern();
        let mut cache = SymbolicCache::default();
        let calls = Cell::new(0u32);
        let first = cache
            .get_or_build(&p, || {
                calls.set(calls.get() + 1);
                symbolic(&p)
            })
            .unwrap();
        let second = cache
            .get_or_build(&p, || {
                calls.set(calls.get() + 1);
                symbolic(&p)
            })
            .unwrap();
        assert_eq!(calls.get(), 1);
        assert!(std::sync::Arc::ptr_eq(&first, &second));
        assert!(close(cache.hit_rate(), 0.5));
    }

    #[test]
    fn cache_hit_rate_of_fresh_cache_is_zero() {
        let cache = SymbolicCache::default();
        assert!(close(cache.hit_rate(), 0.0));
    }

    #[test]
    fn cache_invalidate_forces_rebuild() {
        let p = pattern();
        let mut cache = SymbolicCache::default();
        let calls = Cell::new(0u32);
        let _ = cache
            .get_or_build(&p, || {
                calls.set(calls.get() + 1);
                symbolic(&p)
            })
            .unwrap();
        cache.invalidate(p.hash());
        let _ = cache
            .get_or_build(&p, || {
                calls.set(calls.get() + 1);
                symbolic(&p)
            })
            .unwrap();
        assert_eq!(calls.get(), 2);
    }

    #[test]
    fn cache_separates_different_structures() {
        let p = pattern();
        let q = other_pattern();
        let mut cache = SymbolicCache::default();
        let _ = cache.get_or_build(&p, || symbolic(&p)).unwrap();
        let _ = cache.get_or_build(&q, || symbolic(&q)).unwrap();
        assert!(close(cache.hit_rate(), 0.0));
        assert_eq!(cache.map.len(), 2);
    }

    #[test]
    fn cache_ignores_value_changes() {
        let mut coo = Coo::default();
        for (i, j, v) in [(0, 0, 4.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)] {
            coo.push(i, j, v);
        }
        let p1 = Pattern::of(&coo.to_csr());
        for v in coo.vals.iter_mut() {
            *v *= 2.0;
        }
        let p2 = Pattern::of(&coo.to_csr());
        let mut cache = SymbolicCache::default();
        let a = cache.get_or_build(&p1, || symbolic(&p1)).unwrap();
        let b = cache.get_or_build(&p2, || symbolic(&p2)).unwrap();
        assert!(std::sync::Arc::ptr_eq(&a, &b));
        assert!(close(cache.hit_rate(), 0.5));
    }

    #[test]
    fn cache_propagates_builder_error_without_inserting() {
        let p = pattern();
        let mut cache = SymbolicCache::default();
        let r = cache.get_or_build(&p, || {
            Err(Error::Numerical {
                block: 0,
                reason: "test",
            })
        });
        assert!(matches!(r, Err(Error::Numerical { .. })));
        assert!(cache.map.is_empty());
        assert!(close(cache.hit_rate(), 0.0));
    }

    #[test]
    fn cache_invalidate_of_unknown_hash_is_noop() {
        let mut cache = SymbolicCache::default();
        cache.invalidate(42);
        assert!(cache.map.is_empty());
    }
}
