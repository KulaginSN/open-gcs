// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-diagnostics (сквозной, базовый уровень 0)
// Файл   : src/metrics.rs
// Назначение: детерминированные счётчики и времени стадий.
// Purpose   : deterministic counters and stage timings.
//
// Математика: MATH.md §19 (бюджеты/сложность), §20 (BUDGET_CHECK_EVERY) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::DetMap;

/// Сводные метрики решения. / Aggregate solve metrics.
///
/// # Детерминизм / Determinism
/// `stage_micros` — `DetMap`; слияние идёт в порядке ключей.
/// `stage_micros` is a `DetMap`; merging iterates in key order.
///
/// # Единицы / Units
/// Счётчики безразмерные; `stage_micros` — микросекунды.
/// Counters are dimensionless; `stage_micros` is in microseconds.
///
/// # Ошибки / Errors
/// Переполнение насыщается (`saturating_add`), паник нет.
/// Overflow saturates (`saturating_add`), no panics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Metrics {
    /// Число итераций. / Number of iterations.
    pub iterations: u64,
    /// Число факторизаций. / Number of factorizations.
    pub factorizations: u64,
    /// Попадания в кэш. / Cache hits.
    pub cache_hits: u64,
    /// Промахи кэша. / Cache misses.
    pub cache_misses: u64,
    /// Откаты. / Rollbacks.
    pub rollbacks: u64,
    /// Микросекунды по стадиям. / Microseconds per stage.
    pub stage_micros: DetMap<&'static str, u64>,
}

impl Metrics {
    /// Записывает `n` итераций. / Records `n` iterations.
    pub fn record_iter(&mut self, n: u32) {
        self.iterations = self.iterations.saturating_add(u64::from(n));
    }

    /// Детерминированно сливает другие метрики в `self`.
    /// Deterministically merges other metrics into `self`.
    ///
    /// # Сложность / Complexity
    /// O(числа стадий), стабильный порядок ключей.
    /// O(number of stages), stable key order.
    pub fn merge(&mut self, o: &Metrics) {
        self.iterations = self.iterations.saturating_add(o.iterations);
        self.factorizations = self.factorizations.saturating_add(o.factorizations);
        self.cache_hits = self.cache_hits.saturating_add(o.cache_hits);
        self.cache_misses = self.cache_misses.saturating_add(o.cache_misses);
        self.rollbacks = self.rollbacks.saturating_add(o.rollbacks);
        for (&name, &micros) in &o.stage_micros {
            let entry = self.stage_micros.entry(name).or_insert(0);
            *entry = entry.saturating_add(micros);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Metrics;
    use proptest::prelude::*;

    #[test]
    fn metrics_record_iter_accumulates() {
        let mut m = Metrics::default();
        m.record_iter(3);
        m.record_iter(4);
        assert_eq!(m.iterations, 7);
    }

    #[test]
    fn metrics_merge_adds_counters_and_stages() {
        let mut a = Metrics {
            iterations: 1,
            factorizations: 2,
            cache_hits: 3,
            cache_misses: 4,
            rollbacks: 5,
            ..Metrics::default()
        };
        assert!(a.stage_micros.insert("solve", 10).is_none());
        let mut b = Metrics {
            iterations: 6,
            factorizations: 7,
            cache_hits: 8,
            cache_misses: 9,
            rollbacks: 10,
            ..Metrics::default()
        };
        assert!(b.stage_micros.insert("solve", 20).is_none());
        assert!(b.stage_micros.insert("plan", 30).is_none());
        a.merge(&b);
        assert_eq!(a.iterations, 7);
        assert_eq!(a.factorizations, 9);
        assert_eq!(a.cache_hits, 11);
        assert_eq!(a.cache_misses, 13);
        assert_eq!(a.rollbacks, 15);
        assert_eq!(a.stage_micros.get("solve"), Some(&30));
        assert_eq!(a.stage_micros.get("plan"), Some(&30));
    }

    #[test]
    fn metrics_merge_is_order_independent_for_stage_insertion() {
        let mut a = Metrics::default();
        assert!(a.stage_micros.insert("z", 1).is_none());
        assert!(a.stage_micros.insert("a", 2).is_none());
        let mut b = Metrics::default();
        assert!(b.stage_micros.insert("a", 3).is_none());
        assert!(b.stage_micros.insert("z", 4).is_none());
        let mut ab = a.clone();
        ab.merge(&b);
        let mut ba = b.clone();
        ba.merge(&a);
        assert_eq!(ab, ba);
    }

    #[test]
    fn metrics_merge_saturates_counters() {
        let mut a = Metrics {
            iterations: u64::MAX,
            ..Metrics::default()
        };
        let b = Metrics {
            iterations: 1,
            ..Metrics::default()
        };
        a.merge(&b);
        assert_eq!(a.iterations, u64::MAX);
    }

    proptest! {
        #[test]
        fn metrics_merge_is_commutative_for_small_counters(i in 0u32..1000, j in 0u32..1000) {
            let mut a = Metrics::default();
            a.record_iter(i);
            let mut b = Metrics::default();
            b.record_iter(j);
            let mut ab = a.clone();
            ab.merge(&b);
            let mut ba = b.clone();
            ba.merge(&a);
            prop_assert_eq!(ab, ba);
        }
    }
}
