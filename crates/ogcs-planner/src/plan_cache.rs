// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/plan_cache.rs
// Назначение: кэш планов по структурному хешу с детерминированной статистикой попаданий.
// Purpose   : plan cache keyed by the structural hash with deterministic hit statistics.
//
// Математика: MATH.md §10 (хеш структуры как ключ кэша); ARCHITECTURE.md §9
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: контракт объявляет hits/misses как u64, но get(&self) обязан считать
//              статистику, поэтому приватные счётчики — Cell<u64> (внутренняя мутабельность).
//              Публичный API не изменён; PlanCache остаётся Send, но не Sync.
// Assumption 1: the contract declares hits/misses as u64, but get(&self) must record
//               statistics, so the private counters are Cell<u64> (interior mutability).
//               The public API is unchanged; PlanCache stays Send but not Sync.
// Допущение 2: конструктор в контракте отсутствует; предоставлен Default как минимальный
//              способ создания (поля приватные).
// Assumption 2: the contract has no constructor; Default is provided as the minimal
//               creation path (the fields are private).

use std::cell::Cell;
use std::sync::Arc;

use ogcs_core::DetMap;

use crate::plan::Plan;

/// Кэш планов: ключ — структурный хеш плана, значение — разделяемый план.
/// Plan cache: the key is the structural plan hash, the value is a shared plan.
///
/// # Математика / Math
/// `MATH.md` §10 и ARCHITECTURE.md §9: кэшируется структура, а не значения параметров,
/// поэтому перетаскивание не инвалидирует план.
/// `MATH.md` §10 and ARCHITECTURE.md §9: the structure is cached, not parameter values,
/// so dragging does not invalidate the plan.
///
/// # Единицы / Units
/// Счётчики безразмерны; hit_rate — доля в [0, 1].
/// Counters are dimensionless; hit_rate is a fraction in [0, 1].
///
/// # Ошибки / Errors
/// Ошибок нет: промах возвращает None, а не ошибку.
/// No errors: a miss returns None instead of an error.
pub struct PlanCache {
    /// Детерминированное отображение хеш → план. / Deterministic map hash → plan.
    map: DetMap<u64, Arc<Plan>>,
    /// Число попаданий. / Number of hits.
    hits: Cell<u64>,
    /// Число промахов. / Number of misses.
    misses: Cell<u64>,
}

impl Default for PlanCache {
    fn default() -> Self {
        Self {
            map: DetMap::new(),
            hits: Cell::new(0),
            misses: Cell::new(0),
        }
    }
}

impl PlanCache {
    /// Поиск плана по структурному хешу; учитывает попадание или промах.
    /// Lookup of a plan by structural hash; records a hit or a miss.
    ///
    /// # Математика / Math
    /// Ключ — `Plan::hash` (структура, не значения). / The key is `Plan::hash` (structure, not values).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: отсутствие ключа — это `None`. / No errors: a missing key is `None`.
    ///
    /// # Сложность / Complexity
    /// O(log n) на детерминированном отображении. / O(log n) on the deterministic map.
    pub fn get(&self, h: u64) -> Option<Arc<Plan>> {
        match self.map.get(&h) {
            Some(p) => {
                self.hits.set(self.hits.get().saturating_add(1));
                Some(Arc::clone(p))
            }
            None => {
                self.misses.set(self.misses.get().saturating_add(1));
                None
            }
        }
    }

    /// Сохранение плана под структурным хешем (замена прежнего значения).
    /// Storing a plan under its structural hash (replacing the previous value).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn put(&mut self, h: u64, p: Arc<Plan>) {
        self.map.insert(h, p);
    }

    /// Возвращает план для текущей декомпозиции: попадание из кэша либо
    /// построение и сохранение по структурному хешу.
    /// Returns a plan for the current decomposition: a cache hit or a newly
    /// built and stored plan keyed by its structural hash.
    pub fn update(
        &mut self,
        _cs: &ogcs_model::ChangeSet,
        m: &ogcs_model::Model,
        dec: &ogcs_decompose::Decomposition,
        a: &ogcs_analysis::Analysis,
    ) -> ogcs_core::Result<Arc<Plan>> {
        let fresh = crate::plan::build_plan(m, dec, a)?;
        let h = fresh.hash();
        if let Some(p) = self.get(h) {
            return Ok(p);
        }
        let p = Arc::new(fresh);
        self.put(h, Arc::clone(&p));
        Ok(p)
    }

    /// Доля попаданий: hits / (hits + misses); 0.0 при пустой статистике.
    /// Hit fraction: hits / (hits + misses); 0.0 when no statistics were collected.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: деление защищено проверкой нулевого знаменателя.
    /// No errors: the division is guarded by a zero-denominator check.
    pub fn hit_rate(&self) -> f64 {
        let hits = self.hits.get();
        let misses = self.misses.get();
        let total = hits.saturating_add(misses);
        if total == 0 {
            return 0.0;
        }
        hits as f64 / total as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::{Scope, Step};
    use ogcs_core::SmallVec;

    fn empty_deps() -> SmallVec<u32, 4> {
        SmallVec::new()
    }

    fn fixture_plan() -> Plan {
        Plan {
            steps: vec![Step::Verify { scope: Scope::All }],
            deps: vec![empty_deps()],
            waves: vec![vec![0]],
        }
    }

    #[test]
    fn empty_cache_has_zero_hit_rate() {
        let c = PlanCache::default();
        assert_eq!(c.hit_rate(), 0.0);
        assert!(c.get(1).is_none());
    }

    #[test]
    fn miss_is_counted() {
        let c = PlanCache::default();
        assert!(c.get(42).is_none());
        assert_eq!(c.hit_rate(), 0.0);
    }

    #[test]
    fn put_then_get_returns_same_arc() {
        let mut c = PlanCache::default();
        let p = Arc::new(fixture_plan());
        let h = p.hash();
        c.put(h, Arc::clone(&p));
        let got = c.get(h).unwrap();
        assert!(Arc::ptr_eq(&got, &p));
        assert_eq!(c.hit_rate(), 1.0);
    }

    #[test]
    fn hit_rate_mixes_hits_and_misses() {
        let mut c = PlanCache::default();
        let p = Arc::new(fixture_plan());
        let h = p.hash();
        c.put(h, p);
        assert!(c.get(h).is_some());
        assert!(c.get(h.saturating_add(1)).is_none());
        assert!((c.hit_rate() - 0.5).abs() <= f64::from(1e-12));
    }

    #[test]
    fn put_replaces_previous_plan() {
        let mut c = PlanCache::default();
        let a = Arc::new(fixture_plan());
        let mut other = fixture_plan();
        other.steps.push(Step::Verify {
            scope: Scope::Block(1),
        });
        other.deps.push(empty_deps());
        let b = Arc::new(other);
        c.put(7, a);
        c.put(7, Arc::clone(&b));
        let got = c.get(7).unwrap();
        assert!(Arc::ptr_eq(&got, &b));
    }

    #[test]
    fn cache_is_keyed_by_structure_not_values() {
        let mut c = PlanCache::default();
        let mut a = fixture_plan();
        let b = fixture_plan();
        a.waves = vec![vec![0], vec![0]];
        let h_a = a.hash();
        let h_b = b.hash();
        assert_eq!(h_a, h_b);
        c.put(h_b, Arc::new(b));
        assert!(c.get(h_a).is_some());
    }

    #[test]
    fn counters_saturate_instead_of_overflowing() {
        let c = PlanCache::default();
        c.hits.set(u64::MAX);
        c.misses.set(u64::MAX);
        assert!(c.get(0).is_none());
        assert!(c.hit_rate().is_finite());
    }
}
