// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/cache.rs
// Назначение: кэш декомпозиции по хешу структуры компонент, локальная инвалидация.
// Purpose   : decomposition cache keyed by component structure hash, local invalidation.
//
// Математика: MATH.md §13 (структура графа), §19 (инкрементальность); ARCHITECTURE.md §9
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Ключ компоненты — FNV-1a по структуре (арность, невязки, DOF, driven, подсказки,
// локальные индексы) и базовому индексу переменных; значения невлиятельны.
// The component key is FNV-1a over the structure (arity, residuals, DOF, driven,
// hints, local indices) and the base variable index; values do not matter.

use std::sync::Arc;

use ogcs_core::{DetMap, Result};
use ogcs_geometry::ParamLayout;
use ogcs_model::{ChangeSet, Model};

use crate::structural::{self, empty_decomposition, Decomposition, Incidence};
use crate::subsystem::{at, ref_at};

/// Начальное значение FNV-1a (стандарт алгоритма). / FNV-1a offset basis (algorithm standard).
const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
/// Множитель FNV-1a (стандарт алгоритма). / FNV-1a prime (algorithm standard).
const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;
/// Метка сводного (не компонентного) ключа. / Tag of a merged (non-component) key.
const WHOLE_TAG: u64 = 0x8000_0000_0000_0000;

/// Кэш декомпозиции: компонентные и сводные записи в одной детерминированной карте.
/// Decomposition cache: component and merged entries in one deterministic map.
///
/// # Математика / Math
/// `MATH.md` §13, ARCHITECTURE.md §9: ключ — хеш структуры, не значений.
/// `MATH.md` §13, ARCHITECTURE.md §9: the key hashes structure, not values.
///
/// # Единицы / Units
/// Безразмерные хеши. / Dimensionless hashes.
///
/// # Ошибки / Errors
/// `InvalidModel` — рассогласование модели при пересчёте.
/// `InvalidModel` — model inconsistency during recomputation.
pub struct DecompositionCache {
    /// Компонентные (без метки) и сводные (с `WHOLE_TAG`) записи.
    /// Component entries (untagged) and merged entries (with `WHOLE_TAG`).
    pub by_component: DetMap<u64, Arc<Decomposition>>,
}

impl Default for DecompositionCache {
    /// Пустой кэш. / Empty cache.
    fn default() -> Self {
        Self {
            by_component: DetMap::new(),
        }
    }
}

impl DecompositionCache {
    /// Обновить декомпозицию по набору изменений, переиспользуя компоненты.
    /// Update the decomposition from a change set, reusing components.
    ///
    /// # Математика / Math
    /// ARCHITECTURE.md §9: при пустом `change_set` результат берётся из кэша;
    /// изменённые компоненты пересчитываются, остальные — по хешу структуры.
    /// ARCHITECTURE.md §9: an empty `change_set` returns the cached result;
    /// changed components are recomputed, the rest are reused by structure hash.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — висячие ссылки модели. / `InvalidModel` — dangling model refs.
    ///
    /// # Сложность / Complexity
    /// O(V+E) на построение инцидентности плюс пересчёт только новых компонент.
    /// O(V+E) for incidence plus recomputation of new components only.
    pub fn update(
        &mut self,
        cs: &ChangeSet,
        m: &Model,
        l: &ParamLayout,
    ) -> Result<Arc<Decomposition>> {
        let (inc, comps) = structural::model_components(m, l)?;
        let mut keys: Vec<u64> = Vec::with_capacity(comps.len());
        for ents in &comps {
            keys.push(component_hash(&inc, l, ents)? & !WHOLE_TAG);
        }
        let whole = whole_key(&keys);
        if cs.is_empty() {
            if let Some(d) = self.by_component.get(&whole) {
                return Ok(Arc::clone(d));
            }
        }

        let mut parts: Vec<Arc<Decomposition>> = Vec::with_capacity(comps.len());
        for (ents, &k) in comps.iter().zip(keys.iter()) {
            match self.by_component.get(&k) {
                Some(d) => parts.push(Arc::clone(d)),
                None => {
                    let d = Arc::new(structural::decompose_component(&inc, l, ents)?);
                    self.by_component.insert(k, Arc::clone(&d));
                    parts.push(d);
                }
            }
        }
        let mut merged = empty_decomposition();
        for d in &parts {
            structural::merge_into(&mut merged, d);
        }
        let arc = Arc::new(merged);
        self.by_component.insert(whole, Arc::clone(&arc));
        Ok(arc)
    }

    /// Инвалидировать компоненту и все сводные записи.
    /// Invalidate a component and all merged entries.
    ///
    /// # Математика / Math
    /// ARCHITECTURE.md §9: локальная инвалидация; сводные записи консервативно
    /// сбрасываются, так как карта не хранит их состав.
    /// ARCHITECTURE.md §9: local invalidation; merged entries are conservatively
    /// dropped because the map does not store their composition.
    pub fn invalidate_component(&mut self, hash: u64) {
        let k = hash & !WHOLE_TAG;
        self.by_component.remove(&k);
        let mut wholes: Vec<u64> = Vec::new();
        for (&key, _) in self.by_component.iter() {
            if key & WHOLE_TAG != 0 {
                wholes.push(key);
            }
        }
        for w in wholes {
            self.by_component.remove(&w);
        }
    }
}

/// Смешивание одного слова в FNV-1a. / Mixing one word into FNV-1a.
fn mix(mut h: u64, v: u64) -> u64 {
    for b in v.to_le_bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(FNV_PRIME);
    }
    h
}

/// Хеш структуры компоненты. / Structure hash of a component.
fn component_hash(inc: &Incidence, l: &ParamLayout, ents: &[u32]) -> Result<u64> {
    let mut h = FNV_OFFSET;
    h = mix(h, ents.len() as u64);
    let mut base = u64::MAX;
    for &e in ents {
        let vars = ref_at(&inc.ent_vars, e as usize)?;
        h = mix(h, vars.len() as u64);
        if let Some(&v) = vars.first() {
            let idx = l.index_of(v) as u64;
            if idx < base {
                base = idx;
            }
        }
    }
    h = mix(h, base);

    let mut local: DetMap<u32, u32> = DetMap::new();
    for (i, &e) in ents.iter().enumerate() {
        local.insert(e, i as u32);
    }
    let mut count = 0u64;
    for (ci, ce) in inc.con_entities.iter().enumerate() {
        let first = match ce.first() {
            Some(&f) => f,
            None => continue,
        };
        if !local.contains_key(&first) {
            continue;
        }
        count = count.saturating_add(1);
        h = mix(h, at(&inc.kind, ci)? as u64);
        h = mix(h, ce.len() as u64);
        h = mix(h, at(&inc.residual, ci)? as u64);
        h = mix(h, at(&inc.dof, ci)? as u64);
        h = mix(h, u64::from(at(&inc.driven, ci)?));
        h = mix(h, u64::from(ref_at(&inc.hint, ci)?.is_some()));
        for &e in ce {
            let li = match local.get(&e) {
                Some(&v) => v,
                None => return Err(ogcs_core::Error::InvalidModel("decompose: hash entity")),
            };
            h = mix(h, u64::from(li));
        }
        let cv = ref_at(&inc.con_vars, ci)?;
        h = mix(h, cv.len() as u64);
        for &v in cv {
            h = mix(h, l.index_of(v) as u64);
        }
    }
    h = mix(h, count);
    Ok(h)
}

/// Сводный ключ по компонентным ключам. / Merged key from component keys.
fn whole_key(keys: &[u64]) -> u64 {
    let mut h = FNV_OFFSET;
    h = mix(h, keys.len() as u64);
    for &k in keys {
        h = mix(h, k);
    }
    h | WHOLE_TAG
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn invalidate_on_empty_cache_keeps_it_empty() {
        let mut c = DecompositionCache::default();
        c.invalidate_component(42);
        assert_eq!(c.by_component.len(), 0);
    }

    #[test]
    fn whole_key_is_tagged_and_order_sensitive() {
        let a = whole_key(&[1, 2]);
        let b = whole_key(&[2, 1]);
        assert_ne!(a, b);
        assert_ne!(a & WHOLE_TAG, 0);
    }

    #[test]
    fn hash_mix_is_deterministic() {
        assert_eq!(mix(FNV_OFFSET, 7), mix(FNV_OFFSET, 7));
        assert_ne!(mix(FNV_OFFSET, 7), mix(FNV_OFFSET, 8));
    }
}
