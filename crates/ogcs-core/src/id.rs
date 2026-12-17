// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/id.rs
// Назначение: типизированные идентификаторы с поколениями для арен.
// Purpose   : typed generational identifiers for arenas.
//
// Математика: MATH.md — (идентификаторы, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0.

use core::cmp::Ordering;
use core::fmt;
use core::hash::{Hash, Hasher};
use core::marker::PhantomData;

/// Первое поколение слота; 0 зарезервирован под невалидный ID.
/// First slot generation; 0 is reserved for the invalid ID.
pub(crate) const FIRST_GENERATION: u32 = 1;

/// Невалидное поколение: никогда не выдаётся ареной.
/// Invalid generation: never issued by an arena.
pub(crate) const INVALID_GENERATION: u32 = 0;

/// Индекс-страж невалидного ID: ни один слот его не занимает.
/// Sentinel index of the invalid ID: no slot ever occupies it.
pub(crate) const INVALID_INDEX: u32 = u32::MAX;

/// Последнее поколение: после него слот не переиспользуется.
/// Last generation: the slot is not reused afterwards.
pub(crate) const LAST_GENERATION: u32 = u32::MAX;

/// Метка типа «сущность». / Type tag for an entity.
#[derive(Debug, Clone, Copy)]
pub struct EntityTag;
/// Метка типа «ограничение». / Type tag for a constraint.
#[derive(Debug, Clone, Copy)]
pub struct ConstraintTag;
/// Метка типа «переменная решателя». / Type tag for a solver variable.
#[derive(Debug, Clone, Copy)]
pub struct VarTag;
/// Метка типа «параметр модели». / Type tag for a model parameter.
#[derive(Debug, Clone, Copy)]
pub struct ParamTag;
/// Метка типа «тело сборки». / Type tag for an assembly body.
#[derive(Debug, Clone, Copy)]
pub struct BodyTag;

/// Идентификатор с поколением: индекс слота плюс версия занятости.
/// Generational identifier: slot index plus occupancy version.
///
/// # Детерминизм / Determinism
/// Порядок — по индексу, затем по поколению; хеш согласован с равенством.
/// Ordering is by index then generation; the hash is consistent with equality.
///
/// # Единицы / Units
/// Безразмерные целые. / Dimensionless integers.
///
/// # Ошибки / Errors
/// Устаревший ID не паникует: арена возвращает `None`/`false`.
/// A stale ID never panics: the arena returns `None`/`false`.
pub struct Id<T> {
    /// Индекс слота арены. / Arena slot index.
    idx: u32,
    /// Поколение слота. / Slot generation.
    gen: u32,
    /// Метка типа (фантом). / Type tag (phantom).
    _t: PhantomData<T>,
}

impl<T> Id<T> {
    /// Индекс слота как `usize` (расширение u32 без потерь).
    /// Slot index as `usize` (lossless widening from u32).
    #[inline]
    pub fn index(self) -> usize {
        self.idx as usize
    }

    /// Поколение слота. / Slot generation.
    #[inline]
    pub fn generation(self) -> u32 {
        self.gen
    }

    /// Сборка из сырых частей — только внутри крейта (арена).
    /// Builds from raw parts — crate-internal only (arena).
    #[inline]
    pub(crate) const fn from_raw(idx: u32, gen: u32) -> Self {
        Self {
            idx,
            gen,
            _t: PhantomData,
        }
    }

    /// Индекс слота как `u32` — только внутри крейта.
    /// Slot index as `u32` — crate-internal only.
    #[inline]
    pub(crate) const fn raw_index(self) -> u32 {
        self.idx
    }

    /// Упаковка идентификатора в `u64` для внешних границ (FFI/WASM/Python).
    /// Packs the identifier into a `u64` for external boundaries (FFI/WASM/Python).
    ///
    /// # Математика / Math
    /// Старшие 32 бита — поколение, младшие 32 — индекс слота.
    /// High 32 bits hold the generation, low 32 bits hold the slot index.
    ///
    /// # Единицы / Units
    /// Безразмерное целое. / A dimensionless integer.
    #[inline]
    pub fn to_u64(self) -> u64 {
        (u64::from(self.gen) << 32) | u64::from(self.idx)
    }

    /// Распаковка идентификатора из `u64` (обратна `to_u64`).
    /// Unpacks the identifier from a `u64` (inverse of `to_u64`).
    ///
    /// # Математика / Math
    /// Старшие 32 бита — поколение, младшие 32 — индекс слота.
    /// High 32 bits hold the generation, low 32 bits hold the slot index.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: для невалидного кода арена просто не найдёт слот.
    /// No errors: for an invalid code the arena simply will not find the slot.
    #[inline]
    pub fn from_u64(bits: u64) -> Self {
        Self::from_raw(bits as u32, (bits >> 32) as u32)
    }
}

impl<T> Clone for Id<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for Id<T> {}

impl<T> Default for Id<T> {
    /// Невалидный ID (`generation() == 0`). / The invalid ID (`generation() == 0`).
    fn default() -> Self {
        Self::from_raw(INVALID_INDEX, INVALID_GENERATION)
    }
}

impl<T> PartialEq for Id<T> {
    fn eq(&self, other: &Self) -> bool {
        self.idx == other.idx && self.gen == other.gen
    }
}

impl<T> Eq for Id<T> {}

impl<T> PartialOrd for Id<T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T> Ord for Id<T> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.idx.cmp(&other.idx).then(self.gen.cmp(&other.gen))
    }
}

impl<T> Hash for Id<T> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.idx.hash(state);
        self.gen.hash(state);
    }
}

impl<T> fmt::Debug for Id<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let ty = core::any::type_name::<T>();
        let idx = self.idx;
        let gen = self.gen;
        write!(f, "Id<{ty}>(idx={idx}, gen={gen})")
    }
}

/// Идентификатор сущности. / Entity identifier.
pub type EntityId = Id<EntityTag>;
/// Идентификатор ограничения. / Constraint identifier.
pub type ConstraintId = Id<ConstraintTag>;
/// Идентификатор переменной решателя. / Solver variable identifier.
pub type VarId = Id<VarTag>;
/// Идентификатор параметра модели. / Model parameter identifier.
pub type ParamId = Id<ParamTag>;
/// Идентификатор тела сборки. / Assembly body identifier.
pub type BodyId = Id<BodyTag>;
/// Метка типа «эскиз». / Type tag for a sketch.
#[derive(Debug, Clone, Copy)]
pub struct SketchTag;
/// Идентификатор эскиза. / Sketch identifier.
pub type SketchId = Id<SketchTag>;

#[cfg(test)]
mod tests {
    use super::{BodyId, ConstraintId, EntityId, Id, ParamId, VarId};
    use crate::determinism::DetMap;
    use alloc::format;

    #[test]
    fn id_index_and_generation_roundtrip() {
        let id = EntityId::from_raw(7, 3);
        assert_eq!(id.index(), 7);
        assert_eq!(id.generation(), 3);
        assert_eq!(id.raw_index(), 7);
    }

    #[test]
    fn id_equality_compares_index_and_generation() {
        let a = EntityId::from_raw(1, 1);
        let b = EntityId::from_raw(1, 1);
        let c = EntityId::from_raw(1, 2);
        assert_eq!(a, b);
        assert_ne!(a, c);
    }

    #[test]
    fn id_order_is_index_then_generation() {
        let a = EntityId::from_raw(1, 9);
        let b = EntityId::from_raw(2, 0);
        let c = EntityId::from_raw(2, 1);
        assert!(a < b);
        assert!(b < c);
    }

    #[test]
    fn id_works_as_det_map_key() {
        let mut m: DetMap<EntityId, u32> = DetMap::new();
        let k1 = EntityId::from_raw(5, 1);
        let k2 = EntityId::from_raw(2, 1);
        assert!(m.insert(k1, 50).is_none());
        assert!(m.insert(k2, 20).is_none());
        assert_eq!(m.get(&k1), Some(&50));
        let first = m.keys().next().copied();
        assert_eq!(first, Some(k2));
    }

    #[test]
    fn id_debug_contains_index_and_generation() {
        let id = EntityId::from_raw(11, 4);
        let s = format!("{id:?}");
        assert!(s.contains("idx=11"));
        assert!(s.contains("gen=4"));
    }

    #[test]
    fn id_aliases_are_independent_types() {
        let e = EntityId::from_raw(0, 1);
        let c = ConstraintId::from_raw(0, 1);
        let v = VarId::from_raw(0, 1);
        let p = ParamId::from_raw(0, 1);
        let b = BodyId::from_raw(0, 1);
        assert_eq!(e.index(), c.index());
        assert_eq!(v.generation(), p.generation());
        assert_eq!(b.index(), 0);
    }

    #[test]
    fn id_is_copy_and_send_sync() {
        fn assert_send_sync<T: Send + Sync + Copy>() {}
        assert_send_sync::<EntityId>();
        let a = EntityId::from_raw(3, 1);
        let b = a;
        assert_eq!(a, b);
    }

    #[test]
    fn id_generic_over_custom_tag() {
        struct CustomTag;
        let id: Id<CustomTag> = Id::from_raw(2, 5);
        assert_eq!(id.index(), 2);
        assert_eq!(id.generation(), 5);
    }

    #[test]
    fn id_u64_roundtrip_preserves_index_and_generation() {
        let id = EntityId::from_raw(7, 3);
        let bits = id.to_u64();
        assert_eq!(EntityId::from_u64(bits), id);
        assert_eq!(EntityId::from_u64(bits).index(), 7);
        assert_eq!(EntityId::from_u64(bits).generation(), 3);
        let invalid = EntityId::default();
        assert_eq!(EntityId::from_u64(invalid.to_u64()), invalid);
    }
}
