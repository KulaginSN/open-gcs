// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/param_layout.rs
// Назначение: раскладка параметров сущностей в глобальном векторе x.
// Purpose   : the layout of entity parameters in the global vector x.
//
// Математика: MATH.md §2 (число параметров сущности), §12.11 (порядок переменных)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::entity::Entity;
use core::ops::Range;
use ogcs_core::{Arena, EntityId, VarId, VarTag};

/// Раскладка параметров: смещения, количества и суммарное число переменных.
/// Parameter layout: offsets, counts and the total number of variables.
///
/// # Математика / Math
/// `MATH.md` §2: каждая сущность занимает `param_count` подряд идущих координат
/// глобального вектора `x`; порядок — по возрастанию индекса `EntityId`.
/// `MATH.md` §2: each entity occupies `param_count` consecutive coordinates of
/// the global vector `x`; the order follows ascending `EntityId` index.
///
/// # Детерминизм / Determinism
/// Сортировка стабильная по индексу сущности; `VarId` выпускаются ареной ядра
/// в порядке обхода, поэтому раскладка воспроизводима побитово.
/// The sort is stable by entity index; `VarId`s are minted by the core arena in
/// traversal order, so the layout is bitwise reproducible.
///
/// # Единицы / Units
/// Индексы и счётчики безразмерные. / Indices and counters are dimensionless.
///
/// # Отклонение / Deviation
/// Контракт перечисляет три приватных поля; добавлено приватное `var_ids`, так как
/// у `ogcs_core::Id` нет публичного конструктора. Публичный API не изменён.
/// The contract lists three private fields; a private `var_ids` is added because
/// `ogcs_core::Id` has no public constructor. The public API is unchanged.
///
/// # Ошибки / Errors
/// Паник нет: неизвестная сущность даёт пустой диапазон и часовой `VarId`.
/// No panics: an unknown entity yields an empty range and a sentinel `VarId`.
#[derive(Clone, Debug, Default)]
pub struct ParamLayout {
    /// Смещения параметров по индексу сущности.
    /// Parameter offsets by entity index.
    offsets: Vec<u32>,
    /// Число параметров по индексу сущности.
    /// Parameter counts by entity index.
    counts: Vec<u16>,
    /// Суммарное число переменных. / The total number of variables.
    total: usize,
    /// Выпущенные идентификаторы переменных и часовой в конце.
    /// Minted variable identifiers with a trailing sentinel.
    var_ids: Vec<VarId>,
    /// Сущности с ненулевым числом параметров по возрастанию индекса.
    /// Entities with a non-zero parameter count in ascending index order.
    entity_ids: Vec<EntityId>,
}

impl ParamLayout {
    /// Строит раскладку по итератору сущностей.
    /// Builds the layout from an iterator of entities.
    ///
    /// # Сложность / Complexity
    /// O(n log n) сортировка плюс O(total) выпуск идентификаторов; выполняется
    /// один раз на структуру, вне горячего цикла.
    /// O(n log n) sorting plus O(total) identifier minting; runs once per
    /// structure, outside the hot loop.
    ///
    /// # Детерминизм / Determinism
    /// Стабильная сортировка по индексу `EntityId`; при дубликате индекса
    /// сохраняется порядок входа.
    /// Stable sort by `EntityId` index; duplicates keep the input order.
    ///
    /// # Единицы / Units
    /// Индексы безразмерные. / Indices are dimensionless.
    ///
    /// # Вырождения / Degeneracies
    /// Пустой итератор → нулевая раскладка; `param_count > u16::MAX` насыщается.
    /// An empty iterator yields a zero layout; `param_count > u16::MAX` saturates.
    pub fn build<'a>(entities: impl Iterator<Item = (EntityId, &'a dyn Entity)>) -> Self {
        let mut items: Vec<(EntityId, usize)> = Vec::new();
        for (id, e) in entities {
            items.push((id, e.param_count()));
        }
        Self::from_counts(items.into_iter())
    }

    /// Строит раскладку по парам «сущность — число параметров».
    /// Builds the layout from entity/parameter-count pairs.
    ///
    /// Источник — метаданные снимка (`id → vars`) без объектов сущностей.
    /// The source is snapshot metadata (`id → vars`) without entity objects.
    ///
    /// # Детерминизм / Determinism
    /// Стабильная сортировка по индексу `EntityId`, как в `build`.
    /// Stable sort by `EntityId` index, as in `build`.
    ///
    /// # Вырождения / Degeneracies
    /// Идентификаторы переменных выпускаются локальной ареной и не совпадают с
    /// `VarId` модели; для работы с реальными переменными используйте
    /// [`ParamLayout::from_var_ids`].
    /// Variable identifiers are minted by a local arena and do not match the
    /// model's `VarId`s; use [`ParamLayout::from_var_ids`] for real variables.
    pub fn from_counts(items: impl Iterator<Item = (EntityId, usize)>) -> Self {
        let mut items: Vec<(EntityId, usize)> = items.collect();
        items.sort_by(|a, b| a.0.index().cmp(&b.0.index()));

        let slots = items
            .last()
            .map(|x| x.0.index().saturating_add(1))
            .unwrap_or(0);
        let mut counts = vec![0u16; slots];
        for &(id, cnt) in &items {
            if let Some(slot) = counts.get_mut(id.index()) {
                *slot = u16::try_from(cnt).unwrap_or(u16::MAX);
            }
        }
        let mut offsets: Vec<u32> = Vec::with_capacity(slots.saturating_add(1));
        let mut total = 0usize;
        offsets.push(0u32);
        for &c in &counts {
            total = total.saturating_add(c as usize);
            offsets.push(u32::try_from(total).unwrap_or(u32::MAX));
        }

        // Идентификаторы выпускаются ареной: публичного конструктора Id нет.
        // Identifiers are minted by an arena: there is no public Id constructor.
        let mut arena = Arena::<VarTag>::new();
        let mut var_ids: Vec<VarId> = Vec::with_capacity(total);
        for _ in 0..total {
            var_ids.push(arena.insert(VarTag));
        }

        // Список сущностей раскладки: реальные идентификаторы входа с ненулевым
        // числом параметров, по возрастанию индекса.
        // The layout's entity list: the input identifiers with a non-zero parameter
        // count, in ascending index order.
        let mut entity_ids: Vec<EntityId> = Vec::new();
        entity_ids.reserve(items.len());
        for (id, cnt) in items {
            if cnt > 0 && entity_ids.last().map(|&x| x.index()) != Some(id.index()) {
                entity_ids.push(id);
            }
        }

        Self {
            offsets,
            counts,
            total,
            var_ids,
            entity_ids,
        }
    }

    /// Строит раскладку по реальным идентификаторам переменных модели.
    /// Builds the layout from the model's real variable identifiers.
    ///
    /// `var_of`/`var_at` возвращают переданные `VarId`, поэтому
    /// `index_of(layout.var_of(e, i))` согласован с моделью и с `values_in_layout`.
    /// `var_of`/`var_at` return the given `VarId`s, so `index_of(layout.var_of(e, i))`
    /// is consistent with the model and with `values_in_layout`.
    ///
    /// # Детерминизм / Determinism
    /// Стабильная сортировка по индексу `EntityId`; порядок переменных внутри
    /// сущности сохраняется. / Stable sort by `EntityId` index; the variable order
    /// within an entity is preserved.
    pub fn from_var_ids<'a>(
        items: impl Iterator<Item = (EntityId, &'a [VarId])>,
    ) -> Self {
        let mut items: Vec<(EntityId, &'a [VarId])> = items.collect();
        items.sort_by(|a, b| a.0.index().cmp(&b.0.index()));

        let slots = items
            .last()
            .map(|x| x.0.index().saturating_add(1))
            .unwrap_or(0);
        let mut counts = vec![0u16; slots];
        for &(id, vars) in &items {
            if let Some(slot) = counts.get_mut(id.index()) {
                *slot = u16::try_from(vars.len()).unwrap_or(u16::MAX);
            }
        }
        let mut offsets: Vec<u32> = Vec::with_capacity(slots.saturating_add(1));
        let mut total = 0usize;
        offsets.push(0u32);
        for &c in &counts {
            total = total.saturating_add(c as usize);
            offsets.push(u32::try_from(total).unwrap_or(u32::MAX));
        }

        let mut var_ids: Vec<VarId> = Vec::with_capacity(total);
        let mut entity_ids: Vec<EntityId> = Vec::with_capacity(items.len());
        for (id, vars) in items {
            if !vars.is_empty() {
                entity_ids.push(id);
                var_ids.extend_from_slice(vars);
            }
        }

        Self {
            offsets,
            counts,
            total,
            var_ids,
            entity_ids,
        }
    }

    /// Диапазон координат сущности в глобальном векторе.
    /// The entity's coordinate range in the global vector.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестная сущность → пустой диапазон `0..0`.
    /// An unknown entity yields the empty range `0..0`.
    pub fn range(&self, e: EntityId) -> Range<usize> {
        let idx = e.index();
        let count = self.counts.get(idx).copied().unwrap_or(0) as usize;
        if count == 0 {
            return 0..0;
        }
        let start = self.offsets.get(idx).copied().unwrap_or(0) as usize;
        start..start.saturating_add(count)
    }

    /// Диапазон координат сущности в глобальном векторе (имя контракта `VarLayout`).
    /// The entity's coordinate range in the global vector (the `VarLayout` name).
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn entity_range(&self, e: EntityId) -> Range<usize> {
        self.range(e)
    }

    /// Сущности раскладки с ненулевым числом параметров по возрастанию индекса.
    /// The layout's entities with a non-zero parameter count in ascending index order.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn entities(&self) -> &[EntityId] {
        self.entity_ids.as_slice()
    }

    /// Идентификатор переменной для локальной координаты сущности.
    /// The variable identifier for an entity's local coordinate.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    ///
    /// # Вырождения / Degeneracies
    /// Выход за границы → часовой `VarId` (последний выпущенный).
    /// Out of range yields the sentinel `VarId` (the last minted one).
    pub fn var_of(&self, e: EntityId, local: usize) -> VarId {
        let sentinel = VarId::default();
        let idx = e.index();
        let count = self.counts.get(idx).copied().unwrap_or(0) as usize;
        if local >= count {
            return sentinel;
        }
        let start = self.offsets.get(idx).copied().unwrap_or(0) as usize;
        self.var_ids
            .get(start.saturating_add(local))
            .copied()
            .unwrap_or(sentinel)
    }

    /// Суммарное число переменных. / The total number of variables.
    pub fn total_vars(&self) -> usize {
        self.total
    }

    /// Глобальная позиция переменной в векторе `x`.
    /// The global position of a variable in the vector `x`.
    ///
    /// # Сложность / Complexity
    /// O(n) по числу переменных раскладки (линейный поиск по выпущенным id).
    /// O(n) in the number of layout variables (linear scan over minted ids).
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестная переменная (в том числе часовой `VarId`) → `usize::MAX`,
    /// чтобы вызывающий мог отличать отсутствие от позиции `0`.
    /// An unknown variable (including the sentinel `VarId`) yields `usize::MAX`, so the
    /// caller can tell absence apart from position `0`.
    pub fn index_of(&self, v: VarId) -> usize {
        match self.var_ids.iter().position(|&x| x == v) {
            Some(i) if i < self.total => i,
            _ => usize::MAX,
        }
    }

    /// Идентификатор переменной по глобальной позиции в векторе `x`.
    /// The variable identifier at a global position in the vector `x`.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    ///
    /// # Вырождения / Degeneracies
    /// Позиция вне `0..total_vars()` → часовой `VarId`, как в `var_of`.
    /// A position outside `0..total_vars()` yields the sentinel, as in `var_of`.
    pub fn var_at(&self, global: usize) -> VarId {
        let sentinel = VarId::default();
        if global >= self.total {
            return sentinel;
        }
        self.var_ids.get(global).copied().unwrap_or(sentinel)
    }
}

#[cfg(test)]
mod tests {
    use super::ParamLayout;
    use crate::d2::circle::Circle2;
    use crate::d2::point::Point2;
    use crate::entity::Entity;
    use ogcs_core::{Arena, EntityId, EntityTag};

    fn ids(n: usize) -> Vec<EntityId> {
        let mut arena = Arena::<EntityTag>::new();
        let mut out = Vec::new();
        for _ in 0..n {
            out.push(arena.insert(EntityTag));
        }
        out
    }

    #[test]
    fn layout_of_empty_iterator_is_zero() {
        let l = ParamLayout::build(core::iter::empty());
        assert_eq!(l.total_vars(), 0);
    }

    #[test]
    fn layout_offsets_follow_entity_index_order() {
        let id = ids(2);
        let entities: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2), (id[1], &Circle2)];
        let l = ParamLayout::build(entities.into_iter());
        assert_eq!(l.total_vars(), 5);
        assert_eq!(l.range(id[0]), 0..2);
        assert_eq!(l.range(id[1]), 2..5);
    }

    #[test]
    fn layout_is_independent_of_input_order() {
        let id = ids(2);
        let a: Vec<(EntityId, &dyn Entity)> = vec![(id[1], &Circle2), (id[0], &Point2)];
        let b: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2), (id[1], &Circle2)];
        let la = ParamLayout::build(a.into_iter());
        let lb = ParamLayout::build(b.into_iter());
        assert_eq!(la.range(id[0]), lb.range(id[0]));
        assert_eq!(la.total_vars(), lb.total_vars());
    }

    #[test]
    fn layout_var_of_is_stable_across_calls() {
        let id = ids(1);
        let entities: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2)];
        let l = ParamLayout::build(entities.into_iter());
        assert_eq!(l.var_of(id[0], 0), l.var_of(id[0], 0));
        assert_ne!(l.var_of(id[0], 0), l.var_of(id[0], 1));
    }

    #[test]
    fn layout_var_of_out_of_range_returns_sentinel() {
        let id = ids(1);
        let entities: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2)];
        let l = ParamLayout::build(entities.into_iter());
        assert_eq!(l.var_of(id[0], 9), l.var_of(id[0], 10));
    }

    #[test]
    fn layout_unknown_entity_has_empty_range() {
        let id = ids(3);
        let entities: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2)];
        let l = ParamLayout::build(entities.into_iter());
        assert_eq!(l.range(id[2]), 0..0);
    }

    #[test]
    fn layout_index_of_matches_global_positions() {
        let id = ids(2);
        let entities: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2), (id[1], &Circle2)];
        let l = ParamLayout::build(entities.into_iter());
        assert_eq!(l.total_vars(), 5);
        assert_eq!(l.index_of(l.var_of(id[0], 0)), 0);
        assert_eq!(l.index_of(l.var_of(id[0], 1)), 1);
        assert_eq!(l.index_of(l.var_of(id[1], 2)), 4);
    }

    #[test]
    fn layout_index_of_unknown_var_is_max() {
        let id = ids(2);
        let entities: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2)];
        let l = ParamLayout::build(entities.into_iter());
        let sentinel = l.var_of(id[1], 0);
        assert_eq!(l.index_of(sentinel), usize::MAX);
    }

    #[test]
    fn layout_sparse_indices_keep_zero_counts() {        let id = ids(3);
        let entities: Vec<(EntityId, &dyn Entity)> = vec![(id[0], &Point2), (id[2], &Circle2)];
        let l = ParamLayout::build(entities.into_iter());
        assert_eq!(l.total_vars(), 5);
        assert_eq!(l.range(id[1]), 0..0);
        assert_eq!(l.range(id[2]), 2..5);
    }
}
