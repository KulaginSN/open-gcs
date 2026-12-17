// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/storage/entity_store.rs
// Назначение: арена сущностей с индексами по типу и по эскизу.
// Purpose   : the entity arena with indexes by kind and by sketch.
//
// Математика: MATH.md §13 (структурные индексы, O(1) доступ)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, geometry.

use crate::model::EntityRec;
use ogcs_core::{Arena, DetMap, EntityId, EntityTag, SketchId};
use ogcs_geometry::EntityKind;

/// Хранилище сущностей: арена записей плюс индексы по типу и по эскизу.
/// Entity storage: the record arena plus indexes by kind and by sketch.
///
/// # Детерминизм / Determinism
/// Индексы — `DetMap` со списками в порядке добавления; обход по возрастанию ключа.
/// Indexes are `DetMap`s with insertion-ordered lists; iteration is by ascending key.
#[derive(Debug, Default)]
pub struct EntityStore {
    /// Арена записей сущностей. / The entity-record arena.
    pub records: Arena<EntityRec, EntityTag>,
    /// Индекс по типу сущности. / Index by entity kind.
    by_kind: DetMap<EntityKind, Vec<EntityId>>,
    /// Индекс по эскизу. / Index by sketch.
    by_sketch: DetMap<SketchId, Vec<EntityId>>,
}

impl EntityStore {
    /// Пустое хранилище. / An empty store.
    pub fn new() -> Self {
        Self::default()
    }

    /// Добавляет запись, обновляя индекс по типу; принадлежность эскизу задаётся
    /// отдельно через `attach_to_sketch`.
    /// Adds a record, updating the kind index; sketch membership is set separately
    /// via `attach_to_sketch`.
    pub fn insert(&mut self, rec: EntityRec) -> EntityId {
        let kind = rec.entity.kind();
        let id = self.records.insert(rec);
        self.by_kind.entry(kind).or_default().push(id);
        id
    }

    /// Регистрирует принадлежность сущности эскизу.
    /// Registers an entity's membership in a sketch.
    pub fn attach_to_sketch(&mut self, s: SketchId, e: EntityId) {
        let list = self.by_sketch.entry(s).or_default();
        if !list.contains(&e) {
            list.push(e);
        }
    }

    /// Удаляет запись из арены и всех индексов.
    /// Removes a record from the arena and all indexes.
    pub fn remove(&mut self, e: EntityId) -> bool {
        let Some(rec) = self.records.remove(e) else {
            return false;
        };
        let kind = rec.entity.kind();
        if let Some(list) = self.by_kind.get_mut(&kind) {
            list.retain(|&id| id != e);
        }
        for (_, list) in self.by_sketch.iter_mut() {
            list.retain(|&id| id != e);
        }
        true
    }

    /// Сущности данного типа в порядке добавления.
    /// Entities of the given kind in insertion order.
    pub fn of_kind(&self, k: EntityKind) -> impl Iterator<Item = EntityId> + '_ {
        self.by_kind
            .get(&k)
            .into_iter()
            .flat_map(|v| v.iter().copied())
    }

    /// Сущности эскиза; неизвестный эскиз → пустой срез.
    /// The sketch's entities; an unknown sketch yields an empty slice.
    pub fn in_sketch(&self, s: SketchId) -> &[EntityId] {
        self.by_sketch.get(&s).map(|v| v.as_slice()).unwrap_or(&[])
    }
}

#[cfg(test)]
mod tests {
    use super::EntityStore;
    use crate::model::EntityRec;
    use ogcs_core::{Arena, SketchTag};
    use ogcs_geometry::{BBox, Entity, EntityKind};
    use std::any::Any;

    struct TestPoint;

    impl Entity for TestPoint {
        fn kind(&self) -> EntityKind {
            EntityKind::Point
        }
        fn param_count(&self) -> usize {
            2
        }
        fn dof(&self) -> usize {
            2
        }
        fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
            0
        }
        fn normalize(&self, _p: &mut [f64]) {}
        fn bbox(&self, _p: &[f64]) -> BBox {
            BBox::default()
        }
        fn as_any(&self) -> &dyn Any {
            self
        }
    }

    fn rec() -> EntityRec {
        EntityRec {
            entity: std::sync::Arc::new(TestPoint),
            vars: Vec::new(),
        }
    }

    #[test]
    fn of_kind_lists_inserted_entities() {
        let mut s = EntityStore::new();
        let a = s.insert(rec());
        let b = s.insert(rec());
        let got: Vec<_> = s.of_kind(EntityKind::Point).collect();
        assert_eq!(got, vec![a, b]);
    }

    #[test]
    fn in_sketch_returns_members_and_empty_for_unknown() {
        let mut s = EntityStore::new();
        let mut sa: Arena<SketchTag> = Arena::new();
        let sk = sa.insert(SketchTag);
        let other = sa.insert(SketchTag);
        let a = s.insert(rec());
        s.attach_to_sketch(sk, a);
        assert_eq!(s.in_sketch(sk), &[a]);
        assert!(s.in_sketch(other).is_empty());
    }

    #[test]
    fn remove_scrubs_indexes() {
        let mut s = EntityStore::new();
        let mut sa: Arena<SketchTag> = Arena::new();
        let sk = sa.insert(SketchTag);
        let a = s.insert(rec());
        s.attach_to_sketch(sk, a);
        assert!(s.remove(a));
        assert!(s.in_sketch(sk).is_empty());
        assert_eq!(s.of_kind(EntityKind::Point).count(), 0);
        assert!(!s.remove(a));
    }
}
