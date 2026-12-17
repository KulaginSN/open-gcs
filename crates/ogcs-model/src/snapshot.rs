// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/snapshot.rs
// Назначение: copy-on-write снимок модели для неблокирующего чтения UI и решателя.
// Purpose   : a copy-on-write model snapshot for non-blocking UI and solver reads.
//
// Математика: MATH.md §19 (разделение данных без блокировок) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::model::ModelInner;
use std::sync::Arc;

/// Copy-on-write снимок модели: разделяемый `Arc<ModelInner>`.
/// A copy-on-write model snapshot: a shared `Arc<ModelInner>`.
///
/// `cheap_clone` — O(1) (счётчик ссылок); `make_mut` копирует содержимое только
/// при разделении. Копирование объектов сущностей/ограничений ограничено
/// контрактами трейтов без `Clone` (см. «Допущения» модуля): при разделении
/// переносятся данные решателя и метаданные, арены объектов остаются пустыми.
/// `cheap_clone` is O(1) (refcount); `make_mut` copies the content only when shared.
/// Copying entity/constraint objects is limited by the trait contracts lacking
/// `Clone` (see the module "Assumptions"): on sharing, solver data and metadata are
/// carried over while object arenas stay empty.
#[derive(Debug)]
pub struct Snapshot(Arc<ModelInner>);

impl From<crate::model::Model> for Snapshot {
    /// Переносит модель во владеемый снимок без копирования записей.
    /// Moves a model into an owned snapshot without copying records.
    fn from(model: crate::model::Model) -> Self {
        Self::from_inner(model.into_inner())
    }
}

impl Snapshot {
    /// Строит снимок из внутреннего содержимого (приватный конструктор крейта).
    /// Builds a snapshot from inner content (crate-private constructor).
    pub(crate) fn from_inner(inner: ModelInner) -> Self {
        Self(Arc::new(inner))
    }

    /// Дешёвое клонирование: увеличивает счётчик ссылок, данные не копируются.
    /// Cheap cloning: bumps the refcount, no data is copied.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций содержимого. / O(1), no content allocations.
    pub fn cheap_clone(&self) -> Self {
        Self(Arc::clone(&self.0))
    }

    /// Возвращает изменяемое содержимое, копируя его при разделении.
    /// Returns mutable content, copying it when shared.
    ///
    /// Копия переносит SoA переменных, параметры, эскизы, тела и метаданные
    /// записей; объекты `Box<dyn Entity>`/`Box<dyn Constraint>` не клонируются
    /// (трейты без `Clone`), их арены в копии пусты.
    /// The copy carries the variable SoA, parameters, sketches, bodies and record
    /// metadata; `Box<dyn Entity>`/`Box<dyn Constraint>` objects are not cloned
    /// (traits without `Clone`), their arenas are empty in the copy.
    pub fn make_mut(&mut self) -> &mut ModelInner {
        if Arc::strong_count(&self.0) > 1 || Arc::weak_count(&self.0) > 0 {
            let copy = (*self.0).clone();
            self.0 = Arc::new(copy);
        }
        Arc::make_mut(&mut self.0)
    }

    /// Читает содержимое снимка. / Reads the snapshot content.
    #[inline]
    pub fn get(&self) -> &ModelInner {
        self.0.as_ref()
    }

    /// Модель снимка: дешёвая копия (записи и объекты разделяются через `Arc`).
    /// The snapshot's model: a cheap copy (records and objects are shared via `Arc`).
    pub fn to_model(&self) -> crate::model::Model {
        crate::model::Model::from_inner((*self.0).clone())
    }

    /// Значения переменных снимка. / The snapshot's variable values.
    #[inline]
    pub fn params(&self) -> &[f64] {
        self.0.variables.x()
    }

    /// Раскладка параметров по метаданным снимка (`id → vars`).
    /// The parameter layout from the snapshot metadata (`id → vars`).
    ///
    /// # Сложность / Complexity
    /// O(E log E + Σ переменных), без доступа к объектам сущностей.
    /// O(E log E + Σ variables), without touching entity objects.
    pub fn layout(&self) -> ogcs_geometry::ParamLayout {
        ogcs_geometry::ParamLayout::from_var_ids(
            self.0
                .entities
                .iter()
                .map(|(id, rec)| (id, rec.vars.as_slice())),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::Snapshot;
    use crate::model::ModelInner;

    #[test]
    fn cheap_clone_shares_content() {
        let mut inner = ModelInner::default();
        inner.version = 7;
        let s = Snapshot::from_inner(inner);
        let c = s.cheap_clone();
        assert_eq!(c.get().version, 7);
        assert_eq!(s.get().version, c.get().version);
    }

    #[test]
    fn make_mut_on_unique_does_not_copy_metadata() {
        let mut inner = ModelInner::default();
        inner.version = 1;
        let mut s = Snapshot::from_inner(inner);
        {
            let m = s.make_mut();
            m.version = 2;
        }
        assert_eq!(s.get().version, 2);
    }

    #[test]
    fn make_mut_on_shared_copies_solver_data() {
        let mut inner = ModelInner::default();
        inner.version = 3;
        let v = crate::variable::Variable::default();
        inner.variables.alloc(v);
        let s = Snapshot::from_inner(inner);
        let mut writer = s.cheap_clone();
        {
            let m = writer.make_mut();
            m.version = 4;
            if let Some(slot) = m.variables.x_mut().first_mut() {
                *slot = 9.0;
            }
        }
        // Исходный снимок не затронут. / The original snapshot is untouched.
        assert_eq!(s.get().version, 3);
        assert_eq!(s.get().variables.x().first().copied(), Some(0.0));
        assert_eq!(writer.get().version, 4);
        assert_eq!(writer.get().variables.x().first().copied(), Some(9.0));
    }

    #[test]
    fn get_returns_current_version() {
        let s = Snapshot::from_inner(ModelInner::default());
        assert_eq!(s.get().version, 0);
    }
}
