// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/model.rs
// Назначение: корневая структура модели и записи сущностей/ограничений.
// Purpose   : the root model structure and entity/constraint records.
//
// Математика: MATH.md §13 (целостность ссылок), §1 (единицы значений)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, geometry,
//             constraints, expr.

use std::sync::Arc;

use crate::change_set::ChangeSet;
use crate::events::ModelEvent;
use crate::sketch::Sketch;
use crate::snapshot::Snapshot;
use crate::storage::soa::VarStore;
use crate::variable::{VarStatus, Variable};
use ogcs_constraints::{Constraint, ConstraintKind};
use ogcs_core::{
    Arena, BodyId, BodyTag, ConstraintId, ConstraintTag, EntityId, EntityStatus, EntityTag, Error,
    ParamId, Result, SketchId, SketchTag, VarId,
};
use ogcs_expr::ParamTable;
use ogcs_geometry::{Body, Entity, EntityKind, Frame3};
use ogcs_math::{Transform3, Vec2};

/// Запись сущности: объект геометрии и его переменные в глобальном векторе.
/// An entity record: the geometry object and its variables in the global vector.
///
/// # Детерминизм / Determinism
/// `vars` хранятся в порядке параметров сущности (локальный индекс = позиция).
/// `vars` are kept in entity-parameter order (local index = position).
#[derive(Clone)]
pub struct EntityRec {
    /// Объект сущности. / The entity object.
    pub entity: Arc<dyn Entity>,
    /// Переменные параметров сущности. / The entity's parameter variables.
    pub vars: Vec<VarId>,
}

impl std::fmt::Debug for EntityRec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EntityRec")
            .field("kind", &self.entity.kind())
            .field("vars", &self.vars)
            .finish()
    }
}

/// Запись ограничения: объект ограничения и затронутые сущности.
/// A constraint record: the constraint object and the entities it touches.
#[derive(Clone)]
pub struct ConstraintRec {
    /// Объект ограничения. / The constraint object.
    pub constraint: Arc<dyn Constraint>,
    /// Сущности, которых касается ограничение. / Entities touched by the constraint.
    pub entities: Vec<EntityId>,
}

impl std::fmt::Debug for ConstraintRec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ConstraintRec")
            .field("kind", &self.constraint.kind())
            .field("entities", &self.entities)
            .finish()
    }
}

/// Внутреннее содержимое модели для copy-on-write снимков.
/// The model's inner content for copy-on-write snapshots.
///
/// Состав совпадает с полями `Model`. Трейты `Entity`/`Constraint` не требуют
/// `Clone`, поэтому глубокое копирование объектов невозможно без расширения их
/// контрактов (см. «Запросы» модуля): снимок копирует данные решателя (SoA,
/// параметры, эскизы, тела) и метаданные записей (`id → vars`, `id → entities`),
/// а арены объектов остаются пустыми в разделённом снимке.
/// The composition mirrors `Model`'s fields. The `Entity`/`Constraint` traits do not
/// require `Clone`, so deep-copying objects is impossible without extending their
/// contracts (see the module "Requests"): the snapshot copies solver data (SoA,
/// parameters, sketches, bodies) and record metadata (`id → vars`, `id → entities`),
/// while object arenas stay empty in the shared snapshot.
#[derive(Debug, Default, Clone)]
pub struct ModelInner {
    /// Арена записей сущностей. / Entity-record arena.
    pub entities: Arena<EntityRec, EntityTag>,
    /// Арена записей ограничений. / Constraint-record arena.
    pub constraints: Arena<ConstraintRec, ConstraintTag>,
    /// SoA-хранилище переменных. / SoA variable store.
    pub variables: VarStore,
    /// Таблица параметров выражений. / Expression parameter table.
    pub params: ParamTable,
    /// Арена эскизов. / Sketch arena.
    pub sketches: Arena<Sketch, SketchTag>,
    /// Арена тел. / Body arena.
    pub bodies: Arena<Body, BodyTag>,
    /// Версия модели (монотонно растёт при правках). / Model version (monotonic on edits).
    pub version: u64,
    /// Метаданные сущностей: `id → vars` (для снимков без объектов).
    /// Entity metadata: `id → vars` (for object-free snapshots).
    pub entity_vars: ogcs_core::DetMap<EntityId, Vec<VarId>>,
    /// Метаданные ограничений: `id → entities` (для снимков без объектов).
    /// Constraint metadata: `id → entities` (for object-free snapshots).
    pub constraint_entities: ogcs_core::DetMap<ConstraintId, Vec<EntityId>>,
}

/// Корневая структура модели — единый источник истины.
/// The root model structure — the single source of truth.
///
/// # Детерминизм / Determinism
/// Все арены обходятся по возрастанию индексов слотов; версия растёт монотонно.
/// All arenas are walked in ascending slot order; the version grows monotonically.
#[derive(Debug, Default, Clone)]
pub struct Model {
    /// Арена записей сущностей. / Entity-record arena.
    pub entities: Arena<EntityRec, EntityTag>,
    /// Арена записей ограничений. / Constraint-record arena.
    pub constraints: Arena<ConstraintRec, ConstraintTag>,
    /// SoA-хранилище переменных. / SoA variable store.
    pub variables: VarStore,
    /// Таблица параметров выражений. / Expression parameter table.
    pub params: ParamTable,
    /// Арена эскизов. / Sketch arena.
    pub sketches: Arena<Sketch, SketchTag>,
    /// Арена тел. / Body arena.
    pub bodies: Arena<Body, BodyTag>,
    /// Версия модели. / Model version.
    pub version: u64,
    /// Резервная копия состояния на время явной транзакции.
    /// State backup during an explicit transaction.
    backup: Option<Box<ModelInner>>,
    /// Очередь событий модели для подписчиков.
    /// Queue of model events for subscribers.
    events: Vec<ModelEvent>,
    /// Статусы сущностей после последнего решения.
    /// Entity statuses after the last solve.
    statuses: ogcs_core::DetMap<EntityId, EntityStatus>,
}

impl Model {
    /// Пустая модель версии 0. / An empty model at version 0.
    pub fn new() -> Self {
        Self::default()
    }

    /// Идентификаторы всех сущностей по возрастанию индекса слота.
    /// The identifiers of all entities in ascending slot order.
    ///
    /// # Детерминизм / Determinism
    /// Порядок задан ареной и не зависит от порядка вставки удалённых записей.
    /// The order is defined by the arena and does not depend on removed records.
    ///
    /// # Сложность / Complexity
    /// O(N) по числу сущностей; без аллокаций при ленивом обходе.
    /// O(N) in the number of entities; allocation-free for a lazy walk.
    pub fn entity_ids(&self) -> impl Iterator<Item = EntityId> + '_ {
        self.entities.iter().map(|(id, _)| id)
    }

    /// Идентификаторы всех ограничений по возрастанию индекса слота.
    /// The identifiers of all constraints in ascending slot order.
    ///
    /// # Детерминизм / Determinism
    /// Порядок задан ареной. / The order is defined by the arena.
    ///
    /// # Сложность / Complexity
    /// O(N) по числу ограничений. / O(N) in the number of constraints.
    pub fn constraint_ids(&self) -> impl Iterator<Item = ConstraintId> + '_ {
        self.constraints.iter().map(|(id, _)| id)
    }

    /// Ограничение по идентификатору, если запись жива.
    /// The constraint for an identifier, when the record is alive.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестный или устаревший идентификатор → `None`.
    /// An unknown or stale identifier yields `None`.
    ///
    /// # Сложность / Complexity
    /// O(1). / O(1).
    pub fn constraint(&self, id: ConstraintId) -> Option<&dyn Constraint> {
        self.constraints.get(id).map(|rec| rec.constraint.as_ref())
    }

    /// Переменные параметров сущности в порядке параметров.
    /// The parameter variables of an entity in parameter order.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестный идентификатор → пустой срез.
    /// An unknown identifier yields an empty slice.
    ///
    /// # Сложность / Complexity
    /// O(1). / O(1).
    pub fn vars_of(&self, e: EntityId) -> &[VarId] {
        match self.entities.get(e) {
            Some(rec) => rec.vars.as_slice(),
            None => &[],
        }
    }

    /// Переменные тела: фрейм, затем привязанные сущности в порядке списка.
    /// A body's variables: the frame, then attached entities in list order.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестное тело → пустой вектор. / An unknown body yields an empty vector.
    pub fn vars_of_body(&self, b: ogcs_core::BodyId) -> Vec<VarId> {
        let mut out: Vec<VarId> = Vec::new();
        let Some(body) = self.bodies.get(b) else {
            return out;
        };
        out.extend_from_slice(self.vars_of(body.frame));
        for &e in body.attached.iter() {
            out.extend_from_slice(self.vars_of(e));
        }
        out
    }

    /// Рабочая плоскость, к которой отнесена сущность, если она в эскизе.
    /// The work plane an entity belongs to, when it sits in a sketch.
    ///
    /// # Детерминизм / Determinism
    /// При попадании в несколько эскизов возвращается первый по возрастанию
    /// индекса эскиза. / When several sketches contain the entity, the first one in
    /// ascending sketch index wins.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестная сущность или сущность вне эскизов → `None`.
    /// An unknown entity, or an entity outside sketches, yields `None`.
    ///
    /// # Сложность / Complexity
    /// O(S·E) по числу эскизов и их сущностей. / O(S·E) in sketches and their entities.
    pub fn workplane_of(&self, e: EntityId) -> Option<EntityId> {
        let mut found: Option<EntityId> = None;
        for (_, sketch) in self.sketches.iter() {
            if sketch.entities.contains(&e) {
                found = Some(sketch.plane);
                break;
            }
        }
        found
    }

    /// Сущность по идентификатору, если запись жива.
    /// The entity for an identifier, when the record is alive.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестный или устаревший идентификатор → `None`.
    /// An unknown or stale identifier yields `None`.
    ///
    /// # Сложность / Complexity
    /// O(1). / O(1).
    pub fn entity(&self, id: EntityId) -> Option<&dyn Entity> {
        self.entities.get(id).map(|rec| rec.entity.as_ref())
    }

    /// Текущие значения переменных по индексу слота `VarId`.
    /// The current variable values by `VarId` slot index.
    ///
    /// # Детерминизм / Determinism
    /// Порядок — по индексу слота арены переменных; удалённые слоты остаются.
    /// The order follows the variable arena's slot index; removed slots persist.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn params(&self) -> &[f64] {
        self.variables.x()
    }

    /// Изменяемые значения переменных по индексу слота `VarId`.
    /// Mutable variable values by `VarId` slot index.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn params_mut(&mut self) -> &mut [f64] {
        self.variables.x_mut()
    }

    /// Записывает значения из раскладки обратно в переменные модели.
    /// Writes layout-ordered values back into the model's variables.
    ///
    /// Возвращает число записанных переменных. / Returns the number of variables written.
    pub fn set_values_in_layout(
        &mut self,
        layout: &ogcs_geometry::ParamLayout,
        x: &[f64],
    ) -> usize {
        let n = layout.total_vars().min(x.len());
        let vars = &mut self.variables;
        let mut written = 0usize;
        for i in 0..n {
            let v = layout.var_at(i);
            if !vars.contains(v) {
                continue;
            }
            if let Some(slot) = vars.x_mut().get_mut(v.index()) {
                *slot = x[i];
                written += 1;
            }
        }
        written
    }

    /// Изменяемое ограничение по идентификатору, если запись жива.
    /// The mutable constraint for an identifier, when the record is alive.
    pub fn constraint_mut(&mut self, id: ConstraintId) -> Option<&mut (dyn Constraint + '_)> {
        let rec = self.constraints.get_mut(id)?;
        let c = Arc::get_mut(&mut rec.constraint)?;
        Some(c)
    }

    /// Задаёт размерное значение ограничения (если оно изменяемое).
    /// Sets a constraint's dimension value (when editable).
    pub fn set_constraint_value(&mut self, id: ConstraintId, value: f64) -> Result<()> {
        let Some(rec) = self.constraints.get_mut(id) else {
            return Err(Error::InvalidModel("unknown constraint"));
        };
        let Some(arc) = Arc::get_mut(&mut rec.constraint) else {
            return Err(Error::InvalidModel("constraint shared with a snapshot"));
        };
        arc.set_dimension(value)?;
        self.version = self.version.saturating_add(1);
        Ok(())
    }

    /// Масштабирует линейные размерные значения ограничений в `k` раз.
    /// Scales the constraint length dimensions by `k`.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: размерные значения хранятся во внутренних единицах (мм);
    /// линейные виды (`Distance`, `Radius`, `Diameter`, `ArcLength`,
    /// `CurveLength`) умножаются на `k`, угловые — нет.
    /// `MATH.md` §1: dimensional values are stored in internal units (mm); length
    /// kinds (`Distance`, `Radius`, `Diameter`, `ArcLength`, `CurveLength`) are
    /// multiplied by `k`, angular ones are not.
    ///
    /// # Вырождения / Degeneracies
    /// Неизменяемое, неконечное или единичное `k` — тождество.
    /// A non-finite or unit `k` is the identity.
    ///
    /// # Сложность / Complexity
    /// `O(m)` по числу ограничений. / `O(m)` in the number of constraints.
    pub fn scale_lengths(&mut self, k: f64) {
        if !k.is_finite() || k == 0.0 || k == 1.0 {
            return;
        }
        let ids: Vec<ConstraintId> = self.constraint_ids().collect();
        for id in ids {
            let linear = self.constraints.get(id).is_some_and(|rec| {
                matches!(
                    rec.constraint.kind(),
                    ConstraintKind::Distance
                        | ConstraintKind::Radius
                        | ConstraintKind::Diameter
                        | ConstraintKind::ArcLength
                        | ConstraintKind::CurveLength
                )
            });
            if !linear {
                continue;
            }
            if let Some(value) = self.constraint(id).and_then(|c| c.dimension()) {
                let _ = self.set_constraint_value(id, value * k);
            }
        }
    }

    /// Переставляет записи ограничений в заданном порядке.
    /// Reorders constraint records in the given order.
    ///
    /// # Детерминизм / Determinism
    /// Записи размещаются по возрастанию индексов слотов в порядке `order`,
    /// поэтому последующий обход `constraint_ids()` видит ограничения в `order`.
    /// Records are placed across ascending slots in `order`, so `constraint_ids()`
    /// enumerates the constraints in `order`.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel`, если `order` не является перестановкой живых
    /// идентификаторов (неверная длина, повторы или неизвестный ID).
    /// `InvalidModel` when `order` is not a permutation of live identifiers
    /// (wrong length, duplicates or an unknown ID).
    ///
    /// # Сложность / Complexity
    /// `O(m log m)` из-за проверки повторов. / `O(m log m)` for the duplicate check.
    pub fn reorder_constraints(&mut self, order: &[ConstraintId]) -> Result<()> {
        let slots: Vec<ConstraintId> = self.constraint_ids().collect();
        if slots.len() != order.len() {
            return Err(Error::InvalidModel(
                "model: reorder expects a permutation of constraint ids",
            ));
        }
        let mut sorted: Vec<ConstraintId> = order.to_vec();
        sorted.sort();
        sorted.dedup();
        if sorted.len() != order.len() {
            return Err(Error::InvalidModel(
                "model: reorder expects unique constraint ids",
            ));
        }
        let mut recs: Vec<ConstraintRec> = Vec::with_capacity(order.len());
        for id in order {
            let rec = self
                .constraints
                .get(*id)
                .ok_or(Error::InvalidModel(
                    "model: reorder references an unknown constraint",
                ))?
                .clone();
            recs.push(rec);
        }
        for (slot, rec) in slots.iter().zip(recs) {
            if let Some(dst) = self.constraints.get_mut(*slot) {
                *dst = rec;
            }
        }
        self.version = self.version.saturating_add(1);
        Ok(())
    }

    /// Значения переменных в порядке раскладки `ParamLayout`.
    /// The variable values in `ParamLayout` order.
    ///
    /// # Детерминизм / Determinism
    /// Порядок задан `ParamLayout::var_at`; неизвестные переменные дают `0.0`.
    /// The order is defined by `ParamLayout::var_at`; unknown variables yield `0.0`.
    ///
    /// # Сложность / Complexity
    /// O(n) по числу переменных раскладки, одна аллокация результата.
    /// O(n) in the layout variables, one allocation for the result.
    pub fn values_in_layout(&self, layout: &ogcs_geometry::ParamLayout) -> Vec<f64> {
        let n = layout.total_vars();
        let mut out: Vec<f64> = vec![0.0; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let v = layout.var_at(i);
            if let Some(value) = self.variables.value_of(v) {
                *slot = value;
            }
        }
        out
    }

    /// Характерный масштаб модели по габаритам всех сущностей.
    /// The characteristic model scale from the bounding boxes of all entities.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: `s = diagonal(объединения bbox)`; вырождение → `1.0`
    /// (согласовано с `Tolerances::for_scale`).
    /// `MATH.md` §1: `s = diagonal(union of boxes)`; degeneracy yields `1.0`
    /// (consistent with `Tolerances::for_scale`).
    ///
    /// # Сложность / Complexity
    /// O(Σ параметров сущностей), без рекурсии. / O(Σ entity parameters), no recursion.
    pub fn scale(&self) -> f64 {
        let mut all = ogcs_geometry::BBox::default();
        for (_, rec) in self.entities.iter() {
            let mut p: Vec<f64> = Vec::with_capacity(rec.vars.len());
            for &v in rec.vars.iter() {
                p.push(self.variables.value_of(v).unwrap_or(0.0));
            }
            if p.len() != rec.entity.param_count() {
                continue;
            }
            all.union(&rec.entity.bbox(p.as_slice()));
        }
        let s = all.diagonal();
        if s.is_finite() && s > 0.0 {
            s
        } else {
            1.0
        }
    }

    /// Эскиз, содержащий сущность, если он есть.
    /// The sketch containing the entity, when one exists.
    ///
    /// # Детерминизм / Determinism
    /// При попадании в несколько эскизов возвращается первый по возрастанию
    /// индекса эскиза. / When several sketches contain the entity, the first one in
    /// ascending sketch index wins.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестная сущность или сущность вне эскизов → `None`.
    /// An unknown entity, or an entity outside sketches, yields `None`.
    ///
    /// # Сложность / Complexity
    /// O(S·E) по числу эскизов и их сущностей. / O(S·E) in sketches and their entities.
    pub fn sketch_of(&self, e: EntityId) -> Option<ogcs_core::SketchId> {
        let mut found: Option<ogcs_core::SketchId> = None;
        for (id, sketch) in self.sketches.iter() {
            if sketch.entities.contains(&e) {
                found = Some(id);
                break;
            }
        }
        found
    }

    /// Раскладка параметров по живым сущностям модели.
    /// The parameter layout over the model's live entities.
    ///
    /// # Сложность / Complexity
    /// O(E log E + Σ параметров), вне горячего цикла.
    /// O(E log E + Σ parameters), outside the hot loop.
    pub fn layout(&self) -> ogcs_geometry::ParamLayout {
        ogcs_geometry::ParamLayout::from_var_ids(
            self.entities
                .iter()
                .map(|(id, rec)| (id, rec.vars.as_slice())),
        )
    }

    /// Добавляет сущность, выделяя по свободной переменной на каждый параметр.
    /// Adds an entity, allocating one free variable per parameter.
    ///
    /// `init` — начальные значения параметров; недостающие дополняются нулём,
    /// лишние игнорируются.
    /// `init` holds initial parameter values; missing ones default to zero, extras
    /// are ignored.
    ///
    /// # Ошибки / Errors
    /// Паник нет; при исчерпании ID арены возвращают невалидные идентификаторы.
    /// No panics; on ID exhaustion the arenas return invalid identifiers.
    pub fn add_entity_obj(&mut self, e: Box<dyn Entity>, init: &[f64]) -> EntityId {
        let count = e.param_count();
        let mut vars: Vec<VarId> = Vec::with_capacity(count);
        for i in 0..count {
            let value = init.get(i).copied().unwrap_or(0.0);
            let v = Variable {
                value,
                status: VarStatus::Free,
                scale: 1.0,
                bounds: (1.0, -1.0),
            };
            vars.push(self.variables.alloc(v));
        }
        let id = self.entities.insert(EntityRec {
            entity: Arc::from(e),
            vars,
        });
        self.version = self.version.saturating_add(1);
        id
    }

    /// Добавляет ограничение, запоминая затронутые сущности.
    /// Adds a constraint, recording the entities it touches.
    pub fn add_constraint_obj(&mut self, c: Box<dyn Constraint>) -> ConstraintId {
        let entities = c.entities().to_vec();
        let id = self.constraints.insert(ConstraintRec {
            constraint: Arc::from(c),
            entities,
        });
        self.version = self.version.saturating_add(1);
        id
    }

    /// Удаляет сущность вместе с её переменными и касающимися ограничениями.
    /// Removes an entity together with its variables and touching constraints.
    ///
    /// Каскад сохраняет целостность ссылок: ограничения, ссылающиеся на удаляемую
    /// сущность, тоже удаляются; списки эскизов очищаются от мёртвых ссылок.
    /// The cascade preserves referential integrity: constraints referencing the
    /// removed entity are removed too; sketch lists are scrubbed of dead references.
    ///
    /// # Ошибки / Errors
    /// `Error::DanglingRef`, если ID устарел или не существует.
    /// `Error::DanglingRef` if the ID is stale or does not exist.
    pub fn remove_entity(&mut self, id: EntityId) -> Result<()> {
        let rec = self
            .entities
            .get(id)
            .ok_or(Error::DanglingRef { entity: id })?;
        let vars = rec.vars.clone();
        // Каскад: собираем ограничения, касающиеся сущности (по возрастанию индексов).
        // Cascade: collect constraints touching the entity (ascending index order).
        let mut doomed: Vec<ConstraintId> = Vec::new();
        for (cid, crec) in self.constraints.iter() {
            if crec.entities.contains(&id) {
                doomed.push(cid);
            }
        }
        for cid in &doomed {
            self.constraints.remove(*cid);
        }
        for v in vars {
            self.variables.remove(v);
        }
        self.entities.remove(id);
        // Чистим списки эскизов от удалённых ссылок.
        // Scrub sketch lists of removed references.
        for (_, sketch) in self.sketches.iter_mut() {
            sketch.entities.retain(|&e| e != id);
            sketch.constraints.retain(|&c| !doomed.contains(&c));
        }
        self.version = self.version.saturating_add(1);
        Ok(())
    }

    /// Создаёт copy-on-write снимок модели.
    /// Creates a copy-on-write snapshot of the model.
    ///
    /// Содержимое переносится в `Arc<ModelInner>`; дальнейшие правки модели
    /// выполняются через `Snapshot::make_mut` (копия при разделении). Прямое
    /// клонирование `Box<dyn Entity>` невозможно без `Clone` в контракте трейта
    /// (см. «Запросы» модуля), поэтому снимок строится переносом из `ModelInner`.
    /// The content is moved into an `Arc<ModelInner>`; further model edits go through
    /// `Snapshot::make_mut` (copy on sharing). Direct cloning of `Box<dyn Entity>` is
    /// impossible without `Clone` in the trait contract (see the module "Requests"),
    /// so the snapshot is built by moving from a `ModelInner`.
    pub fn snapshot(&self) -> Snapshot {
        // Записи хранят объекты в `Arc<dyn _>`, поэтому снимок разделяет их
        // дешёвым клонированием записей (объекты не копируются).
        // Records hold objects in `Arc<dyn _>`, so the snapshot shares them by
        // cheaply cloning records (objects are not copied).
        let mut inner = ModelInner {
            entities: self.entities.clone(),
            constraints: self.constraints.clone(),
            variables: self.variables.clone(),
            params: self.params.clone(),
            sketches: self.sketches.clone(),
            bodies: self.bodies.clone(),
            version: self.version,
            entity_vars: ogcs_core::DetMap::new(),
            constraint_entities: ogcs_core::DetMap::new(),
        };
        inner.refresh_metadata();
        Snapshot::from_inner(inner)
    }

    /// Восстанавливает модель из внутреннего представления.
    /// Restores the model from the inner representation.
    pub(crate) fn from_inner(inner: ModelInner) -> Self {
        Self {
            entities: inner.entities,
            constraints: inner.constraints,
            variables: inner.variables,
            params: inner.params,
            sketches: inner.sketches,
            bodies: inner.bodies,
            version: inner.version,
            backup: None,
            events: Vec::new(),
            statuses: ogcs_core::DetMap::new(),
        }
    }

    /// Забирает внутреннее представление с обновлёнными метаданными.
    /// Takes the inner representation with refreshed metadata.
    pub(crate) fn into_inner(self) -> ModelInner {
        let mut inner = ModelInner {
            entities: self.entities,
            constraints: self.constraints,
            variables: self.variables,
            params: self.params,
            sketches: self.sketches,
            bodies: self.bodies,
            version: self.version,
            entity_vars: ogcs_core::DetMap::new(),
            constraint_entities: ogcs_core::DetMap::new(),
        };
        inner.refresh_metadata();
        inner
    }

    /// Снимок внутреннего содержимого для резервной копии транзакции.
    /// A snapshot of the inner content for a transaction backup.
    fn inner_snapshot(&self) -> ModelInner {
        let mut inner = ModelInner {
            entities: self.entities.clone(),
            constraints: self.constraints.clone(),
            variables: self.variables.clone(),
            params: self.params.clone(),
            sketches: self.sketches.clone(),
            bodies: self.bodies.clone(),
            version: self.version,
            entity_vars: ogcs_core::DetMap::new(),
            constraint_entities: ogcs_core::DetMap::new(),
        };
        inner.refresh_metadata();
        inner
    }

    /// Начало явной транзакции: сохраняет резервную копию состояния.
    /// Begins an explicit transaction: saves a backup of the state.
    ///
    /// # Детерминизм / Determinism
    /// Повторный вызов при активной транзакции не меняет сохранённую копию.
    /// A repeated call with an active transaction keeps the saved copy.
    pub fn begin(&mut self) {
        if self.backup.is_none() {
            self.backup = Some(Box::new(self.inner_snapshot()));
        }
    }

    /// Завершение транзакции: фиксирует изменения и освобождает копию.
    /// Ends the transaction: commits the changes and frees the backup.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — активной транзакции нет. / `InvalidModel` — no active transaction.
    pub fn commit(&mut self) -> Result<()> {
        if self.backup.take().is_none() {
            return Err(Error::InvalidModel("model: no active transaction"));
        }
        Ok(())
    }

    /// Откат транзакции: восстанавливает состояние из резервной копии.
    /// Rolls the transaction back: restores the state from the backup.
    ///
    /// # Детерминизм / Determinism
    /// Очередь событий и статусы сущностей сохраняются.
    /// The event queue and entity statuses are preserved.
    pub fn rollback(&mut self) {
        let Some(inner) = self.backup.take() else {
            return;
        };
        let events = std::mem::take(&mut self.events);
        let statuses = std::mem::take(&mut self.statuses);
        *self = Self::from_inner(*inner);
        self.events = events;
        self.statuses = statuses;
    }

    /// Забирает накопленные события модели. / Takes the accumulated model events.
    pub fn drain_events(&mut self) -> Vec<ModelEvent> {
        std::mem::take(&mut self.events)
    }

    /// Добавляет событие в очередь. / Pushes an event into the queue.
    pub fn push_event(&mut self, event: ModelEvent) {
        self.events.push(event);
    }

    /// Устанавливает статусы сущностей после решения.
    /// Sets the entity statuses after a solve.
    pub fn set_statuses(&mut self, statuses: ogcs_core::DetMap<EntityId, EntityStatus>) {
        self.statuses = statuses;
    }

    /// Вид сущности; неизвестный ID даёт `Derived`.
    /// The entity kind; an unknown ID yields `Derived`.
    pub fn entity_kind(&self, id: EntityId) -> EntityKind {
        self.entity(id)
            .map(|e| e.kind())
            .unwrap_or(EntityKind::Derived)
    }

    /// Текущие значения параметров сущности в порядке локальных индексов.
    /// The entity's current parameter values in local index order.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестный идентификатор → пустой вектор. / An unknown ID yields an empty vector.
    pub fn entity_params(&self, id: EntityId) -> Vec<f64> {
        self.vars_of(id)
            .iter()
            .map(|v| self.variables.value_of(*v).unwrap_or(0.0))
            .collect()
    }

    /// Статус сущности после последнего решения.
    /// The entity status after the last solve.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестный или нерешённый идентификатор → `UnderDefined`.
    /// An unknown or unsolved identifier yields `UnderDefined`.
    pub fn entity_status(&self, id: EntityId) -> EntityStatus {
        self.statuses
            .get(&id)
            .copied()
            .unwrap_or(EntityStatus::UnderDefined)
    }

    /// Текущая позиция точки (первые два параметра сущности).
    /// The current point position (the first two entity parameters).
    pub fn point_position(&self, id: EntityId) -> Vec2 {
        let p = self.entity_params(id);
        Vec2 {
            x: p.first().copied().unwrap_or(0.0),
            y: p.get(1).copied().unwrap_or(0.0),
        }
    }

    /// Текущее значение размерного ограничения.
    /// The current value of a dimensional constraint.
    ///
    /// # Вырождения / Degeneracies
    /// Неизвестное ограничение или ограничение без размера → `0.0`.
    /// An unknown constraint or a constraint without a dimension yields `0.0`.
    pub fn constraint_value(&self, id: ConstraintId) -> f64 {
        self.constraint(id)
            .and_then(|c| c.dimension())
            .unwrap_or(0.0)
    }

    /// Ортонормированный базис плоскости-сущности (`Frame3` или `WorkPlane`).
    /// The orthonormal basis of a plane entity (`Frame3` or `WorkPlane`).
    ///
    /// # Математика / Math
    /// `MATH.md` §15: правый ортонормированный базис; столбцы — оси фрейма.
    /// `MATH.md` §15: a right-handed orthonormal basis; columns are the frame axes.
    ///
    /// # Ошибки / Errors
    /// `DanglingRef` — неизвестная сущность; `InvalidModel` — не плоскость или
    /// короткий срез параметров.
    /// `DanglingRef` — unknown entity; `InvalidModel` — not a plane or a short slice.
    pub fn plane_basis(&self, id: EntityId) -> Result<([f64; 3], [f64; 3], [f64; 3])> {
        let e = self.entity(id).ok_or(Error::DanglingRef { entity: id })?;
        let frame_id = match e.kind() {
            EntityKind::Frame3 => id,
            EntityKind::WorkPlane => match e.as_any().downcast_ref::<ogcs_geometry::WorkPlane>() {
                Some(w) => w.frame,
                None => return Err(Error::InvalidModel("model: entity is not a plane")),
            },
            _ => return Err(Error::InvalidModel("model: entity is not a plane")),
        };
        let p = self.entity_params(frame_id);
        if p.len() < 6 {
            return Err(Error::InvalidModel("model: frame has too few parameters"));
        }
        let t = Frame3::get(&p);
        let origin = [t.trans.x, t.trans.y, t.trans.z];
        let ax = t.apply_dir(ogcs_math::Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        });
        let ay = t.apply_dir(ogcs_math::Vec3 {
            x: 0.0,
            y: 1.0,
            z: 0.0,
        });
        Ok((origin, [ax.x, ax.y, ax.z], [ay.x, ay.y, ay.z]))
    }

    /// Добавляет сущность по виду и начальным параметрам.
    /// Adds an entity by kind and initial parameters.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неподдерживаемый вид, неконечные параметры или короткий сплайн.
    /// `InvalidModel` — unsupported kind, non-finite parameters or a short spline.
    pub fn add_entity(&mut self, kind: EntityKind, params: &[f64]) -> Result<EntityId> {
        if params.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidModel("model: non-finite entity parameter"));
        }
        let e = make_entity(kind, params)?;
        let id = self.add_entity_obj(e, params);
        self.events.push(ModelEvent::EntityAdded(id));
        Ok(id)
    }

    /// Добавляет ограничение по виду, сущностям и значениям.
    /// Adds a constraint by kind, entities and values.
    ///
    /// # Единицы / Units
    /// `values` — внутренние безразмерные единицы (длины, радианы, целевые параметры).
    /// `values` are internal dimensionless units (lengths, radians, fix targets).
    ///
    /// # Ошибки / Errors
    /// `DanglingRef` — неизвестная сущность; ошибки реестра (арность, значение).
    /// `DanglingRef` — unknown entity; registry errors (arity, value).
    pub fn add_constraint(
        &mut self,
        kind: ConstraintKind,
        entities: &[EntityId],
        values: &[f64],
    ) -> Result<ConstraintId> {
        for &e in entities {
            if self.entities.get(e).is_none() {
                return Err(Error::DanglingRef { entity: e });
            }
        }
        if values.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidModel("model: non-finite constraint value"));
        }
        let args = ogcs_constraints::ConstraintArgs {
            entities: entities.to_vec(),
            value: values.first().copied(),
            count: 0,
            index: 0,
            targets: values.to_vec(),
        };
        let c = ogcs_constraints::Registry::builtin().create(kind, &args)?;
        let id = self.add_constraint_obj(c);
        self.events.push(ModelEvent::Changed(ChangeSet::new()));
        Ok(id)
    }

    /// Создаёт эскиз на плоскости, заданной началом и осями.
    /// Creates a sketch on the plane given by the origin and axes.
    ///
    /// # Математика / Math
    /// `MATH.md` §15: плоскость задаётся фреймом `Frame3` (перенос + `log_so3(q)`);
    /// `Sketch::plane` ссылается на этот фрейм.
    /// `MATH.md` §15: the plane is a `Frame3` (translation + `log_so3(q)`); `Sketch::plane`
    /// references that frame.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неконечный базис. / `InvalidModel` — a non-finite basis.
    pub fn add_sketch(&mut self, origin: [f64; 3], x: [f64; 3], y: [f64; 3]) -> Result<SketchId> {
        if [origin, x, y].iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::InvalidModel("model: non-finite sketch plane"));
        }
        let z = [
            x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0],
        ];
        let rot = ogcs_math::Mat3 {
            m: [[x[0], y[0], z[0]], [x[1], y[1], z[1]], [x[2], y[2], z[2]]],
        };
        let omega = ogcs_math::log_so3(ogcs_math::Quat::from_matrix(rot));
        let frame_params = [origin[0], origin[1], origin[2], omega.x, omega.y, omega.z];
        let frame = self.add_entity_obj(Box::new(Frame3), &frame_params);
        let id = self.sketches.insert(Sketch {
            plane: frame,
            entities: Vec::new(),
            constraints: Vec::new(),
        });
        self.version = self.version.saturating_add(1);
        Ok(id)
    }

    /// Добавляет тело с фреймом-преобразованием.
    /// Adds a body with a frame transform.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неконечный фрейм. / `InvalidModel` — a non-finite frame.
    pub fn add_body(&mut self, frame: Transform3) -> Result<BodyId> {
        let omega = ogcs_math::log_so3(frame.rot);
        let params = [
            frame.trans.x,
            frame.trans.y,
            frame.trans.z,
            omega.x,
            omega.y,
            omega.z,
        ];
        if params.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidModel("model: non-finite body frame"));
        }
        let frame_id = self.add_entity_obj(Box::new(Frame3), &params);
        let id = self.bodies.insert(Body {
            frame: frame_id,
            attached: Vec::new(),
        });
        self.version = self.version.saturating_add(1);
        Ok(id)
    }

    /// Привязывает сущность к телу. / Attaches an entity to a body.
    ///
    /// # Ошибки / Errors
    /// `DanglingRef` — неизвестная сущность; `InvalidModel` — неизвестное тело.
    /// `DanglingRef` — unknown entity; `InvalidModel` — unknown body.
    pub fn attach(&mut self, body: BodyId, entity: EntityId) -> Result<()> {
        if self.entities.get(entity).is_none() {
            return Err(Error::DanglingRef { entity });
        }
        let rec = self
            .bodies
            .get_mut(body)
            .ok_or(Error::InvalidModel("model: unknown body"))?;
        if !rec.attached.contains(&entity) {
            rec.attached.push(entity);
        }
        self.version = self.version.saturating_add(1);
        Ok(())
    }

    /// Добавляет сопряжение между телами. / Adds a mate between bodies.
    ///
    /// # Единицы / Units
    /// `values`: `Insert` — флаг переворота (`0`/`1`), `Gear` — передаточное отношение.
    /// `values`: `Insert` — the flip flag (`0`/`1`), `Gear` — the transmission ratio.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неизвестное тело, вид не является сопряжением или
    /// отсутствует/некорректно значение.
    /// `InvalidModel` — unknown body, a non-mate kind, or a missing/invalid value.
    pub fn add_mate(
        &mut self,
        kind: ConstraintKind,
        bodies: &[BodyId],
        values: &[f64],
    ) -> Result<ConstraintId> {
        for &b in bodies {
            if self.bodies.get(b).is_none() {
                return Err(Error::InvalidModel("model: unknown body"));
            }
        }
        if values.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidModel("model: non-finite mate value"));
        }
        let frame_of = |b: BodyId| -> Result<EntityId> {
            self.bodies
                .get(b)
                .map(|body| body.frame)
                .ok_or(Error::InvalidModel("model: unknown body"))
        };
        let need_two = || -> Result<(BodyId, BodyId)> {
            match (bodies.first(), bodies.get(1)) {
                (Some(&a), Some(&b)) => Ok((a, b)),
                _ => Err(Error::InvalidModel("model: mate requires two bodies")),
            }
        };
        let c: Box<dyn Constraint> = match kind {
            ConstraintKind::Insert => {
                let (a, b) = need_two()?;
                let flip = values.first().map(|v| *v != 0.0).unwrap_or(false);
                Box::new(ogcs_constraints::InsertMate::new(
                    frame_of(a)?,
                    frame_of(b)?,
                    flip,
                ))
            }
            ConstraintKind::Revolute => {
                let (a, b) = need_two()?;
                Box::new(ogcs_constraints::RevoluteMate::new(
                    frame_of(a)?,
                    frame_of(b)?,
                ))
            }
            ConstraintKind::Slider => {
                let (a, b) = need_two()?;
                Box::new(ogcs_constraints::SliderMate::new(
                    frame_of(a)?,
                    frame_of(b)?,
                ))
            }
            ConstraintKind::Lock => {
                let (a, b) = need_two()?;
                Box::new(ogcs_constraints::LockMate { a, b })
            }
            ConstraintKind::Gear => {
                let (a, b) = need_two()?;
                let ratio = values
                    .first()
                    .copied()
                    .ok_or(Error::InvalidModel("model: gear mate requires a ratio"))?;
                if !ratio.is_finite() || ratio == 0.0 {
                    return Err(Error::InvalidModel(
                        "model: gear ratio must be finite and non-zero",
                    ));
                }
                Box::new(ogcs_constraints::GearMate { a, b, ratio })
            }
            _ => return Err(Error::InvalidModel("model: kind is not a mate")),
        };
        let id = self.add_constraint_obj(c);
        self.events.push(ModelEvent::Changed(ChangeSet::new()));
        Ok(id)
    }

    /// Привязывает размерное значение ограничения к параметру-выражению.
    /// Binds a constraint dimension to an expression parameter.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неизвестный параметр, неизвестное ограничение или
    /// ограничение без параметрического размера.
    /// `InvalidModel` — unknown parameter, unknown constraint, or a constraint
    /// without a parametric dimension.
    pub fn bind_param(&mut self, constraint: ConstraintId, param: ParamId) -> Result<()> {
        if self.params.params.get(param).is_none() {
            return Err(Error::InvalidModel("model: unknown parameter"));
        }
        let c = self
            .constraint_mut(constraint)
            .ok_or(Error::InvalidModel("model: unknown constraint"))?;
        c.bind_param(param)
    }
}

/// Создаёт объект сущности по виду и параметрам (для [`Model::add_entity`]).
/// Builds an entity object by kind and parameters (for [`Model::add_entity`]).
fn make_entity(kind: EntityKind, params: &[f64]) -> Result<Box<dyn Entity>> {
    use ogcs_geometry as g;
    let e: Box<dyn Entity> = match kind {
        EntityKind::Point => Box::new(g::Point2::default()),
        EntityKind::Line => Box::new(g::Line2::default()),
        EntityKind::Circle => Box::new(g::Circle2::default()),
        EntityKind::Arc => Box::new(g::Arc2::default()),
        EntityKind::BSpline => {
            let n = params.len() / 2;
            if n < 2 {
                return Err(Error::InvalidModel(
                    "model: spline needs at least two control points",
                ));
            }
            let degree = n.saturating_sub(1).min(2) as u8;
            Box::new(g::BSpline2 {
                degree,
                ctrl: vec![EntityId::default(); n],
                knots: Vec::new(),
            })
        }
        EntityKind::Ellipse2 => Box::new(g::Ellipse2::default()),
        EntityKind::EllipticArc2 => Box::new(g::EllipticArc2::default()),
        EntityKind::Conic2 => Box::new(g::Conic2::default()),
        EntityKind::Bezier2 => Box::new(g::Bezier2::default()),
        EntityKind::Nurbs2 => Box::new(g::Nurbs2::default()),
        EntityKind::Point3 => Box::new(g::Point3::default()),
        EntityKind::Direction3 => Box::new(g::Direction3::default()),
        EntityKind::Curve3 => Box::new(g::Curve3::default()),
        EntityKind::Frame3 => Box::new(g::Frame3::default()),
        _ => return Err(Error::InvalidModel("model: unsupported entity kind")),
    };
    Ok(e)
}

impl ModelInner {
    /// Обновляет метаданные записей из арен (по возрастанию индексов).
    /// Refreshes record metadata from the arenas (ascending index order).
    pub(crate) fn refresh_metadata(&mut self) {
        self.entity_vars.clear();
        self.constraint_entities.clear();
        for (id, rec) in self.entities.iter() {
            self.entity_vars.insert(id, rec.vars.clone());
        }
        for (id, rec) in self.constraints.iter() {
            self.constraint_entities.insert(id, rec.entities.clone());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Model;
    use crate::sketch::Sketch;

    #[test]
    fn model_new_is_empty_version_zero() {
        let m = Model::new();
        assert!(m.entities.is_empty());
        assert!(m.constraints.is_empty());
        assert_eq!(m.version, 0);
    }

    #[test]
    fn remove_unknown_entity_is_dangling_ref() {
        let mut m = Model::new();
        let mut a: ogcs_core::Arena<ogcs_core::EntityTag> = ogcs_core::Arena::new();
        let id = a.insert(ogcs_core::EntityTag);
        assert!(matches!(
            m.remove_entity(id),
            Err(ogcs_core::Error::DanglingRef { .. })
        ));
    }

    #[test]
    fn snapshot_copies_solver_data_and_metadata() {
        let m = Model::new();
        let s = m.snapshot();
        assert_eq!(s.get().version, 0);
        assert!(s.get().variables.is_empty());
        let cheap = s.cheap_clone();
        assert_eq!(cheap.get().version, s.get().version);
    }

    #[test]
    fn entity_ids_and_vars_of_follow_the_arena() {
        use ogcs_geometry::d2::point::Point2;
        let mut m = Model::new();
        let a = m.add_entity_obj(Box::new(Point2), &[1.0, 2.0]);
        let b = m.add_entity_obj(Box::new(Point2), &[3.0, 4.0]);
        assert_eq!(m.entity_ids().collect::<Vec<_>>(), vec![a, b]);
        assert_eq!(m.vars_of(a).len(), 2);
        assert_eq!(m.vars_of(a), m.vars_of(a));
        assert!(m.vars_of(b).len() == 2);
    }

    #[test]
    fn vars_of_unknown_entity_is_empty() {
        let m = Model::new();
        let mut arena: ogcs_core::Arena<ogcs_core::EntityTag> = ogcs_core::Arena::new();
        let unknown = arena.insert(ogcs_core::EntityTag);
        assert!(m.vars_of(unknown).is_empty());
    }

    #[test]
    fn constraint_ids_and_lookup_are_consistent() {
        let m = Model::new();
        let mut arena: ogcs_core::Arena<ogcs_core::ConstraintTag> = ogcs_core::Arena::new();
        let unknown = arena.insert(ogcs_core::ConstraintTag);
        assert_eq!(m.constraint_ids().count(), 0);
        assert!(m.constraint(unknown).is_none());
    }

    #[test]
    fn workplane_of_resolves_the_sketch_plane() {
        use ogcs_geometry::d2::point::Point2;
        let mut m = Model::new();
        let plane = m.add_entity_obj(Box::new(Point2), &[0.0, 0.0]);
        let p = m.add_entity_obj(Box::new(Point2), &[1.0, 1.0]);
        let loose = m.add_entity_obj(Box::new(Point2), &[2.0, 2.0]);
        let sketch = Sketch {
            plane,
            entities: vec![plane, p],
            constraints: Vec::new(),
        };
        m.sketches.insert(sketch);
        assert_eq!(m.workplane_of(p), Some(plane));
        assert_eq!(m.workplane_of(loose), None);
    }
}
