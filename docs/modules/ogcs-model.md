# ogcs-model — хранилище модели

Уровень 3.

## 1. Назначение

Единый источник истины: переменные, сущности, ограничения, тела и эскизы, транзакции,
история изменений. Решает задачи целостности данных (арены с поколениями ID, валидация),
атомарности правок, undo/redo, dirty-трекинга и неблокирующего чтения UI
(copy-on-write снимки для решателя).

## 2. Граф зависимостей

```mermaid
flowchart TB
    model["ogcs-model"] --> cons["ogcs-constraints"]
    cons --> geom["ogcs-geometry"]
    cons --> expr["ogcs-expr"]
    cons --> ad["ogcs-autodiff"]
    geom --> math["ogcs-math"] --> core["ogcs-core"]

    decompose["ogcs-decompose"] -.-> model
    serde["ogcs-serde"] -.-> model
```

## 3. Структура

```
ogcs-model/src/
├── lib.rs
├── model.rs
├── variable.rs
├── storage/
│   ├── soa.rs
│   ├── entity_store.rs
│   └── constraint_store.rs
├── sketch.rs
├── assembly.rs
├── hierarchy.rs
├── external_ref.rs
├── transaction.rs
├── change_set.rs
├── journal.rs
├── snapshot.rs
├── validation.rs
└── events.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{Arena, BitSet, EntityId, ConstraintId, VarId, SketchId, BodyId, Result};
use ogcs_math::Transform3;
use ogcs_geometry::{Entity, Body};
use ogcs_constraints::Constraint;
use ogcs_expr::ParamTable;

// ── model.rs — корневая структура ─────────────────────────────────────────
pub struct Model {
    pub entities: Arena<EntityRec>,
    pub constraints: Arena<ConstraintRec>,
    pub variables: VarStore,
    pub params: ParamTable,
    pub sketches: Arena<Sketch>,
    pub bodies: Arena<Body>,
    pub version: u64,
}
impl Model {
    pub fn new() -> Self;
    pub fn add_entity(&mut self, e: Box<dyn Entity>, init: &[f64]) -> EntityId;
    pub fn add_constraint(&mut self, c: Box<dyn Constraint>) -> ConstraintId;
    pub fn remove_entity(&mut self, id: EntityId) -> Result<()>;
    pub fn snapshot(&self) -> Snapshot;
}

// ── variable.rs ───────────────────────────────────────────────────────────
pub enum VarStatus { Free, Fixed, Driven, Derived }
pub struct Variable { pub value: f64, pub status: VarStatus, pub scale: f64, pub bounds: (f64, f64) }

// ── storage/soa.rs — непрерывные массивы ──────────────────────────────────
pub struct VarStore { pub values: Vec<f64>, pub status: Vec<VarStatus>,
                     pub scale: Vec<f64>, pub lo: Vec<f64>, pub hi: Vec<f64> }
impl VarStore { pub fn x(&self) -> &[f64]; pub fn x_mut(&mut self) -> &mut [f64];
                pub fn is_fixed(&self, v: VarId) -> bool;
                pub fn alloc(&mut self, v: Variable) -> VarId; }

// ── storage/{entity_store,constraint_store}.rs ────────────────────────────
pub struct EntityStore { /* арена + индексы по типу и по эскизу */ }
impl EntityStore { pub fn of_kind(&self, k: EntityKind) -> impl Iterator<Item = EntityId>;
                   pub fn in_sketch(&self, s: SketchId) -> &[EntityId]; }
pub struct ConstraintStore { /* арена + индекс по сущности */ }
impl ConstraintStore { pub fn touching(&self, e: EntityId) -> &[ConstraintId]; }

// ── sketch.rs ─────────────────────────────────────────────────────────────
pub struct Sketch { pub plane: EntityId, pub entities: Vec<EntityId>, pub constraints: Vec<ConstraintId> }

// ── assembly.rs ───────────────────────────────────────────────────────────
pub struct Assembly { pub root: BodyId, pub bodies: Vec<BodyId>, pub mates: Vec<ConstraintId> }

// ── hierarchy.rs ──────────────────────────────────────────────────────────
pub enum SubAssemblyKind { Rigid, Flexible }
pub struct ComponentTree { /* узлы, ссылки, kind */ }
impl ComponentTree { pub fn is_flexible(&self, id: BodyId) -> bool;
                     pub fn flatten(&self) -> Vec<BodyId>; }

// ── external_ref.rs — проецированные внешние ссылки (неподвижны) ──────────
pub struct ExternalRef { pub source: EntityId, pub frozen: Transform3 }

// ── transaction.rs — всё или ничего ───────────────────────────────────────
pub struct Transaction<'a> { model: &'a mut Model, ops: Vec<Op>, done: bool }
impl<'a> Transaction<'a> {
    pub fn begin(model: &'a mut Model) -> Self;
    pub fn commit(self) -> Result<ChangeSet>;
    pub fn rollback(self);
}

// ── change_set.rs — dirty-трекинг ─────────────────────────────────────────
// Отображение change_set → компоненты выполняет ogcs-solver::incremental.
pub struct ChangeSet { pub added: BitSet, pub removed: BitSet,
                      pub changed: BitSet, pub params_changed: BitSet }
impl ChangeSet { pub fn merge(&mut self, o: &ChangeSet);
                 pub fn structure_changed(&self) -> bool;
                 pub fn is_empty(&self) -> bool; }

// ── journal.rs — undo/redo и воспроизведение ──────────────────────────────
pub struct Journal { entries: Vec<JournalEntry>, cursor: usize }
impl Journal { pub fn push(&mut self, e: JournalEntry);
               pub fn undo(&mut self, m: &mut Model) -> Result<()>;
               pub fn redo(&mut self, m: &mut Model) -> Result<()>; }

// ── snapshot.rs — copy-on-write ───────────────────────────────────────────
pub struct Snapshot(Arc<ModelInner>);
impl Snapshot { pub fn cheap_clone(&self) -> Self;
                pub fn make_mut(&mut self) -> &mut ModelInner;
                pub fn get(&self) -> &ModelInner; }

// ── validation.rs ─────────────────────────────────────────────────────────
pub struct ValidationReport { pub dangling: Vec<EntityId>, pub nan_vars: Vec<VarId>,
                             pub type_errors: Vec<(ConstraintId, &'static str)> }
pub fn validate(m: &Model) -> Result<ValidationReport>;

// ── events.rs ─────────────────────────────────────────────────────────────
pub enum ModelEvent { EntityAdded(EntityId), Changed(ChangeSet), Solved(SolveStatus) }
pub trait Subscriber { fn on_event(&mut self, e: &ModelEvent); }
```