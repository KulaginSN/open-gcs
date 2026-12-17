# ogcs-api — публичный интерфейс

Уровень 7. Версионируется по SemVer.

## 1. Назначение

Единственный крейт, который видит встраивающая САПР: стабильный, документированный
интерфейс. Сессия (модель + решатель + кэши), построители эскизов и сборок, непрозрачные
дескрипторы, транзакции, запросы (DOF, статусы, конфликты, свободные движения, значения),
API перетаскивания и механизмов, колбэки прогресса/отмены и регистрация расширений.

## 2. Граф зависимостей

```mermaid
flowchart TB
    api["ogcs-api"] --> solver["ogcs-solver"]
    api --> drag["ogcs-drag"] --> solver
    api --> kin["ogcs-kinematics"] --> solver
    api --> serde["ogcs-serde"] --> model["ogcs-model"]
    api --> diag["ogcs-diagnostics"] --> core["ogcs-core"]
    solver --> planner["ogcs-planner"] --> analysis["ogcs-analysis"] --> dec["ogcs-decompose"]
    dec --> model

    ffi["ogcs-ffi-c"] -.-> api
    py["ogcs-py"] -.-> api
    wasm["ogcs-wasm"] -.-> api
    tools["tools/*"] -.-> api
    testkit["ogcs-testkit"] -.-> api
```

## 3. Структура

```
ogcs-api/src/
├── lib.rs
├── prelude.rs
├── session.rs
├── sketch_builder.rs
├── assembly_builder.rs
├── handles.rs
├── transaction.rs
├── queries.rs
├── drag.rs
├── kinematics.rs
├── callbacks.rs
└── extension.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{EntityId, ConstraintId, SketchId, BodyId, ParamId, Budget,
                SolveStatus, EntityStatus, Result};
use ogcs_math::{Vec2, Transform3};
use ogcs_geometry::Entity;
use ogcs_constraints::{Constraint, ConstraintFactory, ConstraintKind};
use ogcs_model::{Model, Journal, ModelEvent, Subscriber};
use ogcs_analysis::{DofReport, ConflictReport, FreeMotion, Explanation, Suggestion};
use ogcs_solver::{Engine, Settings, SolveResult};
use ogcs_drag::{DragTarget, DragFrame};
use ogcs_kinematics::{Mechanism, MotionLaw, MotionStudy, Trajectory};
use ogcs_diagnostics::Report;

// ── handles.rs — непрозрачные дескрипторы ─────────────────────────────────
#[derive(Clone, Copy, PartialEq, Eq, Hash)] pub struct EntityHandle(pub(crate) EntityId);
#[derive(Clone, Copy)] pub struct ConstraintHandle(pub(crate) ConstraintId);
#[derive(Clone, Copy)] pub struct SketchHandle(pub(crate) SketchId);
#[derive(Clone, Copy)] pub struct BodyHandle(pub(crate) BodyId);
#[derive(Clone, Copy)] pub struct ParamHandle(pub(crate) ParamId);
pub struct PointHandle(pub(crate) EntityId);
pub struct LineHandle(pub(crate) EntityId);
pub enum PlaneRef { XY, YZ, ZX, Entity(EntityHandle) }

// ── session.rs — сессия: модель + решатель + кэши ─────────────────────────
pub struct SolveReport { pub status: SolveStatus, pub dof: DofReport,
                        pub conflicts: Vec<ConflictReport>, pub explanation: Explanation,
                        pub diagnostics: Report }
pub struct Session { model: Model, engine: Engine, journal: Journal, subs: Vec<Box<dyn Subscriber>> }
impl Session {
    pub fn new(settings: Settings) -> Self;
    pub fn model(&self) -> &Model;
    pub fn begin(&mut self) -> TransactionHandle<'_>;
    pub fn solve(&mut self) -> Result<SolveReport>;
    pub fn solve_with(&mut self, b: &Budget) -> Result<SolveReport>;
    pub fn cancel(&self);
    pub fn undo(&mut self) -> Result<()>;
    pub fn redo(&mut self) -> Result<()>;
    pub fn subscribe(&mut self, s: Box<dyn Subscriber>);
}

// ── transaction.rs — begin/commit/rollback ────────────────────────────────
pub struct TransactionHandle<'a> { /* ... */ }
impl<'a> TransactionHandle<'a> {
    pub fn sketch_on_plane(&mut self, plane: PlaneRef) -> SketchBuilder<'_>;
    pub fn assembly(&mut self) -> AssemblyBuilder<'_>;
    pub fn commit(self) -> Result<()>;
    pub fn rollback(self);
}

// ── sketch_builder.rs — удобное построение 2D ─────────────────────────────
pub struct SketchBuilder<'a> { /* ... */ }
impl<'a> SketchBuilder<'a> {
    pub fn point(&mut self, x: f64, y: f64) -> PointHandle;
    pub fn line(&mut self, a: PointHandle, b: PointHandle) -> LineHandle;
    pub fn circle(&mut self, c: PointHandle, r: f64) -> EntityHandle;
    pub fn arc(&mut self, c: PointHandle, a: PointHandle, b: PointHandle) -> EntityHandle;
    pub fn spline(&mut self, pts: &[PointHandle]) -> EntityHandle;
    pub fn coincident(&mut self, a: PointHandle, b: PointHandle) -> ConstraintHandle;
    pub fn distance(&mut self, a: PointHandle, b: PointHandle, d: f64) -> ConstraintHandle;
    pub fn horizontal(&mut self, l: LineHandle) -> ConstraintHandle;
    pub fn vertical(&mut self, l: LineHandle) -> ConstraintHandle;
    pub fn parallel(&mut self, a: LineHandle, b: LineHandle) -> ConstraintHandle;
    pub fn perpendicular(&mut self, a: LineHandle, b: LineHandle) -> ConstraintHandle;
    pub fn tangent(&mut self, a: EntityHandle, b: EntityHandle) -> ConstraintHandle;
    pub fn equal(&mut self, a: EntityHandle, b: EntityHandle) -> ConstraintHandle;
    pub fn symmetric(&mut self, a: PointHandle, b: PointHandle, axis: LineHandle) -> ConstraintHandle;
    pub fn radius(&mut self, c: EntityHandle, r: f64) -> ConstraintHandle;
    pub fn angle(&mut self, a: LineHandle, b: LineHandle, deg: f64) -> ConstraintHandle;
    pub fn fix(&mut self, e: EntityHandle) -> ConstraintHandle;
    pub fn dimension_param(&mut self, c: ConstraintHandle, p: ParamHandle) -> Result<()>;
    pub fn finish(self) -> SketchHandle;
}

// ── assembly_builder.rs — построение 3D-сборок ────────────────────────────
pub struct AssemblyHandle(pub(crate) BodyId);
pub struct AssemblyBuilder<'a> { /* ... */ }
impl<'a> AssemblyBuilder<'a> {
    pub fn body(&mut self, frame: Transform3) -> BodyHandle;
    pub fn attach(&mut self, b: BodyHandle, e: EntityHandle) -> Result<()>;
    pub fn insert(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle;
    pub fn revolute(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle;
    pub fn slider(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle;
    pub fn lock(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle;
    pub fn gear(&mut self, a: BodyHandle, b: BodyHandle, ratio: f64) -> ConstraintHandle;
    pub fn finish(self) -> AssemblyHandle;
}

// ── queries.rs ────────────────────────────────────────────────────────────
impl Session {
    pub fn dof(&self) -> DofReport;
    pub fn status(&self, h: EntityHandle) -> EntityStatus;
    pub fn conflicts(&self) -> Vec<ConflictReport>;
    pub fn redundant(&self) -> Vec<ConstraintHandle>;
    pub fn free_motions(&self) -> Vec<FreeMotion>;
    pub fn position(&self, h: PointHandle) -> Vec2;
    pub fn value(&self, h: ConstraintHandle) -> f64;
    pub fn explain(&self) -> Explanation;
    pub fn suggestions(&self) -> Vec<Suggestion>;
}

// ── drag.rs ───────────────────────────────────────────────────────────────
pub struct DragHandle<'a> { /* ... */ }
impl<'a> DragHandle<'a> { pub fn move_to(&mut self, cursor: Vec2, dt: f64) -> Result<DragFrame>;
                          pub fn finish(self) -> Result<SolveReport>; }
impl Session { pub fn begin_drag(&mut self, t: DragTarget) -> Result<DragHandle<'_>>; }

// ── kinematics.rs ─────────────────────────────────────────────────────────
impl Session { pub fn mechanism(&mut self) -> Result<MechanismHandle>; }
pub struct MechanismHandle<'a> { /* ... */ }
impl<'a> MechanismHandle<'a> { pub fn add_driver(&mut self, c: ConstraintHandle, law: MotionLaw);
                               pub fn run(&mut self, study: MotionStudy) -> Result<Trajectory>; }

// ── callbacks.rs ──────────────────────────────────────────────────────────
pub struct Progress { pub stage: &'static str, pub done: usize, pub total: usize }
pub trait Callbacks { fn on_progress(&mut self, p: Progress);
                      fn on_event(&mut self, e: &ModelEvent);
                      fn should_cancel(&self) -> bool; }

// ── extension.rs — пользовательские сущности и ограничения ────────────────
pub struct EntityArgs { /* параметры создания */ }
pub trait EntityFactory { fn kind(&self) -> EntityKind;
                          fn create(&self, args: &EntityArgs) -> Result<Box<dyn Entity>>; }
impl Session {
    pub fn register_entity(&mut self, f: Box<dyn EntityFactory>) -> Result<()>;
    pub fn register_constraint(&mut self, f: Box<dyn ConstraintFactory>) -> Result<()>;
}

// ── prelude.rs ────────────────────────────────────────────────────────────
pub use crate::{Session, Settings, SketchBuilder, /* ... */};
```