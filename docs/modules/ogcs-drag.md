# ogcs-drag — интерактивное перетаскивание

Уровень 6.

## 1. Назначение

Особый режим, где важна задержка, а не абсолютная точность. Подготовка выполняется
один раз (декомпозиция, план, символьная факторизация), дальше — быстрые шаги
в бюджете кадра. Редуцированная подсистема только из затронутых блоков, веса
«перетаскиваемое — сильно, остальное — держаться на месте», экстраполяция стартовой
точки по траектории курсора, мягкое следование при недостижимой цели.

## 2. Граф зависимостей

```mermaid
flowchart TB
    drag["ogcs-drag"] --> solver["ogcs-solver"]
    solver --> planner["ogcs-planner"]
    solver --> numeric["ogcs-numeric"]
    solver --> branch["ogcs-branch"]
    solver --> analytic["ogcs-analytic"]
    solver --> diag["ogcs-diagnostics"] --> core["ogcs-core"]

    api["ogcs-api"] -.-> drag
```

## 3. Структура

```
ogcs-drag/src/
├── lib.rs
├── session.rs
├── target.rs
├── reduced.rs
├── weighting.rs
├── prediction.rs
├── frame_budget.rs
└── rubber_band.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{Budget, Clock, EntityId, BodyId, VarId, ConstraintId, SolveStatus, Result};
use ogcs_math::Vec2;
use ogcs_constraints::Constraint;
use ogcs_model::{Model, Snapshot};
use ogcs_sparse::SymbolicChol;
use ogcs_numeric::{Weights, Workspace, SolveStats};
use ogcs_decompose::Decomposition;
use ogcs_planner::Plan;
use ogcs_branch::BranchSignature;
use ogcs_solver::{Engine, SolveResult};

// ── target.rs — что тянем ─────────────────────────────────────────────────
pub enum DragTarget { Point(EntityId), Curve(EntityId, f64), Body(BodyId), Variable(VarId) }
pub fn screen_plane_constraint(t: &DragTarget, cursor: Vec2) -> Box<dyn Constraint>;

// ── reduced.rs — только затронутые блоки ──────────────────────────────────
pub struct ReducedSystem { pub vars: Vec<VarId>, pub eqs: Vec<ConstraintId>, pub frozen: Vec<VarId> }
pub fn affected_subsystem(m: &Model, dec: &Decomposition, t: &DragTarget) -> ReducedSystem;

// ── weighting.rs ──────────────────────────────────────────────────────────
pub fn drag_weights(red: &ReducedSystem, t: &DragTarget) -> Weights;

// ── prediction.rs — экстраполяция по траектории курсора ───────────────────
pub struct Predictor { last: Vec2, velocity: Vec2 }
impl Predictor { pub fn observe(&mut self, cursor: Vec2, dt: f64);
                 pub fn predict(&self, x: &[f64], dt: f64, out: &mut [f64]); }

// ── frame_budget.rs — гарантия укладывания в кадр ─────────────────────────
pub struct FrameBudget { pub micros: u64 }
impl FrameBudget { pub fn for_fps(fps: u32) -> Self;
                   pub fn to_budget(&self, clock: &dyn Clock) -> Budget;
                   pub fn best_partial(&self, stats: &SolveStats, x: &[f64]) -> DragFrame; }

// ── rubber_band.rs — ближайшее допустимое положение ───────────────────────
pub fn nearest_feasible(target: Vec2, red: &ReducedSystem, x: &[f64]) -> Vec2;

// ── session.rs — подготовка один раз, затем быстрые шаги ──────────────────
pub struct DragFrame { pub x: Vec<f64>, pub residual: f64, pub exact: bool, pub status: SolveStatus }
pub struct DragSession { red: ReducedSystem, plan: Arc<Plan>, ws: Workspace,
                        chol: Arc<SymbolicChol>, sig: BranchSignature, pred: Predictor }
impl DragSession {
    pub fn begin(e: &mut Engine, snap: &Snapshot, t: DragTarget) -> Result<Self>;
    pub fn update(&mut self, cursor: Vec2, dt: f64, b: &Budget) -> Result<DragFrame>;
    pub fn end(self, model: &mut Model) -> Result<SolveResult>;   // точная доводка
}
```