# ogcs-solver — оркестратор

Уровень 6. Feature-флаг `parallel` (rayon).

## 1. Назначение

Связывает всё в конвейер и отвечает за инкрементальность, запасные стратегии
и параллелизм. Девять стадий: Prepare → Incremental diff → Analyze → Decompose →
Plan → Execute → Verify → Commit → Report. Лестница стратегий на блок, тёплый старт,
частичный результат, детерминированное слияние результатов потоков.

## 2. Граф зависимостей

```mermaid
flowchart TB
    solver["ogcs-solver"] --> planner["ogcs-planner"]
    solver --> analytic["ogcs-analytic"]
    solver --> numeric["ogcs-numeric"]
    solver --> branch["ogcs-branch"]
    solver --> diag["ogcs-diagnostics"]
    planner --> analysis["ogcs-analysis"] --> decompose["ogcs-decompose"]
    decompose --> model["ogcs-model"]
    decompose --> graph1["ogcs-graph"] --> core["ogcs-core"]
    numeric --> sparse["ogcs-sparse"]
    diag --> core

    drag["ogcs-drag"] -.-> solver
    kin["ogcs-kinematics"] -.-> solver
    api["ogcs-api"] -.-> solver
```

## 3. Структура

```
ogcs-solver/src/
├── lib.rs
├── engine.rs
├── pipeline.rs
├── stages/
│   ├── prepare.rs
│   ├── analyze.rs
│   ├── decompose.rs
│   ├── plan.rs
│   ├── execute.rs
│   ├── verify.rs
│   └── commit.rs
├── incremental.rs
├── warm_start.rs
├── fallback.rs
├── parallel.rs
├── partial.rs
├── result.rs
└── settings.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{BitSet, Budget, CancellationToken, SolveStatus, Tolerances, Result};
use ogcs_geometry::ParamLayout;
use ogcs_model::{Model, Snapshot, ChangeSet};
use ogcs_sparse::{SymbolicCache, Matching};
use ogcs_decompose::{Decomposition, DecompositionCache, Subsystem};
use ogcs_analysis::Analysis;
use ogcs_planner::{Plan, PlanCache, Method, BlockInfo};
use ogcs_numeric::{SolveStats, RestartPolicy};
use ogcs_branch::{BranchSignature, Flip};
use ogcs_diagnostics::Metrics;

// ── settings.rs — профили ─────────────────────────────────────────────────
pub enum Profile { Interactive, Precise, Robust }
pub struct Settings { pub profile: Profile, pub threads: usize, pub tolerances: Tolerances,
                     pub enable_homotopy: bool, pub verify_branches: bool, pub max_restarts: u8 }
impl Settings { pub fn interactive() -> Self; pub fn precise() -> Self; pub fn robust() -> Self; }

// ── result.rs ─────────────────────────────────────────────────────────────
pub struct BlockResult { pub id: u32, pub status: SolveStatus, pub stats: SolveStats,
                        pub method: Method, pub failed: Vec<ConstraintId> }
pub struct SolveResult { pub status: SolveStatus, pub x: Vec<f64>, pub blocks: Vec<BlockResult>,
                        pub analysis: Analysis, pub signature: BranchSignature, pub metrics: Metrics }

// ── engine.rs — точка входа ───────────────────────────────────────────────
pub struct Caches { pub decomposition: DecompositionCache, pub plan: PlanCache,
                   pub symbolic: SymbolicCache, pub matching: Option<Matching> }
pub struct Engine { caches: Caches, settings: Settings, token: CancellationToken }
impl Engine {
    pub fn new(settings: Settings) -> Self;
    pub fn solve(&mut self, snap: Snapshot, cs: &ChangeSet, b: &Budget) -> Result<SolveResult>;
    pub fn cancel_token(&self) -> CancellationToken;
    pub fn caches_mut(&mut self) -> &mut Caches;
}

// ── pipeline.rs — конвейер стадий ─────────────────────────────────────────
pub struct SolveCtx<'a> { pub snapshot: &'a Snapshot, pub layout: ParamLayout,
                        pub scale: f64, pub tol: Tolerances, pub x: Vec<f64>,
                        pub dec: Option<Arc<Decomposition>>, pub plan: Option<Arc<Plan>>,
                        pub result: SolveResult, pub budget: &'a Budget }
pub enum StageOutcome { Continue, ShortCircuit, Abort(Error) }
pub trait Stage { fn name(&self) -> &'static str; fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome>; }
pub struct Pipeline { stages: Vec<Box<dyn Stage>> }
impl Pipeline { pub fn default_pipeline() -> Self; pub fn run(&self, ctx: &mut SolveCtx) -> Result<()>; }

// ── stages/prepare.rs — валидация, выражения, масштаб, допуски ────────────
pub struct Prepare;
pub fn prepare(ctx: &mut SolveCtx) -> Result<()>;
// ── stages/analyze.rs — Bipartite → Matching → DM ─────────────────────────
pub struct Analyze;
// ── stages/decompose.rs — BTF, кластеры, эскизы, тела ─────────────────────
pub struct Decompose;
// ── stages/plan.rs — построение/переиспользование плана ───────────────────
pub struct PlanStage;
// ── stages/execute.rs — исполнение волн ───────────────────────────────────
pub struct Execute;
// ── stages/verify.rs — независимая проверка ───────────────────────────────
pub struct VerifyReport { pub max_residual: f64, pub flips: Vec<Flip>, pub ok: bool }
pub fn verify(ctx: &SolveCtx) -> Result<VerifyReport>;   // НЕмасштабированные невязки + signature
// ── stages/commit.rs — атомарная запись или откат ─────────────────────────
pub fn commit(model: &mut Model, res: &SolveResult) -> Result<()>;

// ── incremental.rs ────────────────────────────────────────────────────────
pub struct DirtySet { pub components: BitSet, pub blocks: BitSet, pub structure_changed: bool }
pub fn compute_dirty(cs: &ChangeSet, dec: &Decomposition) -> DirtySet;

// ── warm_start.rs ─────────────────────────────────────────────────────────
pub fn warm_start(x: &mut [f64], prev: &[f64], dirty: &DirtySet);
pub fn extrapolate(x: &mut [f64], prev: &[f64], velocity: &[f64], dt: f64);

// ── fallback.rs — лестница стратегий на блок ──────────────────────────────
pub struct BlockCtx { /* данные блока, буферы, бюджет, история */ }
pub struct StrategyLadder { pub rungs: Vec<Method> }
impl StrategyLadder {
    pub fn for_block(info: &BlockInfo, s: &Settings) -> Self;
    pub fn run(&self, sub: &Subsystem, x: &mut [f64], ctx: &mut BlockCtx) -> Result<SolveStats>;
}

// ── parallel.rs — rayon + детерминированное слияние ───────────────────────
pub fn execute_waves(plan: &Plan, ctx: &mut SolveCtx, threads: usize) -> Result<()>;
pub fn merge_deterministic(parts: Vec<(u32, BlockResult)>, out: &mut SolveResult); // sort by id

// ── partial.rs ────────────────────────────────────────────────────────────
pub struct PartialReport { pub applied: Vec<u32>, pub isolated: Vec<u32> }
pub fn apply_partial(model: &mut Model, res: &SolveResult) -> PartialReport;
```