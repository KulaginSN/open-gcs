# ogcs-planner — план решения

Уровень 4.

## 1. Назначение

Превращает декомпозицию в исполняемый план: направленный ациклический граф шагов
с выбранным методом для каждого шага. Выбор стратегии по размеру/типу блока и истории
сходимости, оценка стоимости, разбиение DAG на параллельные волны, кэш плана
по хешу структуры и частичное перепланирование затронутых ветвей.

## 2. Граф зависимостей

```mermaid
flowchart TB
    planner["ogcs-planner"] --> ana["ogcs-analysis"]
    ana --> dec["ogcs-decompose"] --> model["ogcs-model"] --> cons["ogcs-constraints"]
    ana --> sparse["ogcs-sparse"] --> math["ogcs-math"] --> core["ogcs-core"]
    cons --> geom["ogcs-geometry"] --> math

    solver["ogcs-solver"] -.-> planner
```

## 3. Структура

```
ogcs-planner/src/
├── lib.rs
├── plan.rs
├── step.rs
├── strategy.rs
├── cost_model.rs
├── scheduler.rs
├── plan_cache.rs
└── replan.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{DetMap, ConstraintId, SmallVec, Result};
use ogcs_math::Transform3;
use ogcs_constraints::AnalyticPattern;
use ogcs_model::ChangeSet;
use ogcs_decompose::Decomposition;

// ── step.rs — типы шагов и методы ─────────────────────────────────────────
pub enum Method { Newton, Dogleg, LevenbergMarquardt, MinimumNorm, Lbfgs, ActiveSet, Homotopy }
pub enum Scope { All, Block(u32) }
pub enum Step {
    Propagate { eqs: Vec<ConstraintId> },
    Analytic { sub: u32, pattern: AnalyticPattern },
    RigidPlacement { cluster: u32, transform: Transform3 },
    NumericBlock { sub: u32, method: Method, fallbacks: Vec<Method> },
    Verify { scope: Scope },
}

// ── plan.rs — DAG шагов ───────────────────────────────────────────────────
pub struct Plan { pub steps: Vec<Step>, pub deps: Vec<SmallVec<u32, 4>>, pub waves: Vec<Vec<u32>> }
impl Plan { pub fn hash(&self) -> u64; pub fn step(&self, i: u32) -> &Step;
            pub fn critical_path_cost(&self) -> u64; }

// ── strategy.rs — выбор метода ────────────────────────────────────────────
pub struct BlockInfo { pub size: usize, pub nnz: usize, pub square: bool,
                      pub condition: f64, pub has_ineq: bool, pub has_soft: bool }
pub struct SolveHistory { pub last_method: Method, pub last_iters: u32, pub failures: u8 }
pub fn choose_method(sub: &Subsystem, info: &BlockInfo, h: &SolveHistory) -> (Method, Vec<Method>);

// ── cost_model.rs ─────────────────────────────────────────────────────────
pub struct Cost { pub flops: u64, pub micros: u64 }
pub fn estimate_cost(step: &Step, info: &BlockInfo) -> Cost;

// ── scheduler.rs — уровни DAG → параллельные волны ────────────────────────
pub fn waves(plan: &Plan) -> Vec<Vec<u32>>;
pub struct Schedule { pub waves: Vec<Vec<u32>>, pub assignment: Vec<usize> }
pub fn schedule(plan: &Plan, threads: usize) -> Schedule;   // детерминированно

// ── plan_cache.rs ─────────────────────────────────────────────────────────
pub struct PlanCache { map: DetMap<u64, Arc<Plan>>, hits: u64, misses: u64 }
impl PlanCache { pub fn get(&self, h: u64) -> Option<Arc<Plan>>;
                 pub fn put(&mut self, h: u64, p: Arc<Plan>);
                 pub fn hit_rate(&self) -> f64; }

// ── replan.rs ─────────────────────────────────────────────────────────────
pub fn replan_partial(old: &Plan, cs: &ChangeSet, dec: &Decomposition) -> Result<Plan>;
```