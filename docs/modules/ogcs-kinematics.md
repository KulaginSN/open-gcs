# ogcs-kinematics — механизмы и движение

Уровень 6. Feature-флаг `kinematics`.

## 1. Назначение

Кинематический анализ сборок: движение по приводам, траектории, особые положения.
Механизм как набор тел и сопряжений, приводы как функции времени, пошаговое решение
с предиктором по скорости, скорости и ускорения через якобиан, обнаружение мёртвых
точек и упоров, трассировка точек. Столкновения — через интерфейс к внешнему
детектору САПР, без собственной реализации.

## 2. Граф зависимостей

```mermaid
flowchart TB
    kin["ogcs-kinematics"] --> solver["ogcs-solver"]
    solver --> numeric["ogcs-numeric"] --> sparse["ogcs-sparse"]
    solver --> branch["ogcs-branch"]
    solver --> planner["ogcs-planner"]
    model["ogcs-model"] --> cons["ogcs-constraints"] --> expr["ogcs-expr"]
    solver --> model

    api["ogcs-api"] -.-> kin
```

## 3. Структура

```
ogcs-kinematics/src/
├── lib.rs
├── mechanism.rs
├── drivers.rs
├── motion_study.rs
├── velocity.rs
├── singularity.rs
├── limits.rs
├── trace.rs
└── interference.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{BodyId, ConstraintId, Budget, EntityId, Result};
use ogcs_math::Vec3;
use ogcs_sparse::Csr;
use ogcs_expr::Program;
use ogcs_geometry::ParamLayout;
use ogcs_model::Assembly;
use ogcs_branch::Flip;
use ogcs_solver::Engine;

// ── drivers.rs — приводы как функции времени ──────────────────────────────
pub enum MotionLaw { Constant(f64), Ramp { from: f64, to: f64, dur: f64 },
                     Function(Program), Sinusoidal { amp: f64, freq: f64, phase: f64 } }
impl MotionLaw { pub fn value(&self, t: f64) -> f64;
                 pub fn velocity(&self, t: f64) -> f64;
                 pub fn acceleration(&self, t: f64) -> f64; }
pub struct Driver { pub target: ConstraintId, pub law: MotionLaw }

// ── mechanism.rs ──────────────────────────────────────────────────────────
pub struct Mechanism { pub bodies: Vec<BodyId>, pub mates: Vec<ConstraintId>,
                      pub drivers: Vec<Driver>, pub dof: usize }
impl Mechanism { pub fn from_assembly(a: &Assembly) -> Result<Self>;
                 pub fn mobility(&self) -> Result<usize>; }   // Grübler/Kutzbach + ранг

// ── motion_study.rs — предиктор по скорости ───────────────────────────────
pub struct MotionStudy { pub t0: f64, pub t1: f64, pub steps: u32 }
pub struct Trajectory { pub times: Vec<f64>, pub states: Vec<Vec<f64>>, pub events: Vec<MotionEvent> }
impl MotionStudy { pub fn run(&self, m: &Mechanism, e: &mut Engine, b: &Budget) -> Result<Trajectory>; }

// ── velocity.rs ───────────────────────────────────────────────────────────
pub fn velocities(j: &Csr, driver_rates: &[f64], qdot: &mut [f64]) -> Result<()>;
pub fn accelerations(j: &Csr, jdot: &Csr, qdot: &[f64], qddot: &mut [f64]) -> Result<()>;

// ── singularity.rs ────────────────────────────────────────────────────────
pub struct Singularity { pub rank_loss: usize, pub dead_point_dirs: Vec<f64>, pub t: f64 }
pub fn detect_singularity(j: &Csr, tol: f64) -> Result<Option<Singularity>>;

// ── limits.rs ─────────────────────────────────────────────────────────────
pub enum MotionEvent { LimitReached { c: ConstraintId, t: f64 },
                       Singularity(Singularity), BranchFlip(Flip) }
pub fn check_limits(m: &Mechanism, x: &[f64]) -> Vec<MotionEvent>;

// ── trace.rs ──────────────────────────────────────────────────────────────
pub fn trace_point(tr: &Trajectory, l: &ParamLayout, e: EntityId) -> Vec<Vec3>;

// ── interference.rs — интерфейс к детектору САПР ──────────────────────────
pub trait InterferenceDetector { fn intersects(&self, a: BodyId, b: BodyId, state: &[f64]) -> bool; }
```