# ogcs-numeric — численные решатели

Уровень 5.

## 1. Назначение

Надёжное решение неприводимых нелинейных блоков: Ньютон и демпфированный Ньютон,
Гаусс–Ньютон, Левенберг–Марквардт, Dogleg, доверительная область, минимальное изменение
для недоопределённых систем, квазиньютоновские методы, неравенства и приоритеты,
гомотопия, поиск шага, масштабирование, критерии сходимости, детектор стагнации,
перезапуск и выбор линейного решателя.

Ключевые решения: основной метод — LM с геодезическим ускорением и масштабированием
Марквардта; для недоопределённых систем — `min ‖W(x−x₀)‖² при F(x)=0`; гомотопия —
последнее средство при больших изменениях размеров.

## 2. Граф зависимостей

```mermaid
flowchart TB
    num["ogcs-numeric"] --> sparse["ogcs-sparse"] --> math["ogcs-math"] --> core["ogcs-core"]
    num --> cons["ogcs-constraints"]
    cons --> geom["ogcs-geometry"] --> math
    cons --> ad["ogcs-autodiff"] --> sparse

    solver["ogcs-solver"] -.-> num
```

## 3. Структура

```
ogcs-numeric/src/
├── lib.rs
├── problem.rs
├── workspace.rs
├── newton/
│   ├── newton.rs
│   └── damped.rs
├── least_squares/
│   ├── gauss_newton.rs
│   ├── levenberg_marquardt.rs
│   ├── dogleg.rs
│   └── trust_region.rs
├── minimum_norm.rs
├── quasi_newton/
│   ├── bfgs.rs
│   └── lbfgs.rs
├── constrained/
│   ├── active_set.rs
│   ├── augmented_lagrangian.rs
│   └── priorities.rs
├── homotopy/
│   ├── continuation.rs
│   └── path_tracking.rs
├── line_search.rs
├── scaling.rs
├── convergence.rs
├── stagnation.rs
├── restart.rs
└── linear.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{BitSet, Budget, SolveStatus, Result};
use ogcs_sparse::{Coo, Csr, Pattern, SymbolicChol, SparseQr, LinearOperator, IterOptions};
use ogcs_constraints::Inequality;
use ogcs_autodiff::ResidualModel;

// ── problem.rs — абстракция задачи ────────────────────────────────────────
pub struct Bounds { pub lo: Vec<f64>, pub hi: Vec<f64> }
pub struct Weights { pub var: Vec<f64>, pub residual: Vec<f64>, pub priority: Vec<u8> }
pub trait Problem: ResidualModel {
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()>;
    fn pattern(&self) -> &Pattern;
    fn bounds(&self) -> Option<&Bounds> { None }
    fn weights(&self) -> Option<&Weights> { None }
}
pub struct SolveStats { pub iters: u32, pub residual_norm: f64, pub step_norm: f64,
                       pub factorizations: u32, pub status: SolveStatus }

// ── workspace.rs — ноль аллокаций в цикле ─────────────────────────────────
pub struct Workspace { pub x: Vec<f64>, pub r: Vec<f64>, pub dx: Vec<f64>, pub g: Vec<f64>,
                      pub trial: Vec<f64>, pub coo: Coo, pub csr: Csr }
impl Workspace { pub fn with_capacity(n: usize, m: usize, nnz: usize) -> Self;
                 pub fn reset(&mut self); }

// ── newton/newton.rs ──────────────────────────────────────────────────────
pub struct NewtonOptions { pub max_iters: u32, pub tol: f64 }
pub fn newton(p: &dyn Problem, x: &mut [f64], ws: &mut Workspace,
              opt: &NewtonOptions, b: &Budget) -> Result<SolveStats>;
// ── newton/damped.rs ──────────────────────────────────────────────────────
pub fn damped_newton(p: &dyn Problem, x: &mut [f64], ws: &mut Workspace,
                     opt: &NewtonOptions, b: &Budget) -> Result<SolveStats>;

// ── least_squares/gauss_newton.rs ─────────────────────────────────────────
pub fn gauss_newton(p: &dyn Problem, x: &mut [f64], ws: &mut Workspace,
                    b: &Budget) -> Result<SolveStats>;
// ── least_squares/levenberg_marquardt.rs — ОСНОВНОЙ метод ─────────────────
pub struct LmOptions { pub lambda0: f64, pub lambda_up: f64, pub lambda_down: f64,
                      pub max_iters: u32, pub geodesic: bool, pub marquardt_scaling: bool }
pub fn levenberg_marquardt(p: &dyn Problem, x: &mut [f64], ws: &mut Workspace,
                           opt: &LmOptions, b: &Budget) -> Result<SolveStats>;
// Масштабирование Марквардта: D = max(diag(JᵀJ), 1) — столбец слабее единичного
// веса демпфируется единичным весом (как нулевой). / Marquardt scaling:
// D = max(diag(JᵀJ), 1) — weak columns are damped with the unit weight.
// ── least_squares/dogleg.rs ───────────────────────────────────────────────
pub fn dogleg(p: &dyn Problem, x: &mut [f64], ws: &mut Workspace,
              tr: &mut TrustRegion, b: &Budget) -> Result<SolveStats>;
// ── least_squares/trust_region.rs ─────────────────────────────────────────
pub struct TrustRegion { pub radius: f64, pub min_radius: f64, pub max_radius: f64 }
impl TrustRegion { pub fn step(&self, g: &[f64], h: &dyn LinearOperator, out: &mut [f64]);
                   pub fn accept(&mut self, rho: f64); }

// ── minimum_norm.rs — min ‖W(x−x₀)‖² при F(x)=0 ───────────────────────────
pub fn minimum_norm_change(p: &dyn Problem, x0: &[f64], x: &mut [f64], w: &Weights,
                           ws: &mut Workspace, b: &Budget) -> Result<SolveStats>;

// ── quasi_newton/{bfgs,lbfgs}.rs ──────────────────────────────────────────
pub fn bfgs(p: &dyn Problem, x: &mut [f64], ws: &mut Workspace, b: &Budget) -> Result<SolveStats>;
pub fn lbfgs(p: &dyn Problem, x: &mut [f64], memory: usize,
             ws: &mut Workspace, b: &Budget) -> Result<SolveStats>;

// ── constrained/active_set.rs ─────────────────────────────────────────────
pub struct ActiveSet { pub active: BitSet }
pub fn active_set_solve(p: &dyn Problem, ineq: &[&dyn Inequality], x: &mut [f64],
                        ws: &mut Workspace, b: &Budget) -> Result<SolveStats>;
// ── constrained/augmented_lagrangian.rs ───────────────────────────────────
pub struct AlOptions { /* множители, штрафы, внешние итерации */ }
pub fn augmented_lagrangian(p: &dyn Problem, ineq: &[&dyn Inequality], x: &mut [f64],
                            opt: &AlOptions, b: &Budget) -> Result<SolveStats>;
// ── constrained/priorities.rs — жёсткие > мягкие > «держать на месте» ─────
pub enum PriorityKind { Hard, Soft, StayPut }
pub struct PriorityLevel { pub kind: PriorityKind, pub problem: Box<dyn Problem> }
pub fn lexicographic(levels: &[PriorityLevel], x: &mut [f64],
                     ws: &mut Workspace, b: &Budget) -> Result<SolveStats>;

// ── homotopy/continuation.rs ──────────────────────────────────────────────
pub struct HomotopyOptions { pub max_steps: u32, pub ds0: f64, pub ds_min: f64 }
pub fn continuation(start: &dyn Problem, target: &dyn Problem, x: &mut [f64],
                    opt: &HomotopyOptions, b: &Budget) -> Result<SolveStats>;
// ── homotopy/path_tracking.rs ─────────────────────────────────────────────
pub struct PathTracker { pub s: f64, pub ds: f64 }
impl PathTracker { pub fn predict(&mut self, tangent: &mut [f64]);
                   pub fn correct(&mut self, p: &dyn Problem, x: &mut [f64]) -> Result<u32>;
                   pub fn adapt_step(&mut self, ok: bool, iters: u32); }

// ── line_search.rs ────────────────────────────────────────────────────────
pub fn armijo_backtracking(cost: &dyn Fn(&[f64]) -> f64, x: &[f64], d: &[f64], a0: f64) -> f64;
pub fn wolfe(cost: &dyn Fn(&[f64]) -> f64, grad: &dyn Fn(&[f64], &mut [f64]),
           x: &[f64], d: &[f64]) -> Result<f64>;

// ── scaling.rs ────────────────────────────────────────────────────────────
pub struct Scaling { pub dr: Vec<f64>, pub dc: Vec<f64> }
pub fn compute_scaling(p: &dyn Problem, x: &[f64]) -> Scaling;
impl Scaling { pub fn scale_residual(&self, r: &mut [f64]);
               pub fn scale_jacobian(&self, j: &mut Csr);
               pub fn unscale_step(&self, dx: &mut [f64]); }

// ── convergence.rs ────────────────────────────────────────────────────────
pub struct Criteria { pub residual_abs: f64, pub residual_rel: f64,
                     pub step_rel: f64, pub gradient_abs: f64 }
pub enum Converged { Residual, Step, Gradient, Stationary }
pub struct IterState { pub residual: f64, pub prev_residual: f64, pub step: f64, pub gradient: f64 }
pub fn check_convergence(s: &IterState, c: &Criteria) -> Option<Converged>;

// ── stagnation.rs ─────────────────────────────────────────────────────────
pub enum Stagnation { None, SlowProgress, Cycle, Diverging }
pub struct StagnationDetector { history: SmallVec<f64, 8>, x_hashes: SmallVec<u64, 8> }
impl StagnationDetector { pub fn observe(&mut self, cost: f64, x: &[f64]) -> Stagnation; }

// ── restart.rs ────────────────────────────────────────────────────────────
pub enum RestartPolicy { Perturb, HomotopyFromCurrent, AlternateStart }
pub fn perturbed_restart(x: &mut [f64], scale: f64, dirs: &[f64], seed: u64);

// ── linear.rs — выбор линейного решателя для шага ─────────────────────────
pub enum LinearSolver { Dense(DenseKind), SparseChol(Arc<SymbolicChol>),
                       SparseQr(Arc<SparseQr>), Iterative(IterOptions) }
pub struct StepInfo { /* норма шага, использованный решатель, оценка ранга */ }
pub fn choose_linear_solver(p: &Pattern, n: usize, m: usize, condition: f64,
                            cache: &mut SymbolicCache) -> Result<LinearSolver>;
pub fn solve_step(ls: &LinearSolver, j: &Csr, r: &[f64], lambda: f64,
                  dx: &mut [f64]) -> Result<StepInfo>;
```