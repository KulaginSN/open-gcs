# ogcs-testkit — инфраструктура тестирования

Уровень 8 (тестовый).

## 1. Назначение

Общая база для property-based, метаморфических, регрессионных и эталонных тестов:
генераторы случайных корректных эскизов и сборок (proptest), типовые модели,
независимый оракул невязок в повышенной точности, преобразования модели, не меняющие
ответ, сравнение с эталонами и специализированные проверки с допусками.

## 2. Граф зависимостей

```mermaid
flowchart TB
    tk["ogcs-testkit"] --> api["ogcs-api"]
    api --> solver["ogcs-solver"] --> branch["ogcs-branch"]
    api --> serde["ogcs-serde"] --> model["ogcs-model"]
    tk -.-> proptest["proptest"]

    integration["tests/integration"] -.-> tk
    metamorphic["tests/metamorphic"] -.-> tk
    determinism["tests/determinism"] -.-> tk
    regression["tests/regression"] -.-> tk
```

## 3. Структура

```
ogcs-testkit/src/
├── lib.rs
├── generators.rs
├── fixtures.rs
├── oracle.rs
├── metamorphic.rs
├── golden.rs
└── assert.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{ConstraintId, EntityId};
use ogcs_math::Vec2;
use ogcs_model::Model;
use ogcs_solver::SolveResult;
use ogcs_branch::BranchSignature;
use proptest::strategy::Strategy;

// ── generators.rs — случайные корректные модели ───────────────────────────
pub fn arbitrary_sketch(max_entities: usize) -> impl Strategy<Value = Model>;
pub fn well_constrained_sketch(n: usize) -> impl Strategy<Value = Model>;
pub fn arbitrary_assembly(max_bodies: usize) -> impl Strategy<Value = Model>;

// ── fixtures.rs — типовые модели ──────────────────────────────────────────
pub fn triangle_345() -> Model;
pub fn four_bar_linkage() -> Model;
pub fn redundant_parallel() -> Model;
pub fn pathological_zero_length() -> Model;

// ── oracle.rs — независимая проверка в повышенной точности ────────────────
pub struct OracleReport { pub max_residual: f64, pub per_constraint: Vec<(ConstraintId, f64)> }
pub fn residual_norm_high_precision(m: &Model, x: &[f64]) -> f64;
pub fn verify_solution(m: &Model, x: &[f64], tol: f64) -> OracleReport;

// ── metamorphic.rs — преобразования, не меняющие ответ ────────────────────
pub fn rotate(m: &Model, a: f64) -> Model;
pub fn translate(m: &Model, d: Vec2) -> Model;
pub fn scale(m: &Model, k: f64) -> Model;
pub fn permute_constraints(m: &Model, seed: u64) -> Model;

// ── golden.rs ─────────────────────────────────────────────────────────────
pub fn assert_matches_golden(name: &str, res: &SolveResult, tol: f64);
pub fn update_golden(name: &str, res: &SolveResult);      // только по флагу

// ── assert.rs ─────────────────────────────────────────────────────────────
pub fn assert_residuals_below(m: &Model, x: &[f64], tol: f64);
pub fn assert_dof(m: &Model, expected: i32);
pub fn assert_branch_preserved(a: &BranchSignature, b: &BranchSignature);
pub fn assert_bitwise_deterministic(r1: &SolveResult, r2: &SolveResult);
```