# ogcs-analysis — анализ определённости и диагностика

Уровень 4.

## 1. Назначение

Ответы на вопросы пользователя САПР: «почему не решается?», «что ещё не определено?»,
«какое ограничение лишнее?». Структурный и численный DOF, ранг якобиана, избыточность,
минимальное противоречивое подмножество (MUS), вырождения, свободные движения,
статусы сущностей, предложения и человекочитаемые объяснения.

Анализ двухуровневый: структурный (графовый) быстрый, но не видит численных совпадений;
численный точнее, но дороже. Структурный выполняется всегда, численный — только
на подозрительных блоках.

## 2. Граф зависимостей

```mermaid
flowchart TB
    ana["ogcs-analysis"] --> dec["ogcs-decompose"]
    ana --> sparse["ogcs-sparse"]
    dec --> graph1["ogcs-graph"] --> core["ogcs-core"]
    dec --> model["ogcs-model"] --> cons["ogcs-constraints"]
    sparse --> math["ogcs-math"] --> core

    planner["ogcs-planner"] -.-> ana
```

## 3. Структура

```
ogcs-analysis/src/
├── lib.rs
├── dof.rs
├── rank.rs
├── redundancy.rs
├── conflict.rs
├── degeneracy.rs
├── free_motions.rs
├── status_map.rs
├── suggestions.rs
└── explanation.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{Budget, DetMap, EntityId, ConstraintId, SketchId, EntityStatus,
                SolveStatus, Ids, Tolerances, Result};
use ogcs_math::DenseMat;
use ogcs_sparse::Csr;
use ogcs_geometry::ParamLayout;
use ogcs_constraints::{ConstraintKind, Degeneracy, EvalCtx};
use ogcs_model::Model;
use ogcs_decompose::Subsystem;
use ogcs_graph::DmDecomposition;

// ── dof.rs ────────────────────────────────────────────────────────────────
pub struct DofReport { pub total: usize, pub remaining: usize,
                      pub per_entity: DetMap<EntityId, i32>, pub per_sketch: DetMap<SketchId, i32> }
pub fn structural_dof(m: &Model, l: &ParamLayout) -> DofReport;   // быстро, всегда
pub fn numerical_dof(j: &Csr, tol: f64) -> usize;                 // точно, по подозрению

// ── rank.rs ───────────────────────────────────────────────────────────────
pub struct RankInfo { pub rank: usize, pub deficiency: usize,
                     pub cond_estimate: f64, pub dependent_rows: Vec<u32> }
pub fn block_rank(j: &Csr, small: Option<&DenseMat>, tol: f64) -> Result<RankInfo>;

// ── redundancy.rs — избыточные, но совместные ─────────────────────────────
pub fn find_redundant(sub: &Subsystem, j: &Csr, tol: f64) -> Result<Vec<ConstraintId>>;

// ── conflict.rs — MUS ─────────────────────────────────────────────────────
pub struct ConflictReport { pub mus: Vec<Vec<ConstraintId>>, pub residual: f64 }
pub fn minimal_conflict_set(sub: &Subsystem, ctx: &EvalCtx, m: &Model, b: &Budget)
    -> Result<ConflictReport>;
// Несовместность проверяется из детерминированно возмущённого состояния
// (сдвиг на долю ε_lin = τ_lin·scale): линейный критерий F ∉ range(J) локален
// и в стационарной точке нелинейной невязки (Perpendicular: cos θ при θ = 0)
// даёт ложный MUS. Плюс структурные MUS «та же пара сущностей — другое значение»
// (Distance/Coincident, Angle/Parallel/Perpendicular) без линеаризации.
fn quickxplain(cs: &[ConstraintId], ctx: &EvalCtx, b: &Budget) -> Result<Vec<ConstraintId>>;

// ── degeneracy.rs ─────────────────────────────────────────────────────────
pub fn scan_degeneracies(m: &Model, l: &ParamLayout, tol: &Tolerances) -> Vec<Degeneracy>;

// ── free_motions.rs — подсветка свободных движений в UI ───────────────────
pub enum MotionKind { Translation, Rotation, Scaling, Flex }
pub struct FreeMotion { pub direction: Vec<f64>, pub entities: Ids, pub kind: MotionKind }
pub fn free_motions(j: &Csr, l: &ParamLayout, tol: f64) -> Result<Vec<FreeMotion>>;

// ── status_map.rs ─────────────────────────────────────────────────────────
pub fn entity_statuses(m: &Model, dm: &DmDecomposition, rank: &RankInfo)
    -> DetMap<EntityId, EntityStatus>;

// ── suggestions.rs ────────────────────────────────────────────────────────
pub enum Suggestion { AddDimension { entities: Ids, kind: ConstraintKind },
                     RemoveConstraint(ConstraintId), RelaxToDriven(ConstraintId),
                     FixEntity(EntityId) }
pub fn suggest(m: &Model, a: &Analysis) -> Vec<Suggestion>;

// ── explanation.rs ────────────────────────────────────────────────────────
pub enum Severity { Info, Warning, Error }
pub struct ExplanationItem { pub text: String, pub refs: Vec<EntityId>, pub severity: Severity }
pub struct Explanation { pub summary: String, pub items: Vec<ExplanationItem> }
pub fn explain(status: SolveStatus, a: &Analysis, locale: &str) -> Explanation;

pub struct Analysis { pub dof: DofReport, pub rank: RankInfo, pub conflicts: ConflictReport,
                     pub redundant: Vec<ConstraintId>, pub degeneracies: Vec<Degeneracy>,
                     pub statuses: DetMap<EntityId, EntityStatus> }
```