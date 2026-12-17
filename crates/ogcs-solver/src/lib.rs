// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/lib.rs
// Назначение: точка входа оркестратора; только объявления модулей и реэкспорты.
// Purpose   : orchestrator entry point; module declarations and re-exports only.
//
// Математика: MATH.md §12 (нелинейные методы), §13–§16 (анализ, ветви), §19–§20 (бюджеты)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Примечание: в дереве модуля нет `stages/mod.rs`, поэтому файлы каталога `stages/`
// подключаются атрибутами `#[path]` отсюда — лишних файлов не создаётся.
// Note: the module tree has no `stages/mod.rs`, so the files of `stages/` are attached
// via `#[path]` from here — no extra files are created.

#![forbid(unsafe_code)]
#![doc = "Оркестратор решения OGCS: девять стадий, кэши, лестница стратегий."]
#![doc = "OGCS solution orchestrator: nine stages, caches, strategy ladder."]

#[path = "stages/analyze.rs"]
mod analyze_stage;
#[path = "stages/commit.rs"]
mod commit_stage;
#[path = "stages/decompose.rs"]
mod decompose_stage;
mod engine;
#[path = "stages/execute.rs"]
mod execute_stage;
mod fallback;
mod incremental;
mod parallel;
mod partial;
mod pipeline;
#[path = "stages/plan.rs"]
mod plan_stage;
#[path = "stages/prepare.rs"]
mod prepare_stage;
mod result;
mod settings;
#[path = "stages/verify.rs"]
mod verify_stage;
mod warm_start;

pub use crate::analyze_stage::Analyze;
pub use crate::commit_stage::commit;
pub use crate::decompose_stage::Decompose;
pub use crate::engine::{Caches, Engine};
pub use crate::execute_stage::Execute;
pub use crate::fallback::{BlockCtx, StrategyLadder};
pub use crate::incremental::{compute_dirty, DirtySet};
pub use crate::parallel::{execute_waves, merge_deterministic};
pub use crate::partial::{apply_partial, PartialReport};
pub use crate::pipeline::{Pipeline, SolveCtx, Stage, StageOutcome};
pub use crate::plan_stage::PlanStage;
pub use crate::prepare_stage::{prepare, Prepare};
pub use crate::result::{BlockResult, SolveResult};
pub use crate::settings::{Profile, Settings};
pub use crate::verify_stage::{verify, VerifyReport};
pub use crate::warm_start::{extrapolate, warm_start};
