// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/pipeline.rs
// Назначение: конвейер стадий решения и контекст прохода.
// Purpose   : the solution stage pipeline and the pass context.
//
// Математика: MATH.md §19 (бюджеты), §20 (BUDGET_CHECK_EVERY); ARCHITECTURE.md §7
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `SolveCtx` заморожен контрактом и не содержит `Settings`/`CancellationToken`,
// поэтому сконфигурированный конвейер (`Pipeline::configured`, приватный) несёт их
// в приватных стадиях; публичный `default_pipeline` использует значения по умолчанию.
// Assumption: `SolveCtx` is frozen by the contract and carries no `Settings` /
// `CancellationToken`, so the configured pipeline (`Pipeline::configured`, private)
// holds them in private stages; the public `default_pipeline` uses defaults.

use std::sync::Arc;

use ogcs_core::{Budget, CancellationToken, Error, Result, SolveStatus, Tolerances};
use ogcs_decompose::Decomposition;
use ogcs_geometry::ParamLayout;
use ogcs_model::Snapshot;
use ogcs_planner::Plan;

use crate::result::SolveResult;
use crate::settings::Settings;

/// Период проверки бюджета. / Budget check period.
/// `MATH.md` §20: `BUDGET_CHECK_EVERY = 16`.
pub(crate) const BUDGET_CHECK_EVERY: u32 = 16;

/// Контекст одного прохода решения. / Context of a single solution pass.
///
/// # Единицы / Units
/// `scale` — характерный масштаб модели; `tol` привязаны к нему (`MATH.md` §1).
/// `scale` is the characteristic model scale; `tol` are tied to it (`MATH.md` §1).
pub struct SolveCtx<'a> {
    /// CoW-снимок модели. / CoW model snapshot.
    pub snapshot: &'a Snapshot,
    /// Модель прохода (дешёвая копия снимка: записи разделяются через `Arc`).
    /// The pass model (a cheap snapshot copy: records are shared via `Arc`).
    pub model: ogcs_model::Model,
    /// Раскладка переменных. / Variable layout.
    pub layout: ParamLayout,
    /// Характерный масштаб. / Characteristic scale.
    pub scale: f64,
    /// Допуски профиля. / Profile tolerances.
    pub tol: Tolerances,
    /// Текущее состояние параметров. / Current parameter state.
    pub x: Vec<f64>,
    /// Эталонное состояние для подписи «до» (`None` — стартовое состояние).
    /// Reference state for the "before" signature (`None` — the start state).
    pub reference: Option<Vec<f64>>,
    /// Декомпозиция, если получена. / Decomposition, if available.
    pub dec: Option<Arc<Decomposition>>,
    /// План, если получен. / Plan, if available.
    pub plan: Option<Arc<Plan>>,
    /// Накапливаемый результат. / Accumulated result.
    pub result: SolveResult,
    /// Бюджет прохода. / Pass budget.
    pub budget: &'a Budget,
}

/// Исход стадии. / Stage outcome.
///
/// # Ошибки / Errors
/// `Abort` несёт типизированную ошибку `ogcs_core::Error`.
/// `Abort` carries a typed `ogcs_core::Error`.
pub enum StageOutcome {
    /// Перейти к следующей стадии. / Proceed to the next stage.
    Continue,
    /// Завершить конвейер без ошибки. / Finish the pipeline without an error.
    ShortCircuit,
    /// Прервать конвейер с ошибкой. / Abort the pipeline with an error.
    Abort(Error),
}

/// Стадия конвейера. / Pipeline stage.
///
/// # Ошибки / Errors
/// Реализации возвращают только `ogcs_core::Error`.
/// Implementations return only `ogcs_core::Error`.
pub trait Stage {
    /// Имя стадии для диагностики. / Stage name for diagnostics.
    fn name(&self) -> &'static str;

    /// Выполнить стадию. / Run the stage.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — рассогласование контекста; `BudgetExceeded`, `Cancelled`.
    /// `InvalidModel` — context mismatch; `BudgetExceeded`, `Cancelled`.
    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome>;
}

/// Конвейер стадий. / Stage pipeline.
///
/// # Сложность / Complexity
/// O(числа стадий); обход итеративный, без рекурсии.
/// O(number of stages); iterative traversal, no recursion.
pub struct Pipeline {
    stages: Vec<Box<dyn Stage>>,
}

impl Pipeline {
    /// Конвейер по умолчанию: Prepare → Analyze → Decompose → Plan → Execute →
    /// Verify → Report. Стадия Commit вызывается отдельно с `&mut Model`.
    /// Default pipeline: Prepare → Analyze → Decompose → Plan → Execute → Verify →
    /// Report. The Commit stage is invoked separately with `&mut Model`.
    pub fn default_pipeline() -> Self {
        Self {
            stages: vec![
                Box::new(crate::prepare_stage::Prepare),
                Box::new(crate::analyze_stage::Analyze),
                Box::new(crate::decompose_stage::Decompose),
                Box::new(crate::plan_stage::PlanStage),
                Box::new(crate::execute_stage::Execute),
                Box::new(VerifyStage {
                    verify_branches: true,
                }),
                Box::new(ReportStage),
            ],
        }
    }

    /// Конвейер с настройками и токеном отмены (внутренний).
    /// Pipeline with settings and a cancellation token (internal).
    pub(crate) fn configured(settings: Settings, token: CancellationToken) -> Self {
        let verify_branches = settings.verify_branches;
        Self {
            stages: vec![
                Box::new(crate::prepare_stage::Prepare),
                Box::new(crate::analyze_stage::Analyze),
                Box::new(crate::decompose_stage::Decompose),
                Box::new(crate::plan_stage::PlanStage),
                Box::new(ExecuteConfigured { settings, token }),
                Box::new(VerifyStage { verify_branches }),
                Box::new(ReportStage),
            ],
        }
    }

    /// Прогнать все стадии по порядку. / Run all stages in order.
    ///
    /// # Ошибки / Errors
    /// `BudgetExceeded` — исчерпан лимит стадий; `Cancelled` — отмена;
    /// прочие ошибки пробрасываются из стадий.
    /// `BudgetExceeded` — the stage limit is exhausted; `Cancelled` — cancellation;
    /// other errors are propagated from stages.
    ///
    /// # Сложность / Complexity
    /// O(числа стадий), без рекурсии. / O(number of stages), no recursion.
    pub fn run(&self, ctx: &mut SolveCtx) -> Result<()> {
        let mut it: u32 = 0;
        for stage in self.stages.iter() {
            check_budget(ctx.budget, it)?;
            it = it.saturating_add(1);
            match stage.run(ctx)? {
                StageOutcome::Continue => {}
                StageOutcome::ShortCircuit => break,
                StageOutcome::Abort(e) => return Err(e),
            }
        }
        Ok(())
    }
}

/// Проверка лимита бюджета. / Budget limit check.
///
/// # Математика / Math
/// `MATH.md` §20: `BUDGET_CHECK_EVERY`; время недоступно без `Clock` в контракте,
/// соблюдается лимит итераций `Budget::max_iters`.
/// `MATH.md` §20: `BUDGET_CHECK_EVERY`; time is unavailable without a `Clock` in the
/// contract, the `Budget::max_iters` limit is enforced.
#[allow(clippy::manual_is_multiple_of)]
pub(crate) fn check_budget(b: &Budget, it: u32) -> Result<()> {
    // MSRV 1.80: `u32::is_multiple_of` стабилизирован только в 1.87.
    // MSRV 1.80: `u32::is_multiple_of` is only stable since 1.87.
    if it % BUDGET_CHECK_EVERY == 0 && u64::from(it) >= b.max_iters as u64 {
        return Err(Error::BudgetExceeded);
    }
    Ok(())
}

/// Проверка сигнала отмены. / Cancellation check.
pub(crate) fn check_token(token: &CancellationToken) -> Result<()> {
    if token.is_cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(())
}

/// Стадия независимой проверки. / Independent verification stage.
struct VerifyStage {
    verify_branches: bool,
}

impl Stage for VerifyStage {
    fn name(&self) -> &'static str {
        "verify"
    }

    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome> {
        let report = crate::verify_stage::verify_with(ctx, self.verify_branches)?;
        if !report.ok {
            let timeout = ctx
                .result
                .blocks
                .iter()
                .any(|b| matches!(b.status, SolveStatus::Timeout));
            ctx.result.status = if timeout {
                SolveStatus::Timeout
            } else {
                SolveStatus::PartiallySolved
            };
        }
        Ok(StageOutcome::Continue)
    }
}

/// Стадия отчёта: фиксация состояния, подписи и статусов.
/// Report stage: fixing the state, signature and statuses.
struct ReportStage;

impl Stage for ReportStage {
    fn name(&self) -> &'static str {
        "report"
    }

    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome> {
        ctx.result.x.clear();
        ctx.result.x.extend_from_slice(&ctx.x);
        ctx.result.signature = crate::verify_stage::signature_of(&ctx.model, &ctx.layout, &ctx.x)?;
        let mut status = SolveStatus::Solved;
        for b in ctx.result.blocks.iter() {
            if matches!(b.status, SolveStatus::Timeout) {
                status = SolveStatus::Timeout;
                break;
            }
            if !matches!(b.status, SolveStatus::Solved) {
                status = SolveStatus::PartiallySolved;
            }
        }
        if matches!(ctx.result.status, SolveStatus::Timeout) {
            status = SolveStatus::Timeout;
        } else if matches!(ctx.result.status, SolveStatus::PartiallySolved)
            && matches!(status, SolveStatus::Solved)
        {
            status = SolveStatus::PartiallySolved;
        }
        ctx.result.status = status;
        Ok(StageOutcome::Continue)
    }
}

/// Стадия исполнения с настройками движка. / Execution stage with engine settings.
struct ExecuteConfigured {
    settings: Settings,
    token: CancellationToken,
}

impl Stage for ExecuteConfigured {
    fn name(&self) -> &'static str {
        "execute"
    }

    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome> {
        let plan = match ctx.plan.as_ref() {
            Some(p) => Arc::clone(p),
            None => {
                return Ok(StageOutcome::Abort(Error::InvalidModel(
                    "solver: plan is missing",
                )))
            }
        };
        crate::parallel::execute_waves_inner(
            &plan,
            ctx,
            self.settings.threads,
            &self.settings,
            &self.token,
        )?;
        Ok(StageOutcome::Continue)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_guard_stops_at_limit() {
        let b = Budget {
            deadline_us: None,
            max_iters: 16,
            max_memory: usize::MAX,
        };
        assert!(check_budget(&b, 0).is_ok());
        assert!(check_budget(&b, 16).is_err());
    }

    #[test]
    fn cancelled_token_is_reported() {
        let t = CancellationToken::default();
        t.cancel();
        assert!(matches!(check_token(&t), Err(Error::Cancelled)));
    }

    #[test]
    fn default_pipeline_has_stages() {
        let p = Pipeline::default_pipeline();
        assert!(!p.stages.is_empty());
        assert_eq!(p.stages[0].name(), "prepare");
    }
}
