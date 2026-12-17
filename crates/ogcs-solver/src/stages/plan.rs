// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/stages/plan.rs
// Назначение: построение или переиспользование плана исполнения.
// Purpose   : building or reusing the execution plan.
//
// Математика: MATH.md §19 (стоимость методов); ARCHITECTURE.md §9 (кэш плана)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: свободная функция `ogcs_planner::build_plan(m, dec, a)` принята по
// аналогии с `structural_decompose`; контракт планировщика не прислан.
// Assumption: the free function `ogcs_planner::build_plan(m, dec, a)` is taken by
// analogy with `structural_decompose`; the planner contract was not provided.

use std::sync::Arc;

use ogcs_core::Error;
use ogcs_planner::build_plan;

use crate::pipeline::{Stage, StageOutcome, SolveCtx};

/// Стадия планирования. / Planning stage.
pub struct PlanStage;

impl Stage for PlanStage {
    fn name(&self) -> &'static str {
        "plan"
    }

    /// # Ошибки / Errors
    /// `InvalidModel` — отсутствует декомпозиция или план не построён.
    /// `InvalidModel` — the decomposition is missing or the plan cannot be built.
    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome, Error> {
        if ctx.plan.is_none() {
            let dec = match ctx.dec.as_ref() {
                Some(d) => Arc::clone(d),
                None => {
                    return Ok(StageOutcome::Abort(Error::InvalidModel(
                        "solver: decomposition is missing",
                    )))
                }
            };
            let plan = build_plan(&ctx.model, &dec, &ctx.result.analysis)?;
            ctx.plan = Some(Arc::new(plan));
        }
        Ok(StageOutcome::Continue)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stage_name_is_stable() {
        assert_eq!(PlanStage.name(), "plan");
    }
}
