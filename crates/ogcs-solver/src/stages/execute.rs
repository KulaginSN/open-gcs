// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/stages/execute.rs
// Назначение: исполнение волн плана лестницей стратегий.
// Purpose   : execution of plan waves through the strategy ladder.
//
// Математика: MATH.md §12 (методы), §19 (бюджеты); ARCHITECTURE.md §8, §10
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: публичная стадия не имеет доступа к `Settings` (контекст заморожен),
// поэтому исполняет однопоточный детерминированный путь; движок использует
// сконфигурированную стадию с настройками и токеном отмены.
// Assumption: the public stage has no access to `Settings` (the context is frozen),
// so it runs the single-threaded deterministic path; the engine uses a configured
// stage carrying settings and a cancellation token.

use ogcs_core::Error;

use crate::pipeline::{SolveCtx, Stage, StageOutcome};

/// Стадия исполнения. / Execution stage.
pub struct Execute;

impl Stage for Execute {
    fn name(&self) -> &'static str {
        "execute"
    }

    /// # Ошибки / Errors
    /// `InvalidModel` — отсутствует план; ошибки блоков пробрасываются.
    /// `InvalidModel` — the plan is missing; block errors are propagated.
    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome, Error> {
        let plan = match ctx.plan.as_ref() {
            Some(p) => p.clone(),
            None => {
                return Ok(StageOutcome::Abort(Error::InvalidModel(
                    "solver: plan is missing",
                )))
            }
        };
        crate::parallel::execute_waves(&plan, ctx, 1)?;
        Ok(StageOutcome::Continue)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stage_name_is_stable() {
        assert_eq!(Execute.name(), "execute");
    }
}
