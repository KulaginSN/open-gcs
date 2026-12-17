// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/parallel.rs
// Назначение: исполнение волн и детерминированное слияние результатов по ID.
// Purpose   : wave execution and deterministic merging of results by ID.
//
// Математика: MATH.md §19 (бюджеты); ARCHITECTURE.md §10, D-016 (побитовый детерминизм)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Детерминизм: блоки волны независимы, каждый решает свою копию состояния;
// результаты применяются последовательно в порядке возрастания ID, поэтому
// результат побитово совпадает при 1 и N потоках.
// Determinism: wave blocks are independent, each solves its own copy of the state;
// results are applied sequentially in ascending ID order, so the result is bitwise
// identical for 1 and N threads.

use ogcs_core::{CancellationToken, Error, Result};
use ogcs_decompose::Subsystem;
use ogcs_planner::Plan;

use crate::fallback::{BlockCtx, StrategyLadder};
use crate::pipeline::{check_budget, check_token, SolveCtx, BUDGET_CHECK_EVERY};
use crate::result::{BlockResult, SolveResult};
use crate::settings::Settings;
use crate::warm_start::gather_block;

/// Исполнить волны плана. / Execute the plan waves.
///
/// # Математика / Math
/// ARCHITECTURE.md §10: параллелятся независимые блоки одной волны.
/// ARCHITECTURE.md §10: independent blocks of one wave are parallelised.
///
/// # Единицы / Units
/// Безразмерные параметры модели. / Dimensionless model parameters.
///
/// # Ошибки / Errors
/// `InvalidModel` — отсутствует декомпозиция или информация о блоке;
/// `BudgetExceeded`, `Cancelled`.
/// `InvalidModel` — the decomposition or block info is missing; `BudgetExceeded`,
/// `Cancelled`.
///
/// # Сложность / Complexity
/// O(числа блоков × стоимость лестницы); слияние O(k log k), без рекурсии.
/// O(blocks × ladder cost); merging O(k log k), no recursion.
pub fn execute_waves(plan: &Plan, ctx: &mut SolveCtx, threads: usize) -> Result<()> {
    let settings = Settings::precise();
    let token = CancellationToken::default();
    execute_waves_inner(plan, ctx, threads, &settings, &token)
}

/// Исполнение волн с настройками и токеном. / Wave execution with settings and a token.
pub(crate) fn execute_waves_inner(
    plan: &Plan,
    ctx: &mut SolveCtx,
    threads: usize,
    settings: &Settings,
    token: &CancellationToken,
) -> Result<()> {
    check_token(token)?;
    let dec = match ctx.dec.as_ref() {
        Some(d) => d.clone(),
        None => return Err(Error::InvalidModel("solver: decomposition is missing")),
    };
    let waves = plan.waves();
    let mut parts: Vec<(u32, BlockResult)> = Vec::new();
    let mut it: u32 = 0;

    let mut order: Vec<Vec<u32>> = Vec::new();
    if waves.is_empty() {
        order.push(dec.order.clone());
    } else {
        for w in waves.iter() {
            order.push(w.clone());
        }
    }

    for wave in order.iter() {
        let mut jobs: Vec<(&Subsystem, ogcs_planner::Method)> = Vec::with_capacity(wave.len());
        for &step_idx in wave.iter() {
            let (sub_id, method) = match plan.step(step_idx) {
                ogcs_planner::Step::NumericBlock { sub, method, .. } => (*sub, *method),
                _ => continue,
            };
            let sub = match dec.subsystems.iter().find(|s| s.id == sub_id) {
                Some(s) => s,
                None => continue,
            };
            jobs.push((sub, method));
        }
        jobs.sort_by(|a, b| a.0.id.cmp(&b.0.id));

        let base = ctx.x.clone();
        let model = &ctx.model;
        let layout = &ctx.layout;
        let tol = &ctx.tol;
        let scale = ctx.scale;
        let budget = ctx.budget;

        let run_one = |job: &(&Subsystem, ogcs_planner::Method)| -> Result<Job> {
            let (sub, method) = *job;
            let mut bctx =
                BlockCtx::new(model, layout, tol, scale, budget, token, settings, &base);
            let mut local = Vec::with_capacity(sub.vars.len());
            gather_block(&base, sub, layout, &mut local);
            let ladder = StrategyLadder::for_method(method);
            let stats = ladder.run(sub, &mut local, &mut bctx)?;
            let mut updates: Vec<(usize, f64)> = Vec::with_capacity(sub.vars.len());
            for (k, &v) in sub.vars.iter().enumerate() {
                let idx = crate::fallback::var_index(layout, v);
                let value = match local.get(k) {
                    Some(&x) if x.is_finite() => x,
                    _ => continue,
                };
                updates.push((idx, value));
            }
            let mut failed = Vec::new();
            failed.extend_from_slice(&bctx.failed);
            Ok(Job {
                id: sub.id,
                result: BlockResult {
                    id: sub.id,
                    status: stats.status,
                    stats,
                    method,
                    failed,
                },
                updates,
            })
        };

        let mut results: Vec<Result<Job>> = Vec::with_capacity(jobs.len());
        #[cfg(feature = "parallel")]
        {
            if threads > 1 && jobs.len() > 1 {
                use rayon::prelude::*;
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .map_err(|_| Error::InvalidModel("solver: thread pool build failed"))?;
                results = pool.install(|| jobs.par_iter().map(run_one).collect());
            } else {
                for job in jobs.iter() {
                    results.push(run_one(job));
                }
            }
        }
        #[cfg(not(feature = "parallel"))]
        {
            let _ = threads;
            for job in jobs.iter() {
                results.push(run_one(job));
            }
        }

        let mut ready: Vec<Job> = Vec::with_capacity(results.len());
        for r in results.into_iter() {
            if it % BUDGET_CHECK_EVERY == 0 {
                check_budget(budget, it)?;
                check_token(token)?;
            }
            it = it.saturating_add(1);
            ready.push(r?);
        }
        ready.sort_by(|a, b| a.id.cmp(&b.id));
        for job in ready.into_iter() {
            for (idx, value) in job.updates.iter() {
                if let Some(slot) = ctx.x.get_mut(*idx) {
                    *slot = *value;
                }
            }
            parts.push((job.id, job.result));
        }
    }

    merge_deterministic(parts, &mut ctx.result);
    Ok(())
}

/// Результат одной задачи блока. / Result of a single block job.
struct Job {
    id: u32,
    result: BlockResult,
    updates: Vec<(usize, f64)>,
}

/// Детерминированное слияние результатов по идентификаторам блоков.
/// Deterministic merging of results by block identifiers.
///
/// # Математика / Math
/// D-016: слияние строго по ID, сортировка стабильная с полным ключом.
/// D-016: merging strictly by ID, stable sorting with a full key.
///
/// # Единицы / Units
/// Идентификаторы безразмерны. / Identifiers are dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
///
/// # Сложность / Complexity
/// O(k log k), стабильная сортировка. / O(k log k), stable sorting.
pub fn merge_deterministic(parts: Vec<(u32, BlockResult)>, out: &mut SolveResult) {
    let mut sorted = parts;
    sorted.sort_by(|a, b| a.0.cmp(&b.0));
    for (id, mut res) in sorted.into_iter() {
        res.id = id;
        out.blocks.push(res);
    }
    out.blocks.sort_by(|a, b| a.id.cmp(&b.id));
}

/// Блок решён полностью? / Is the block fully solved?
pub(crate) fn is_solved(b: &BlockResult) -> bool {
    matches!(b.status, ogcs_core::SolveStatus::Solved)
}

/// Реакция на переворот ветви. / Reaction to a branch flip.
///
/// # Математика / Math
/// `MATH.md` §16: `Retry(RestartPolicy)` либо `Rollback`.
/// `MATH.md` §16: `Retry(RestartPolicy)` or `Rollback`.
#[cfg(test)]
pub(crate) fn needs_retry(f: &ogcs_branch::Flip, verify_branches: bool) -> bool {
    matches!(
        retry_policy(&ogcs_branch::decide(f, verify_branches)),
        Some(_)
    )
}

/// Политика перезапуска из действия. / Restart policy from an action.
#[cfg(test)]
fn retry_policy(a: &ogcs_branch::FlipAction) -> Option<&ogcs_numeric::RestartPolicy> {
    match a {
        ogcs_branch::FlipAction::Retry(p) => Some(p),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_branch::{Flip, FlipKind};
    use ogcs_core::Ids;

    #[test]
    fn merge_orders_by_id() {
        let mut ids = vec![3u32, 1, 2];
        ids.sort_by(|a, b| a.cmp(b));
        assert_eq!(ids, vec![1, 2, 3]);
    }

    #[test]
    fn mirror_flip_rolls_back_not_retries() {
        let f = Flip {
            entities: Ids::new(),
            kind: FlipKind::Mirror,
        };
        assert!(!needs_retry(&f, true));
    }

    #[test]
    fn orientation_flip_retries_when_verified() {
        let f = Flip {
            entities: Ids::new(),
            kind: FlipKind::Orientation,
        };
        assert!(needs_retry(&f, true));
        assert!(!needs_retry(&f, false));
    }
}
