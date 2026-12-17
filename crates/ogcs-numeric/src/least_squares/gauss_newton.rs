// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/least_squares/gauss_newton.rs
// Назначение: метод Гаусса–Ньютона с ранг-безопасным шагом RRQR.
// Purpose   : Gauss–Newton with a rank-safe RRQR step.
//
// Математика: MATH.md §12.2 ((JᵀJ)δ = −JᵀF), §9 (RRQR), §12.10 (Армихо), §12.12
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{Budget, Result, SolveStatus};

use crate::convergence::{check_convergence, default_criteria, IterState};
use crate::least_squares::levenberg_marquardt::{finish, LM_MAX_ITERS};
use crate::line_search::armijo_backtracking;
use crate::linear::{solve_dense, DenseKind, LinScratch};
use crate::problem::{
    clamp, cost, dims, eval, exhausted, norm2, norm_inf, rel_step, stats, Problem, SolveStats,
    BUDGET_CHECK_EVERY,
};
use crate::workspace::{assemble, tspmv, Workspace};

/// Метод Гаусса–Ньютона. / The Gauss–Newton method.
///
/// # Математика / Math
/// `MATH.md` §12.2: `(JᵀJ)δ = −JᵀF`; ранг определяется RRQR (`MATH.md` §9), не LU.
/// `MATH.md` §12.2: `(JᵀJ)δ = −JᵀF`; the rank is determined by RRQR (`MATH.md` §9), not LU.
///
/// # Единицы / Units
/// Сходимость — в исходных величинах; допуски по умолчанию из `MATH.md` §20.
/// Convergence is unscaled; default tolerances come from `MATH.md` §20.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей или NaN; `Numerical` — отказ разложения.
/// `InvalidModel` — dimension mismatch or NaN; `Numerical` — decomposition failure.
///
/// # Сложность / Complexity
/// O(iters · (nnz + k³)) для малых блоков, иначе итерационный шаг; без рекурсии.
/// O(iters · (nnz + k³)) for small blocks, otherwise an iterative step; non-recursive.
pub fn gauss_newton(
    p: &dyn Problem,
    x: &mut [f64],
    ws: &mut Workspace,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if n == 0 {
        return Ok(stats(0, 0.0, 0.0, 0, SolveStatus::Solved));
    }
    ws.x.clear();
    ws.x.extend_from_slice(x);
    ws.r.resize(m, 0.0);
    ws.dx.resize(n, 0.0);
    ws.g.resize(n, 0.0);
    ws.trial.resize(n, 0.0);

    let mut scratch = LinScratch::new(m, n);
    let mut order: Vec<usize> = Vec::new();
    let mut ls_r: Vec<f64> = vec![0.0; m];
    let mut best: Vec<f64> = x.to_vec();
    let mut best_cost = f64::INFINITY;
    let crit = default_criteria();
    let budget_iters = u32::try_from(b.max_iters).unwrap_or(u32::MAX);
    let limit = LM_MAX_ITERS.min(budget_iters);
    let mut it: u32 = 0;
    let mut fact: u32 = 0;
    let mut prev = f64::INFINITY;
    let mut step = 0.0;

    let status = loop {
        if it % BUDGET_CHECK_EVERY == 0 && exhausted(b, it) {
            break SolveStatus::Timeout;
        }
        if it >= limit {
            break SolveStatus::Timeout;
        }
        eval(p, &ws.x, &mut ws.r)?;
        let rn = norm2(&ws.r);
        let f = cost(&ws.r);
        if f < best_cost {
            best_cost = f;
            best.copy_from_slice(&ws.x);
        }
        if rn <= crit.residual_abs {
            break SolveStatus::Solved;
        }
        let state = IterState {
            residual: rn,
            prev_residual: prev,
            step,
            gradient: norm_inf(&ws.g),
        };
        if it > 0 && check_convergence(&state, &crit).is_some() {
            break SolveStatus::Solved;
        }
        let x_now = std::mem::take(&mut ws.x);
        let asm = assemble(p, &x_now, ws, &mut order);
        ws.x = x_now;
        asm?;
        tspmv(&ws.csr, &ws.r, &mut ws.g);
        solve_dense(DenseKind::Rrqr, &ws.csr, &ws.r, &mut ws.dx, &mut scratch)?;
        fact = fact.saturating_add(1);
        let alpha = {
            let mut cost_fn = |xt: &[f64]| -> f64 {
                if p.residuals(xt, &mut ls_r).is_err() {
                    return f64::INFINITY;
                }
                cost(&ls_r)
            };
            armijo_backtracking(&mut cost_fn, &ws.x, &ws.dx, 1.0)
        };
        step = rel_step(&ws.dx, &ws.x) * alpha;
        for i in 0..n {
            let d = alpha * ws.dx.get(i).copied().unwrap_or(0.0);
            if let Some(v) = ws.x.get_mut(i) {
                *v += d;
            }
        }
        clamp(&mut ws.x, p.bounds());
        prev = rn;
        it = it.saturating_add(1);
    };
    finish(p, x, ws, &best, status, it, step, fact)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture};

    #[test]
    fn overdetermined_block_reaches_least_squares_solution() {
        let p = Fixture::over();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        gauss_newton(&p, &mut x, &mut ws, &budget(100)).unwrap();
        assert!((x[0] - 2.0).abs() <= 1.0e-8);
    }

    #[test]
    fn square_block_converges() {
        let p = Fixture::square();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = gauss_newton(&p, &mut x, &mut ws, &budget(100)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
    }

    #[test]
    fn budget_exhaustion_returns_best_partial() {
        let p = Fixture::nonlinear();
        let mut x = p.start(40.0);
        let mut ws = p.ws();
        let s = gauss_newton(&p, &mut x, &mut ws, &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn rank_deficient_block_stays_finite() {
        let p = Fixture::singular();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let _ = gauss_newton(&p, &mut x, &mut ws, &budget(30));
        assert!(x.iter().all(|v| v.is_finite()));
    }
}
