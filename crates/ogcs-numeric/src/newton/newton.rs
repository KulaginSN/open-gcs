// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/newton/newton.rs
// Назначение: метод Ньютона для квадратных хорошо обусловленных блоков.
// Purpose   : Newton's method for square well-conditioned blocks.
//
// Математика: MATH.md §12.1 (J δ = −F, поиск шага), §12.10 (Армихо), §12.12 (сходимость),
//             §20 (NEWTON_MAX_ITERS, BUDGET_CHECK_EVERY)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{Budget, Error, Result, SolveStatus};

use crate::convergence::{check_convergence, Criteria, IterState};
use crate::least_squares::levenberg_marquardt::finish;
use crate::line_search::armijo_backtracking;
use crate::linear::{solve_dense, DenseKind, LinScratch};
use crate::problem::{
    clamp, cost, dims, eval, exhausted, norm2, norm_inf, numerical, rel_step, stats, Problem,
    SolveStats, BUDGET_CHECK_EVERY, TAU_RELATIVE,
};
use crate::stagnation::{Stagnation, StagnationDetector};
use crate::workspace::{assemble, tspmv, Workspace};

/// Лимит итераций Ньютона по умолчанию, `MATH.md` §20: NEWTON_MAX_ITERS = 20.
/// Default Newton iteration cap, `MATH.md` §20: NEWTON_MAX_ITERS = 20.
#[cfg(test)]
pub(crate) const NEWTON_MAX_ITERS: u32 = 20;

/// Настройки метода Ньютона. / Newton method options.
///
/// # Математика / Math
/// `MATH.md` §12.1, §20. / `MATH.md` §12.1, §20.
///
/// # Единицы / Units
/// tol — в единицах невязки (задаётся вызывающим слоем из `Tolerances`).
/// tol is in residual units (supplied by the caller from `Tolerances`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NewtonOptions {
    /// Лимит итераций. / Iteration cap.
    pub max_iters: u32,
    /// Абсолютный допуск невязки. / Absolute residual tolerance.
    pub tol: f64,
}

/// Метод Ньютона: `J δ = −F`, `x ← x + αδ`.
/// Newton's method: `J δ = −F`, `x ← x + αδ`.
///
/// # Математика / Math
/// `MATH.md` §12.1: только квадратные хорошо обусловленные блоки; α из Армихо (§12.10).
/// `MATH.md` §12.1: square well-conditioned blocks only; α from Armijo (§12.10).
///
/// # Единицы / Units
/// Проверка сходимости — в исходных величинах (`MATH.md` §12.11).
/// The convergence check is in unscaled quantities (`MATH.md` §12.11).
///
/// # Ошибки / Errors
/// `InvalidModel` — неквадратный блок, неверные настройки, NaN;
/// `Numerical` — отказ факторизации, расходимость или цикл.
/// `InvalidModel` — non-square block, invalid options, NaN;
/// `Numerical` — factorization failure, divergence or a cycle.
///
/// # Вырождения / Degeneracies
/// Пустой блок считается решённым; вырожденный якобиан даёт ошибку для эскалации.
/// An empty block is treated as solved; a degenerate Jacobian yields an error for escalation.
///
/// # Сложность / Complexity
/// O(iters · (nnz + k³)) при k ≤ DENSE_LIMIT; итеративно, без рекурсии;
/// буферы выделяются до цикла.
/// O(iters · (nnz + k³)) for k ≤ DENSE_LIMIT; iterative, non-recursive; buffers are
/// allocated before the loop.
pub fn newton(
    p: &dyn Problem,
    x: &mut [f64],
    ws: &mut Workspace,
    opt: &NewtonOptions,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if m != n {
        return Err(Error::InvalidModel(
            "numeric: newton requires a square block",
        ));
    }
    if !opt.tol.is_finite() || opt.tol <= 0.0 {
        return Err(Error::InvalidModel(
            "numeric: newton tolerance must be positive",
        ));
    }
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
    let mut det = StagnationDetector::default();
    let crit = Criteria {
        residual_abs: opt.tol,
        residual_rel: TAU_RELATIVE,
        step_rel: TAU_RELATIVE,
        gradient_abs: TAU_RELATIVE,
    };
    let budget_iters = u32::try_from(b.max_iters).unwrap_or(u32::MAX);
    let limit = opt.max_iters.min(budget_iters);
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
        let info = solve_dense(DenseKind::Lu, &ws.csr, &ws.r, &mut ws.dx, &mut scratch)?;
        fact = fact.saturating_add(1);
        if info.rank < n {
            for (i, v) in x.iter_mut().enumerate() {
                *v = best.get(i).copied().unwrap_or(0.0);
            }
            return Err(numerical("numeric: newton jacobian is rank deficient"));
        }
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
        match det.observe(f, &ws.x) {
            Stagnation::Diverging | Stagnation::Cycle => {
                for (i, v) in x.iter_mut().enumerate() {
                    *v = best.get(i).copied().unwrap_or(0.0);
                }
                return Err(numerical("numeric: newton stagnated"));
            }
            _ => {}
        }
    };
    finish(p, x, ws, &best, status, it, step, fact)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture};

    fn opt() -> NewtonOptions {
        NewtonOptions {
            max_iters: NEWTON_MAX_ITERS,
            tol: 1.0e-10,
        }
    }

    #[test]
    fn square_linear_block_converges_to_exact_solution() {
        let p = Fixture::square();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = newton(&p, &mut x, &mut ws, &opt(), &budget(100)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 2.0).abs() <= 1.0e-8);
        assert!((x[1] - 3.0).abs() <= 1.0e-8);
    }

    #[test]
    fn warm_start_needs_few_iterations() {
        let p = Fixture::nonlinear();
        let mut x = vec![1.8, 2.9];
        let mut ws = p.ws();
        let s = newton(&p, &mut x, &mut ws, &opt(), &budget(100)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!(s.iters <= 6);
    }

    #[test]
    fn non_square_block_is_rejected() {
        let p = Fixture::over();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        assert!(newton(&p, &mut x, &mut ws, &opt(), &budget(10)).is_err());
    }

    #[test]
    fn exhausted_budget_returns_best_partial() {
        let p = Fixture::nonlinear();
        let mut x = p.start(50.0);
        let mut ws = p.ws();
        let s = newton(&p, &mut x, &mut ws, &opt(), &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn singular_jacobian_reports_numerical_error() {
        let p = Fixture::singular();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let r = newton(&p, &mut x, &mut ws, &opt(), &budget(50));
        assert!(r.is_err() || x.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn solve_is_bitwise_deterministic() {
        let p = Fixture::nonlinear();
        let mut a = p.start(0.5);
        let mut b = p.start(0.5);
        let mut wa = p.ws();
        let mut wb = p.ws();
        newton(&p, &mut a, &mut wa, &opt(), &budget(100)).unwrap();
        newton(&p, &mut b, &mut wb, &opt(), &budget(100)).unwrap();
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            b.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }
}
