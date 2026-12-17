// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/newton/damped.rs
// Назначение: демпфированный Ньютон — шаг Левенберга с поиском шага Армихо.
// Purpose   : damped Newton — a Levenberg-style damped step with Armijo line search.
//
// Математика: MATH.md §12.1 (демпфирование), §12.3 (λD), §12.10 (Армихо), §12.12
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: демпфирование применяется и к прямоугольным блокам (ближайший описанный
//            метод — LM §12.3); при отказе факторизации λ растёт, ν удваивается.
// Assumption: damping is also applied to rectangular blocks (the closest described method
//             is LM §12.3); on factorization failure λ grows and ν doubles.

use ogcs_core::{Budget, Error, Result, SolveStatus};

use crate::convergence::{check_convergence, Criteria, IterState};
use crate::least_squares::levenberg_marquardt::{finish, LM_LAMBDA0, LM_NU};
use crate::line_search::armijo_backtracking;
use crate::linear::{damped_normal_step, LinScratch};
use crate::problem::{
    clamp, cost, dims, eval, exhausted, norm2, norm_inf, numerical, rel_step, stats, Problem,
    SolveStats, BUDGET_CHECK_EVERY, EPS_GUARD, TAU_RELATIVE,
};
use crate::stagnation::{Stagnation, StagnationDetector};
use crate::workspace::{assemble, tspmv, Workspace};

/// Верхняя граница λ (умолчание, защита от бесконечного роста).
/// Upper bound of λ (a default guarding against unbounded growth).
const LAMBDA_MAX: f64 = 1.0e12;
/// Множитель уменьшения λ при успехе. / λ decrease factor on success.
const LAMBDA_DOWN: f64 = 0.5;

/// Демпфированный метод Ньютона. / The damped Newton method.
///
/// # Математика / Math
/// `MATH.md` §12.1 + §12.3: `(JᵀJ + λD)δ = −JᵀF`, `D = diag(JᵀJ)`, α из Армихо.
/// `MATH.md` §12.1 + §12.3: `(JᵀJ + λD)δ = −JᵀF`, `D = diag(JᵀJ)`, α from Armijo.
///
/// # Единицы / Units
/// Сходимость проверяется в исходных величинах. / Convergence is checked unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — неверные настройки или NaN; `Numerical` — расходимость,
/// исчерпание демпфирования.
/// `InvalidModel` — invalid options or NaN; `Numerical` — divergence, damping exhaustion.
///
/// # Сложность / Complexity
/// O(iters · (nnz + k³)) для малых блоков; итеративно, буферы вне цикла.
/// O(iters · (nnz + k³)) for small blocks; iterative, buffers outside the loop.
pub fn damped_newton(
    p: &dyn Problem,
    x: &mut [f64],
    ws: &mut Workspace,
    opt: &super::newton::NewtonOptions,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if !opt.tol.is_finite() || opt.tol <= 0.0 {
        return Err(Error::InvalidModel(
            "numeric: damped newton tolerance must be positive",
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
    let mut lambda = LM_LAMBDA0;
    let mut nu = LM_NU;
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
        it = it.saturating_add(1);
        if damped_normal_step(&ws.csr, &ws.r, lambda, true, &mut ws.dx, &mut scratch).is_err() {
            lambda *= nu;
            nu *= LM_NU;
            if lambda > LAMBDA_MAX {
                for (i, v) in x.iter_mut().enumerate() {
                    *v = best.get(i).copied().unwrap_or(0.0);
                }
                return Err(numerical("numeric: damped newton damping exhausted"));
            }
            continue;
        }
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
        eval(p, &ws.x, &mut ws.r)?;
        let f_new = cost(&ws.r);
        if f_new < f {
            lambda = (lambda * LAMBDA_DOWN).max(EPS_GUARD);
            nu = LM_NU;
        } else {
            lambda *= nu;
            nu *= LM_NU;
        }
        prev = rn;
        match det.observe(f_new, &ws.x) {
            Stagnation::Diverging => {
                for (i, v) in x.iter_mut().enumerate() {
                    *v = best.get(i).copied().unwrap_or(0.0);
                }
                return Err(numerical("numeric: damped newton diverged"));
            }
            _ => {}
        }
    };
    finish(p, x, ws, &best, status, it, step, fact)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newton::newton::NewtonOptions;
    use crate::problem::tests::{budget, Fixture};

    fn opt() -> NewtonOptions {
        NewtonOptions {
            max_iters: 50,
            tol: 1.0e-10,
        }
    }

    #[test]
    fn square_block_converges() {
        let p = Fixture::square();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = damped_newton(&p, &mut x, &mut ws, &opt(), &budget(200)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 2.0).abs() <= 1.0e-6);
    }

    #[test]
    fn rectangular_block_is_accepted() {
        let p = Fixture::over();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = damped_newton(&p, &mut x, &mut ws, &opt(), &budget(200)).unwrap();
        assert!(s.residual_norm.is_finite());
        assert!((x[0] - 2.0).abs() <= 1.0e-4);
    }

    #[test]
    fn nearly_singular_block_stays_finite() {
        let p = Fixture::singular();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let _ = damped_newton(&p, &mut x, &mut ws, &opt(), &budget(60));
        assert!(x.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn exhausted_budget_returns_timeout() {
        let p = Fixture::nonlinear();
        let mut x = p.start(30.0);
        let mut ws = p.ws();
        let s = damped_newton(&p, &mut x, &mut ws, &opt(), &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }
}
