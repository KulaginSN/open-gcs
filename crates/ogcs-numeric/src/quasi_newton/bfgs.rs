// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/quasi_newton/bfgs.rs
// Назначение: квазиньютоновский метод BFGS с плотным обратным гессианом.
// Purpose   : the BFGS quasi-Newton method with a dense inverse Hessian.
//
// Математика: MATH.md §12.7 (H ← (I−ρsyᵀ)H(I−ρysᵀ) + ρssᵀ, ρ = 1/(yᵀs)),
//             §12.10 (Армихо), §12.12 (сходимость), §20 (DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: плотный H требует n ≤ DENSE_LIMIT; для больших блоков предназначен
//            L-BFGS (§12.7). Обновление пропускается при неположительной кривизне yᵀs.
// Assumption: the dense H requires n ≤ DENSE_LIMIT; large blocks are meant for L-BFGS
//             (§12.7). The update is skipped when the curvature yᵀs is not positive.

use ogcs_core::{Budget, Error, Result, SolveStatus};

use crate::convergence::{check_convergence, default_criteria, IterState};
use crate::least_squares::levenberg_marquardt::{finish, LM_MAX_ITERS};
use crate::line_search::armijo_backtracking;
use crate::linear::{at, set, v_at, v_set};
use crate::problem::{
    clamp, cost, dims, dot, eval, exhausted, norm2, norm_inf, rel_step, stats, Problem, SolveStats,
    BUDGET_CHECK_EVERY, DENSE_LIMIT, EPS_GUARD,
};
use crate::workspace::{assemble, tspmv, Workspace};

/// Квазиньютоновский метод BFGS. / The BFGS quasi-Newton method.
///
/// # Математика / Math
/// `MATH.md` §12.7: `H ← H − ρ(s⊗Hy + Hy⊗s) + ρ(1 + ρ yᵀHy) s⊗s`, `ρ = 1/(yᵀs)`;
/// направление `d = −H g`, шаг из Армихо (§12.10).
/// `MATH.md` §12.7: the inverse Hessian update above; direction `d = −H g`, Armijo step.
///
/// # Единицы / Units
/// Сходимость — в исходных величинах невязки. / Convergence is in unscaled residual units.
///
/// # Ошибки / Errors
/// `InvalidModel` — блок больше `DENSE_LIMIT`, несовпадение размерностей, NaN;
/// `Numerical` — отказ вычисления невязок.
/// `InvalidModel` — block larger than `DENSE_LIMIT`, dimension mismatch, NaN;
/// `Numerical` — residual evaluation failure.
///
/// # Сложность / Complexity
/// O(iters · (nnz + n²)), память O(n²); итеративно, все буферы выделяются до цикла.
/// O(iters · (nnz + n²)), memory O(n²); iterative, all buffers allocated before the loop.
pub fn bfgs(
    p: &dyn Problem,
    x: &mut [f64],
    ws: &mut Workspace,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if n > DENSE_LIMIT {
        return Err(Error::InvalidModel("numeric: bfgs needs a small block, use lbfgs"));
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

    let mut h: Vec<f64> = vec![0.0; n.saturating_mul(n)];
    for i in 0..n {
        set(&mut h, i, i, n, 1.0);
    }
    let mut u: Vec<f64> = vec![0.0; n];
    let mut s_prev: Vec<f64> = vec![0.0; n];
    let mut g_prev: Vec<f64> = vec![0.0; n];
    let mut y: Vec<f64> = vec![0.0; n];
    let mut order: Vec<usize> = Vec::new();
    let mut ls_r: Vec<f64> = vec![0.0; m];
    let mut best: Vec<f64> = x.to_vec();
    let mut best_cost = f64::INFINITY;
    let crit = default_criteria();
    let budget_iters = u32::try_from(b.max_iters).unwrap_or(u32::MAX);
    let limit = LM_MAX_ITERS.min(budget_iters);
    let mut it: u32 = 0;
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

        if it > 0 {
            for i in 0..n {
                let v = v_at(&ws.g, i) - v_at(&g_prev, i);
                v_set(&mut y, i, v);
            }
            let ys = dot(&y, &s_prev);
            let scale = norm2(&y) * norm2(&s_prev);
            if ys > EPS_GUARD * scale.max(1.0) {
                for i in 0..n {
                    let mut acc = 0.0;
                    for j in 0..n {
                        acc += at(&h, i, j, n) * v_at(&y, j);
                    }
                    v_set(&mut u, i, acc);
                }
                let rho = 1.0 / ys;
                let yhy = dot(&y, &u);
                let beta = rho * (1.0 + rho * yhy);
                for i in 0..n {
                    for j in 0..n {
                        let si = v_at(&s_prev, i);
                        let sj = v_at(&s_prev, j);
                        let cur = at(&h, i, j, n);
                        let v = cur - rho * (si * v_at(&u, j) + v_at(&u, i) * sj)
                            + beta * si * sj;
                        set(&mut h, i, j, n, v);
                    }
                }
            }
        }

        for i in 0..n {
            let mut acc = 0.0;
            for j in 0..n {
                acc += at(&h, i, j, n) * v_at(&ws.g, j);
            }
            v_set(&mut ws.dx, i, -acc);
        }
        if dot(&ws.g, &ws.dx) >= 0.0 {
            for i in 0..n {
                for j in 0..n {
                    set(&mut h, i, j, n, if i == j { 1.0 } else { 0.0 });
                }
                let gv = v_at(&ws.g, i);
                v_set(&mut ws.dx, i, -gv);
            }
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
            let d = alpha * v_at(&ws.dx, i);
            v_set(&mut s_prev, i, d);
            let cur = v_at(&ws.x, i);
            v_set(&mut ws.x, i, cur + d);
            let gv = v_at(&ws.g, i);
            v_set(&mut g_prev, i, gv);
        }
        clamp(&mut ws.x, p.bounds());
        prev = rn;
        it = it.saturating_add(1);
    };
    finish(p, x, ws, &best, status, it, step, 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture};

    #[test]
    fn square_block_converges() {
        let p = Fixture::square();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = bfgs(&p, &mut x, &mut ws, &budget(200)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 2.0).abs() <= 1.0e-6);
        assert!((x[1] - 3.0).abs() <= 1.0e-6);
    }

    #[test]
    fn nonlinear_block_converges_from_warm_start() {
        let p = Fixture::nonlinear();
        let mut x = vec![1.8, 2.9];
        let mut ws = p.ws();
        let s = bfgs(&p, &mut x, &mut ws, &budget(200)).unwrap();
        assert!(s.residual_norm <= 1.0e-6);
    }

    #[test]
    fn large_block_is_rejected() {
        let n = DENSE_LIMIT + 1;
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            a[i * n + i] = 1.0;
        }
        let p = Fixture::new(n, n, a, vec![1.0; n]);
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        assert!(bfgs(&p, &mut x, &mut ws, &budget(10)).is_err());
    }

    #[test]
    fn exhausted_budget_returns_best_partial() {
        let p = Fixture::nonlinear();
        let mut x = p.start(20.0);
        let mut ws = p.ws();
        let s = bfgs(&p, &mut x, &mut ws, &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn solve_is_bitwise_deterministic() {
        let p = Fixture::nonlinear();
        let mut a = p.start(0.5);
        let mut c = p.start(0.5);
        let mut wa = p.ws();
        let mut wc = p.ws();
        bfgs(&p, &mut a, &mut wa, &budget(200)).unwrap();
        bfgs(&p, &mut c, &mut wc, &budget(200)).unwrap();
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            c.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }
}
