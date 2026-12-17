// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/quasi_newton/lbfgs.rs
// Назначение: L-BFGS с ограниченной памятью и двухцикловой рекурсией.
// Purpose   : limited-memory L-BFGS with the two-loop recursion.
//
// Математика: MATH.md §12.7 (двухцикловая рекурсия по m парам (s,y)),
//             §12.10 (Армихо), §12.12 (сходимость), §20 (LBFGS_M = 10)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Память — кольцевой буфер m·n, выделяется до цикла; в итерациях аллокаций нет.
// The memory is a ring buffer of m·n, allocated before the loop; no allocations inside.

use ogcs_core::{Budget, Result, SolveStatus};

use crate::convergence::{check_convergence, default_criteria, IterState};
use crate::least_squares::levenberg_marquardt::{finish, LM_MAX_ITERS};
use crate::line_search::armijo_backtracking;
use crate::linear::{v_at, v_set};
use crate::problem::{
    clamp, cost, dims, dot, eval, exhausted, norm2, norm_inf, rel_step, stats, Problem, SolveStats,
    BUDGET_CHECK_EVERY, EPS_GUARD,
};
use crate::workspace::{assemble, tspmv, Workspace};

/// Память L-BFGS по умолчанию, `MATH.md` §20: LBFGS_M = 10.
/// Default L-BFGS memory, `MATH.md` §20: LBFGS_M = 10.
pub(crate) const LBFGS_M: usize = 10;

/// Квазиньютоновский метод L-BFGS. / The L-BFGS quasi-Newton method.
///
/// # Математика / Math
/// `MATH.md` §12.7: двухцикловая рекурсия по `m` последним парам `(s,y)`,
/// масштаб `γ = (sᵀy)/(yᵀy)`; направление `d = −H g`, шаг из Армихо (§12.10).
/// `MATH.md` §12.7: the two-loop recursion over the last `m` pairs, the scaling
/// `γ = (sᵀy)/(yᵀy)`; direction `d = −H g`, Armijo step (§12.10).
///
/// # Единицы / Units
/// `memory` — счётчик пар; 0 означает `LBFGS_M`. Сходимость — в исходных величинах.
/// `memory` is a pair count; 0 means `LBFGS_M`. Convergence is unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей или NaN; `Numerical` — отказ невязок.
/// `InvalidModel` — dimension mismatch or NaN; `Numerical` — residual failure.
///
/// # Сложность / Complexity
/// O(iters · (nnz + m·n)), память O(m·n); итеративно, без аллокаций в цикле.
/// O(iters · (nnz + m·n)), memory O(m·n); iterative, allocation-free in the loop.
pub fn lbfgs(
    p: &dyn Problem,
    x: &mut [f64],
    memory: usize,
    ws: &mut Workspace,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if n == 0 {
        return Ok(stats(0, 0.0, 0.0, 0, SolveStatus::Solved));
    }
    let cap = if memory == 0 { LBFGS_M } else { memory };
    ws.x.clear();
    ws.x.extend_from_slice(x);
    ws.r.resize(m, 0.0);
    ws.dx.resize(n, 0.0);
    ws.g.resize(n, 0.0);
    ws.trial.resize(n, 0.0);

    let mut s_buf: Vec<f64> = vec![0.0; cap.saturating_mul(n)];
    let mut y_buf: Vec<f64> = vec![0.0; cap.saturating_mul(n)];
    let mut rho: Vec<f64> = vec![0.0; cap];
    let mut alpha: Vec<f64> = vec![0.0; cap];
    let mut q: Vec<f64> = vec![0.0; n];
    let mut s_prev: Vec<f64> = vec![0.0; n];
    let mut g_prev: Vec<f64> = vec![0.0; n];
    let mut y: Vec<f64> = vec![0.0; n];
    let mut order: Vec<usize> = Vec::new();
    let mut ls_r: Vec<f64> = vec![0.0; m];
    let mut best: Vec<f64> = x.to_vec();
    let mut best_cost = f64::INFINITY;
    let mut count = 0usize;
    let mut next = 0usize;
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
                let base = next.saturating_mul(n);
                for i in 0..n {
                    if let Some(slot) = s_buf.get_mut(base.saturating_add(i)) {
                        *slot = v_at(&s_prev, i);
                    }
                    if let Some(slot) = y_buf.get_mut(base.saturating_add(i)) {
                        *slot = v_at(&y, i);
                    }
                }
                if let Some(slot) = rho.get_mut(next) {
                    *slot = 1.0 / ys;
                }
                next = (next.saturating_add(1)) % cap;
                count = (count.saturating_add(1)).min(cap);
            }
        }

        for i in 0..n {
            let gv = v_at(&ws.g, i);
            v_set(&mut q, i, gv);
        }
        // Первый цикл: от новых пар к старым. / First loop: newest pairs to oldest.
        for k in 0..count {
            let idx = (next + cap - 1 - k) % cap;
            let base = idx.saturating_mul(n);
            let mut sq = 0.0;
            for i in 0..n {
                sq += s_buf.get(base.saturating_add(i)).copied().unwrap_or(0.0) * v_at(&q, i);
            }
            let a = v_at(&rho, idx) * sq;
            v_set(&mut alpha, idx, a);
            for i in 0..n {
                let yv = y_buf.get(base.saturating_add(i)).copied().unwrap_or(0.0);
                let cur = v_at(&q, i);
                v_set(&mut q, i, cur - a * yv);
            }
        }
        let mut gamma = 1.0;
        if count > 0 {
            let idx = (next + cap - 1) % cap;
            let base = idx.saturating_mul(n);
            let mut sy = 0.0;
            let mut yy = 0.0;
            for i in 0..n {
                let sv = s_buf.get(base.saturating_add(i)).copied().unwrap_or(0.0);
                let yv = y_buf.get(base.saturating_add(i)).copied().unwrap_or(0.0);
                sy += sv * yv;
                yy += yv * yv;
            }
            if yy > EPS_GUARD {
                gamma = sy / yy;
            }
        }
        for i in 0..n {
            let cur = v_at(&q, i);
            v_set(&mut q, i, gamma * cur);
        }
        // Второй цикл: от старых пар к новым. / Second loop: oldest pairs to newest.
        for k in (0..count).rev() {
            let idx = (next + cap - 1 - k) % cap;
            let base = idx.saturating_mul(n);
            let mut yq = 0.0;
            for i in 0..n {
                yq += y_buf.get(base.saturating_add(i)).copied().unwrap_or(0.0) * v_at(&q, i);
            }
            let beta = v_at(&rho, idx) * yq;
            let a = v_at(&alpha, idx);
            for i in 0..n {
                let sv = s_buf.get(base.saturating_add(i)).copied().unwrap_or(0.0);
                let cur = v_at(&q, i);
                v_set(&mut q, i, cur + (a - beta) * sv);
            }
        }
        for i in 0..n {
            let cur = v_at(&q, i);
            v_set(&mut ws.dx, i, -cur);
        }
        if dot(&ws.g, &ws.dx) >= 0.0 {
            count = 0;
            next = 0;
            for i in 0..n {
                let gv = v_at(&ws.g, i);
                v_set(&mut ws.dx, i, -gv);
            }
        }
        let alpha_ls = {
            let mut cost_fn = |xt: &[f64]| -> f64 {
                if p.residuals(xt, &mut ls_r).is_err() {
                    return f64::INFINITY;
                }
                cost(&ls_r)
            };
            armijo_backtracking(&mut cost_fn, &ws.x, &ws.dx, 1.0)
        };
        step = rel_step(&ws.dx, &ws.x) * alpha_ls;
        for i in 0..n {
            let d = alpha_ls * v_at(&ws.dx, i);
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
        let s = lbfgs(&p, &mut x, 0, &mut ws, &budget(300)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 2.0).abs() <= 1.0e-6);
    }

    #[test]
    fn large_sparse_block_is_accepted() {
        let n = 200;
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            a[i * n + i] = 1.0;
        }
        let p = Fixture::new(n, n, a, vec![1.0; n]);
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = lbfgs(&p, &mut x, 5, &mut ws, &budget(300)).unwrap();
        assert!(s.residual_norm <= 1.0e-5);
    }

    #[test]
    fn memory_one_still_converges() {
        let p = Fixture::square();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = lbfgs(&p, &mut x, 1, &mut ws, &budget(400)).unwrap();
        assert!(s.residual_norm <= 1.0e-5);
    }

    #[test]
    fn exhausted_budget_returns_best_partial() {
        let p = Fixture::nonlinear();
        let mut x = p.start(20.0);
        let mut ws = p.ws();
        let s = lbfgs(&p, &mut x, 0, &mut ws, &budget(1)).unwrap();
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
        lbfgs(&p, &mut a, 4, &mut wa, &budget(200)).unwrap();
        lbfgs(&p, &mut c, 4, &mut wc, &budget(200)).unwrap();
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            c.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }
}
