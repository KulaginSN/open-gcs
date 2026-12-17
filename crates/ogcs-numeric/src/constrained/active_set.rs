// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/constrained/active_set.rs
// Назначение: метод активного набора для неравенств через KKT-систему равенств.
// Purpose   : active-set method for inequalities via the equality KKT system.
//
// Математика: MATH.md §12.8 (рабочий набор, KKT, добавление наиболее нарушенного,
//             удаление с отрицательным множителем), §6 (g ≤ 0, активно при g > −ε),
//             §9 (RRQR для KKT), §20 (DENSE_LIMIT, TAU_RESIDUAL)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: BitSet предоставляет new(), insert(usize), remove(usize), contains(usize).
// Assumption 1: BitSet provides new/insert/remove/contains.
// Допущение 2: Inequality — трейт численного слоя (problem.rs): value/gradient по &[f64].
// Assumption 2: Inequality is the numeric-layer trait (problem.rs): value/gradient on &[f64].
// Допущение 3: блоки больше DENSE_LIMIT передаются расширенному лагранжиану (§12.8).
// Assumption 3: blocks larger than DENSE_LIMIT are delegated to the augmented Lagrangian.

use ogcs_core::{BitSet, Budget, Result, SolveStatus};
use ogcs_sparse::Csr;

use crate::constrained::augmented_lagrangian::{augmented_lagrangian, AlOptions};
use crate::least_squares::levenberg_marquardt::LM_MAX_ITERS;
use crate::line_search::armijo_backtracking;
use crate::linear::{at, set, solve_dense, v_at, v_set, DenseKind, LinScratch};
use crate::problem::{
    clamp, cost, dims, eval, exhausted, norm2, numerical, rel_step, stats, Inequality, Problem,
    SolveStats, BUDGET_CHECK_EVERY, DENSE_LIMIT, TAU_RESIDUAL,
};
use crate::workspace::{assemble, gram_dense, tspmv, Workspace};

/// Рабочий набор активных неравенств. / The working set of active inequalities.
///
/// # Математика / Math
/// `MATH.md` §6, §12.8: активно при `g > −ε`. / Active when `g > −ε`.
///
/// # Единицы / Units
/// Индексы безразмерны. / Indices are dimensionless.
#[derive(Clone, Debug)]
pub struct ActiveSet {
    /// Биты активных неравенств. / Bits of the active inequalities.
    pub active: BitSet,
}

/// Заполнение CSR из плотной матрицы с внешней длиной строки.
/// Filling a CSR from a dense matrix with an external row stride.
fn fill_csr(csr: &mut Csr, rows: usize, cols: usize, data: &[f64], stride: usize) {
    csr.row_ptr.clear();
    csr.row_ptr.push(0);
    csr.col_idx.clear();
    csr.vals.clear();
    for i in 0..rows {
        for j in 0..cols {
            let v = at(data, i, j, stride);
            if v != 0.0 {
                csr.col_idx.push(j as u32);
                csr.vals.push(v);
            }
        }
        csr.row_ptr.push(csr.vals.len() as u32);
    }
}

/// Решение задачи с неравенствами методом активного набора.
/// Solving an inequality-constrained problem by the active-set method.
///
/// # Математика / Math
/// `MATH.md` §12.8: KKT `[[JᵀJ, Aᵀ],[A,0]]·[δ;μ] = [−JᵀF; −g_act]`, решение RRQR (§9);
/// добавляется наиболее нарушенное неравенство, удаляется строка с отрицательным μ.
/// `MATH.md` §12.8: the KKT system above solved by RRQR (§9); the most violated
/// inequality is added, a row with a negative μ is removed.
///
/// # Единицы / Units
/// Сходимость и нарушения — в исходных величинах. / Convergence and violations are unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей или NaN; `Numerical` — отказ KKT.
/// `InvalidModel` — dimension mismatch or NaN; `Numerical` — KKT failure.
///
/// # Вырождения / Degeneracies
/// Пустой список неравенств сводится к шагу Гаусса–Ньютона; большой блок уходит в AL.
/// An empty inequality list reduces to a Gauss–Newton step; a large block goes to AL.
///
/// # Сложность / Complexity
/// O(iters · (nnz + (n+k)³)) при n+k ≤ DENSE_LIMIT; итеративно, буферы вне цикла.
/// O(iters · (nnz + (n+k)³)) for n+k ≤ DENSE_LIMIT; iterative, buffers outside the loop.
pub fn active_set_solve(
    p: &dyn Problem,
    ineq: &[&dyn Inequality],
    x: &mut [f64],
    ws: &mut Workspace,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    let k = ineq.len();
    let nk = n.saturating_add(k);
    if nk > DENSE_LIMIT {
        return augmented_lagrangian(p, ineq, x, &AlOptions::default(), b);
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

    let mut aset = ActiveSet {
        active: BitSet::new(),
    };
    let mut values: Vec<f64> = vec![0.0; k];
    let mut gr: Vec<f64> = vec![0.0; n];
    let mut amat: Vec<f64> = vec![0.0; k.saturating_mul(n)];
    let mut gram: Vec<f64> = vec![0.0; n.saturating_mul(n)];
    let mut kkt: Vec<f64> = vec![0.0; nk.saturating_mul(nk)];
    let mut kkt_r: Vec<f64> = vec![0.0; nk];
    let mut sol: Vec<f64> = vec![0.0; nk];
    let mut kkt_csr = Csr::default();
    kkt_csr.row_ptr.reserve(nk.saturating_add(1));
    kkt_csr.col_idx.reserve(nk.saturating_mul(nk));
    kkt_csr.vals.reserve(nk.saturating_mul(nk));
    let mut scratch = LinScratch::new(m.max(nk), nk);
    let mut order: Vec<usize> = Vec::new();
    let mut ls_r: Vec<f64> = vec![0.0; m];
    let mut best: Vec<f64> = x.to_vec();
    let mut best_merit = f64::INFINITY;
    let budget_iters = u32::try_from(b.max_iters).unwrap_or(u32::MAX);
    let limit = LM_MAX_ITERS.min(budget_iters);
    let mut it: u32 = 0;
    let mut fact: u32 = 0;
    let mut step = 0.0;

    eval(p, &ws.x, &mut ws.r)?;
    for (i, g) in ineq.iter().enumerate() {
        let v = g.value(&ws.x);
        v_set(&mut values, i, v);
        if v > -TAU_RESIDUAL {
            aset.active.insert(i);
        }
    }

    let status = loop {
        if it % BUDGET_CHECK_EVERY == 0 && exhausted(b, it) {
            break SolveStatus::Timeout;
        }
        if it >= limit {
            break SolveStatus::Timeout;
        }
        eval(p, &ws.x, &mut ws.r)?;
        let rn = norm2(&ws.r);
        let mut violation: f64 = 0.0;
        let mut act_sq = 0.0;
        for (i, g) in ineq.iter().enumerate() {
            let v = g.value(&ws.x);
            v_set(&mut values, i, v);
            if v > violation {
                violation = v;
            }
            if aset.active.contains(i) {
                act_sq += v * v;
            }
        }
        let merit = cost(&ws.r) + 0.5 * act_sq;
        if merit < best_merit {
            best_merit = merit;
            best.copy_from_slice(&ws.x);
        }
        let x_now = std::mem::take(&mut ws.x);
        let asm = assemble(p, &x_now, ws, &mut order);
        ws.x = x_now;
        asm?;
        tspmv(&ws.csr, &ws.r, &mut ws.g);
        gram_dense(&ws.csr, n, &mut gram);

        let mut rows = 0usize;
        for (i, g) in ineq.iter().enumerate() {
            if !aset.active.contains(i) {
                continue;
            }
            g.gradient(&ws.x, &mut gr);
            for j in 0..n {
                let v = v_at(&gr, j);
                set(&mut amat, rows, j, n, v);
            }
            rows = rows.saturating_add(1);
        }
        for i in 0..nk {
            for j in 0..nk {
                set(&mut kkt, i, j, nk, 0.0);
            }
        }
        for i in 0..n {
            for j in 0..n {
                let v = at(&gram, i, j, n);
                set(&mut kkt, i, j, nk, v);
            }
            let gv = v_at(&ws.g, i);
            v_set(&mut kkt_r, i, gv);
        }
        for a in 0..rows {
            for j in 0..n {
                let v = at(&amat, a, j, n);
                set(&mut kkt, n.saturating_add(a), j, nk, v);
                set(&mut kkt, j, n.saturating_add(a), nk, v);
            }
        }
        let mut ai = 0usize;
        for (i, _) in ineq.iter().enumerate() {
            if aset.active.contains(i) {
                let v = v_at(&values, i);
                v_set(&mut kkt_r, n.saturating_add(ai), v);
                ai = ai.saturating_add(1);
            }
        }
        let dim = n.saturating_add(rows);
        fill_csr(&mut kkt_csr, dim, dim, &kkt, nk);
        let r_slice: &[f64] = kkt_r.get(0..dim).unwrap_or(&kkt_r);
        let Some(sol_slice) = sol.get_mut(0..dim) else {
            return Err(numerical("numeric: kkt solution buffer too small"));
        };
        solve_dense(DenseKind::Rrqr, &kkt_csr, r_slice, sol_slice, &mut scratch)?;
        fact = fact.saturating_add(1);
        for i in 0..n {
            let v = v_at(&sol, i);
            v_set(&mut ws.dx, i, v);
        }
        let dx_norm = norm2(&ws.dx);
        let mut mu_ok = true;
        let mut mu_abs_max: f64 = 0.0;
        let mut ai_mu = 0usize;
        for (i, _) in ineq.iter().enumerate() {
            if aset.active.contains(i) {
                let mu = v_at(&sol, n.saturating_add(ai_mu));
                if mu < -TAU_RESIDUAL {
                    mu_ok = false;
                }
                mu_abs_max = mu_abs_max.max(mu.abs());
                ai_mu = ai_mu.saturating_add(1);
            }
        }
        if violation <= TAU_RESIDUAL && (rn <= TAU_RESIDUAL || (dx_norm <= TAU_RESIDUAL && mu_ok)) {
            break SolveStatus::Solved;
        }
        let pen = 1.0 + mu_abs_max;
        let alpha = {
            let mut cost_fn = |xt: &[f64]| -> f64 {
                if p.residuals(xt, &mut ls_r).is_err() {
                    return f64::INFINITY;
                }
                let mut acc = cost(&ls_r);
                for (i, g) in ineq.iter().enumerate() {
                    if aset.active.contains(i) {
                        acc += pen * g.value(xt).abs();
                    }
                }
                acc
            };
            armijo_backtracking(&mut cost_fn, &ws.x, &ws.dx, 1.0)
        };
        step = rel_step(&ws.dx, &ws.x) * alpha;
        for i in 0..n {
            let cur = v_at(&ws.x, i);
            let d = alpha * v_at(&ws.dx, i);
            v_set(&mut ws.x, i, cur + d);
        }
        clamp(&mut ws.x, p.bounds());
        it = it.saturating_add(1);

        let mut remove = usize::MAX;
        let mut most_negative = 0.0;
        let mut ai2 = 0usize;
        for (i, _) in ineq.iter().enumerate() {
            if aset.active.contains(i) {
                let mu = v_at(&sol, n.saturating_add(ai2));
                if mu < most_negative {
                    most_negative = mu;
                    remove = i;
                }
                ai2 = ai2.saturating_add(1);
            }
        }
        let mut add = usize::MAX;
        let mut worst_v = TAU_RESIDUAL;
        for (i, g) in ineq.iter().enumerate() {
            if aset.active.contains(i) {
                continue;
            }
            let v = g.value(&ws.x);
            if v > worst_v {
                worst_v = v;
                add = i;
            }
        }
        if add != usize::MAX {
            aset.active.insert(add);
        } else if remove != usize::MAX {
            aset.active.remove(remove);
        }
    };

    if status == SolveStatus::Timeout {
        for (i, v) in ws.x.iter_mut().enumerate() {
            *v = best.get(i).copied().unwrap_or(0.0);
        }
    }
    eval(p, &ws.x, &mut ws.r)?;
    let rn = norm2(&ws.r);
    for (i, v) in x.iter_mut().enumerate() {
        *v = ws.x.get(i).copied().unwrap_or(0.0);
    }
    Ok(stats(it, rn, step, fact, status))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture, HalfSpace};
    use ogcs_autodiff::ResidualModel;

    #[test]
    fn violated_bound_becomes_active_and_is_satisfied() {
        let p = Fixture::square();
        let c = HalfSpace { idx: 0, limit: 1.0 };
        let ineq: [&dyn Inequality; 1] = [&c];
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = active_set_solve(&p, &ineq, &mut x, &mut ws, &budget(200)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 1.0).abs() <= 1.0e-6);
        assert!((x[1] - 3.0).abs() <= 1.0e-6);
    }

    #[test]
    fn inactive_bound_does_not_change_solution() {
        let p = Fixture::square();
        let c = HalfSpace {
            idx: 0,
            limit: 100.0,
        };
        let ineq: [&dyn Inequality; 1] = [&c];
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        active_set_solve(&p, &ineq, &mut x, &mut ws, &budget(200)).unwrap();
        assert!((x[0] - 2.0).abs() <= 1.0e-6);
        assert!((x[1] - 3.0).abs() <= 1.0e-6);
    }

    #[test]
    fn empty_inequality_list_reduces_to_gauss_newton() {
        let p = Fixture::square();
        let ineq: [&dyn Inequality; 0] = [];
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = active_set_solve(&p, &ineq, &mut x, &mut ws, &budget(100)).unwrap();
        assert!(s.residual_norm <= 1.0e-6);
    }

    #[test]
    fn exhausted_budget_returns_best_partial() {
        let p = Fixture::nonlinear();
        let c = HalfSpace { idx: 0, limit: 1.0 };
        let ineq: [&dyn Inequality; 1] = [&c];
        let mut x = p.start(30.0);
        let mut ws = p.ws();
        let s = active_set_solve(&p, &ineq, &mut x, &mut ws, &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn active_set_is_bitwise_deterministic() {
        let p = Fixture::square();
        let c = HalfSpace { idx: 0, limit: 1.0 };
        let ineq: [&dyn Inequality; 1] = [&c];
        let mut a = p.start(0.0);
        let mut d = p.start(0.0);
        let mut wa = p.ws();
        let mut wd = p.ws();
        active_set_solve(&p, &ineq, &mut a, &mut wa, &budget(200)).unwrap();
        active_set_solve(&p, &ineq, &mut d, &mut wd, &budget(200)).unwrap();
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            d.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
        let _ = p.n_residuals();
    }
}
