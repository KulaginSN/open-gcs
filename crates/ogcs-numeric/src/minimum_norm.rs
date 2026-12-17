// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/minimum_norm.rs
// Назначение: взвешенная задача минимального изменения для недоопределённых систем.
// Purpose   : the weighted minimum-change problem for underdetermined systems.
//
// Математика: MATH.md §12.6 (min ½‖W(x−x₀)‖² при F(x)=0, D = W⁻²,
//             δ = −D Jᵀ(J D Jᵀ)⁻¹F, RRQR при недостатке ранга), §2 (калибровочные свободы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: используется точный KKT-шаг δ = −(x−x₀) − D Jᵀμ, μ = (J D Jᵀ)⁻¹(F − J(x−x₀));
//            при x = x₀ он совпадает с формулой MATH.md §12.6.
// Assumption: the exact KKT step is used; at x = x₀ it coincides with the §12.6 formula.
// Допущение: веса невязок и приоритеты обрабатываются самой задачей/лексикографикой;
//            здесь применяется только W по переменным.
// Assumption: residual weights and priorities are handled by the problem/lexicographic
//             layer; only the variable weights W are applied here.

use ogcs_core::{Budget, Error, Result, SolveStatus};
use ogcs_sparse::Csr;

use crate::convergence::{check_convergence, default_criteria, IterState};
use crate::least_squares::levenberg_marquardt::{finish, LM_MAX_ITERS};
use crate::linear::{cg_solver, solve_dense, v_at, v_set, CgWork, DenseKind, LinScratch};
use crate::problem::{
    clamp, dims, eval, exhausted, norm2, norm_inf, rel_step, stats, Problem, SolveStats, Weights,
    BUDGET_CHECK_EVERY, DENSE_LIMIT, EPS_GUARD,
};
use crate::workspace::{assemble, row_range, spmv, tspmv, Workspace};

/// Взвешенное скалярное произведение строк CSR: `Σ_k J[a,k]·D[k]·J[b,k]`.
/// Weighted dot product of CSR rows: `Σ_k J[a,k]·D[k]·J[b,k]`.
fn weighted_row_dot(j: &Csr, a: usize, b: usize, d: &[f64]) -> f64 {
    let (sa, ea) = row_range(j, a);
    let (sb, eb) = row_range(j, b);
    let mut i = sa;
    let mut k = sb;
    let mut acc = 0.0;
    while i < ea && k < eb {
        let ci = j.col_idx.get(i).copied().unwrap_or(u32::MAX);
        let ck = j.col_idx.get(k).copied().unwrap_or(u32::MAX);
        if ci == ck {
            let w = v_at(d, ci as usize);
            acc +=
                j.vals.get(i).copied().unwrap_or(0.0) * w * j.vals.get(k).copied().unwrap_or(0.0);
            i = i.saturating_add(1);
            k = k.saturating_add(1);
        } else if ci < ck {
            i = i.saturating_add(1);
        } else {
            k = k.saturating_add(1);
        }
    }
    acc
}

/// Взвешенная задача минимального изменения.
/// The weighted minimum-change problem.
///
/// # Математика / Math
/// `MATH.md` §12.6: `min ½‖W(x−x₀)‖²` при `F(x)=0`, `D = W⁻²`;
/// при недостатке ранга — RRQR-псевдообратная (`MATH.md` §9).
/// `MATH.md` §12.6: the constrained minimum-change problem with `D = W⁻²`;
/// rank deficiency is handled by the RRQR pseudo-inverse (`MATH.md` §9).
///
/// # Единицы / Units
/// Веса безразмерны; сходимость — в исходных величинах невязки.
/// Weights are dimensionless; convergence is in unscaled residual units.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей, NaN; `Numerical` — отказ разложения.
/// `InvalidModel` — dimension mismatch, NaN; `Numerical` — decomposition failure.
///
/// # Вырождения / Degeneracies
/// Нулевые или отсутствующие веса трактуются как единичные (свобода не подавляется).
/// Zero or missing weights are treated as unit ones (the freedom is not suppressed).
///
/// # Сложность / Complexity
/// O(iters · (nnz + m³)) при m ≤ DENSE_LIMIT, иначе matrix-free CG; итеративно,
/// все буферы выделяются до цикла.
/// O(iters · (nnz + m³)) for m ≤ DENSE_LIMIT, otherwise matrix-free CG; iterative,
/// all buffers are allocated before the loop.
pub fn minimum_norm_change(
    p: &dyn Problem,
    x0: &[f64],
    x: &mut [f64],
    w: &Weights,
    ws: &mut Workspace,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if x0.len() != n {
        return Err(Error::InvalidModel(
            "numeric: minimum_norm x0 length mismatch",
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

    let mut dmat: Vec<f64> = vec![1.0; n];
    for (i, v) in dmat.iter_mut().enumerate() {
        let wi = w.var.get(i).copied().unwrap_or(1.0);
        *v = if wi.is_finite() && wi.abs() > EPS_GUARD {
            1.0 / (wi * wi)
        } else {
            1.0
        };
    }
    let mut scratch = LinScratch::new(m, n);
    let mut order: Vec<usize> = Vec::new();
    let mut best: Vec<f64> = x.to_vec();
    let mut best_res = f64::INFINITY;
    let mut mu: Vec<f64> = vec![0.0; m];
    let mut rhs_m: Vec<f64> = vec![0.0; m];
    let mut neg_rhs: Vec<f64> = vec![0.0; m];
    let mut dev: Vec<f64> = vec![0.0; n];
    let mut dual_diag: Vec<f64> = vec![1.0; m];
    let mut dual_work = CgWork::new(m);
    let mut dual = Csr::default();
    dual.row_ptr.reserve(m.saturating_add(1));
    if m <= DENSE_LIMIT {
        dual.col_idx.reserve(m.saturating_mul(m));
        dual.vals.reserve(m.saturating_mul(m));
    }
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
        if rn < best_res {
            best_res = rn;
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
        for i in 0..n {
            let v = v_at(&ws.x, i) - x0.get(i).copied().unwrap_or(0.0);
            v_set(&mut dev, i, v);
        }
        spmv(&ws.csr, &dev, &mut scratch.y);
        for i in 0..m {
            let v = v_at(&ws.r, i) - v_at(&scratch.y, i);
            v_set(&mut rhs_m, i, v);
            v_set(&mut neg_rhs, i, -v);
        }
        if m <= DENSE_LIMIT {
            dual.row_ptr.clear();
            dual.row_ptr.push(0);
            dual.col_idx.clear();
            dual.vals.clear();
            for a in 0..m {
                for c in 0..m {
                    let v = weighted_row_dot(&ws.csr, a, c, &dmat);
                    if v != 0.0 {
                        dual.col_idx.push(c as u32);
                        dual.vals.push(v);
                    }
                }
                dual.row_ptr.push(dual.vals.len() as u32);
            }
            solve_dense(DenseKind::Rrqr, &dual, &neg_rhs, &mut mu, &mut scratch)?;
            fact = fact.saturating_add(1);
        } else {
            for a in 0..m {
                let v = weighted_row_dot(&ws.csr, a, a, &dmat);
                v_set(&mut dual_diag, a, v.max(EPS_GUARD));
            }
            for (i, v) in rhs_m.iter().enumerate() {
                v_set(&mut scratch.rhs, i, *v);
            }
            let j = &ws.csr;
            let LinScratch {
                p: tmp, rhs: brhs, ..
            } = &mut scratch;
            let mut apply = |v: &[f64], out: &mut [f64]| {
                tspmv(j, v, tmp);
                for (i, t) in tmp.iter_mut().enumerate() {
                    *t *= v_at(&dmat, i);
                }
                spmv(j, tmp, out);
            };
            cg_solver(&mut apply, brhs, &dual_diag, &mut mu, &mut dual_work)?;
            fact = fact.saturating_add(1);
        }
        tspmv(&ws.csr, &mu, &mut scratch.p);
        for i in 0..n {
            let v = -v_at(&dev, i) - v_at(&dmat, i) * v_at(&scratch.p, i);
            v_set(&mut ws.dx, i, v);
        }
        step = rel_step(&ws.dx, &ws.x);
        for i in 0..n {
            let cur = v_at(&ws.x, i);
            let d = v_at(&ws.dx, i);
            v_set(&mut ws.x, i, cur + d);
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

    fn unit_weights(n: usize) -> Weights {
        Weights {
            var: vec![1.0; n],
            residual: Vec::new(),
            priority: Vec::new(),
        }
    }

    #[test]
    fn underdetermined_block_moves_only_needed_coordinate() {
        let p = Fixture::under();
        let x0 = p.start(0.0);
        let mut x = x0.clone();
        let mut ws = p.ws();
        let s =
            minimum_norm_change(&p, &x0, &mut x, &unit_weights(3), &mut ws, &budget(100)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 5.0).abs() <= 1.0e-8);
        assert!(x[1].abs() <= 1.0e-12);
        assert!(x[2].abs() <= 1.0e-12);
    }

    #[test]
    fn weights_shift_motion_to_the_cheaper_variable() {
        let p = Fixture::new(2, 1, vec![1.0, 1.0], vec![4.0]);
        let x0 = p.start(0.0);
        let mut x = x0.clone();
        let mut ws = p.ws();
        let w = Weights {
            var: vec![10.0, 1.0],
            residual: Vec::new(),
            priority: Vec::new(),
        };
        minimum_norm_change(&p, &x0, &mut x, &w, &mut ws, &budget(100)).unwrap();
        assert!(x[1].abs() > x[0].abs());
        assert!((x[0] + x[1] - 4.0).abs() <= 1.0e-6);
    }

    #[test]
    fn already_satisfied_constraints_do_not_move_the_point() {
        let p = Fixture::under();
        let x0 = vec![5.0, 1.0, -2.0];
        let mut x = x0.clone();
        let mut ws = p.ws();
        minimum_norm_change(&p, &x0, &mut x, &unit_weights(3), &mut ws, &budget(20)).unwrap();
        assert_eq!(x, x0);
    }

    #[test]
    fn budget_exhaustion_returns_best_partial() {
        let p = Fixture::under();
        let x0 = p.start(0.0);
        let mut x = vec![100.0, 100.0, 100.0];
        let mut ws = p.ws();
        let s =
            minimum_norm_change(&p, &x0, &mut x, &unit_weights(3), &mut ws, &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn zero_weights_are_treated_as_unit() {
        let p = Fixture::under();
        let x0 = p.start(0.0);
        let mut x = x0.clone();
        let mut ws = p.ws();
        let w = Weights {
            var: vec![0.0; 3],
            residual: Vec::new(),
            priority: Vec::new(),
        };
        minimum_norm_change(&p, &x0, &mut x, &w, &mut ws, &budget(100)).unwrap();
        assert!((x[0] - 5.0).abs() <= 1.0e-8);
    }

    #[test]
    fn x0_length_mismatch_is_rejected() {
        let p = Fixture::under();
        let x0 = vec![0.0];
        let mut x = vec![0.0; 3];
        let mut ws = p.ws();
        assert!(
            minimum_norm_change(&p, &x0, &mut x, &unit_weights(3), &mut ws, &budget(10)).is_err()
        );
    }
}
