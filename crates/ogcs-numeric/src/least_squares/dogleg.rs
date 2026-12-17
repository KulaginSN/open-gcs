// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/least_squares/dogleg.rs
// Назначение: метод Dogleg в доверительной области.
// Purpose   : the Dogleg method within a trust region.
//
// Математика: MATH.md §12.4 (точка Коши, шаг GN, склейка), §12.5 (радиус), §12.12
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{Budget, Result, SolveStatus};

use crate::convergence::{check_convergence, default_criteria, IterState};
use crate::least_squares::levenberg_marquardt::{finish, LM_MAX_ITERS};
use crate::least_squares::trust_region::{dogleg_combine, TrustRegion};
use crate::linear::{solve_dense, DenseKind, LinScratch};
use crate::problem::{
    clamp, cost, dims, dot, eval, exhausted, norm2, norm_inf, rel_step, stats, Problem, SolveStats,
    BUDGET_CHECK_EVERY, EPS_GUARD,
};
use crate::workspace::{assemble, spmv, tspmv, Workspace};

/// Метод Dogleg. / The Dogleg method.
///
/// # Математика / Math
/// `MATH.md` §12.4: `δ_C = −(‖g‖²/‖Jg‖²)g`, `δ_GN = −(JᵀJ)⁻¹JᵀF`, склейка по радиусу;
/// §12.5: обновление радиуса по ρ.
/// `MATH.md` §12.4: the Cauchy point, the GN step and the radius-based gluing;
/// §12.5: the radius update from ρ.
///
/// # Единицы / Units
/// Радиус — в масштабированных единицах шага; сходимость — в исходных величинах.
/// The radius is in scaled step units; convergence is checked unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей или NaN; `Numerical` — отказ разложения.
/// `InvalidModel` — dimension mismatch or NaN; `Numerical` — decomposition failure.
///
/// # Сложность / Complexity
/// O(iters · (nnz + k³)) для малых блоков; итеративно, буферы вне цикла.
/// O(iters · (nnz + k³)) for small blocks; iterative, buffers outside the loop.
pub fn dogleg(
    p: &dyn Problem,
    x: &mut [f64],
    ws: &mut Workspace,
    tr: &mut TrustRegion,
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
    let mut cauchy: Vec<f64> = vec![0.0; n];
    let mut gn: Vec<f64> = vec![0.0; n];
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
        spmv(&ws.csr, &ws.g, &mut scratch.y);
        let gg = dot(&ws.g, &ws.g);
        let jg2 = dot(&scratch.y, &scratch.y);
        let alpha_c = if jg2 > EPS_GUARD {
            gg / jg2
        } else {
            tr.radius / norm2(&ws.g).max(EPS_GUARD)
        };
        for (i, v) in cauchy.iter_mut().enumerate() {
            *v = -alpha_c * ws.g.get(i).copied().unwrap_or(0.0);
        }
        solve_dense(DenseKind::Rrqr, &ws.csr, &ws.r, &mut gn, &mut scratch)?;
        fact = fact.saturating_add(1);
        dogleg_combine(&cauchy, &gn, &ws.g, tr.radius, &mut ws.dx);
        spmv(&ws.csr, &ws.dx, &mut scratch.y);
        let pred = -dot(&ws.dx, &ws.g) - 0.5 * dot(&scratch.y, &scratch.y);
        for i in 0..n {
            let v = ws.x.get(i).copied().unwrap_or(0.0) + ws.dx.get(i).copied().unwrap_or(0.0);
            if let Some(slot) = ws.trial.get_mut(i) {
                *slot = v;
            }
        }
        clamp(&mut ws.trial, p.bounds());
        eval(p, &ws.trial, &mut scratch.z)?;
        let f_new = cost(&scratch.z);
        let rho = if pred > EPS_GUARD {
            (f - f_new) / pred
        } else {
            0.0
        };
        tr.accept(rho);
        step = rel_step(&ws.dx, &ws.x);
        if rho > 0.0 && f_new < f {
            ws.x.copy_from_slice(&ws.trial);
            prev = rn;
        }
        it = it.saturating_add(1);
    };
    finish(p, x, ws, &best, status, it, step, fact)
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
        let mut tr = TrustRegion::default();
        let s = dogleg(&p, &mut x, &mut ws, &mut tr, &budget(200)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 2.0).abs() <= 1.0e-6);
    }

    #[test]
    fn small_radius_limits_the_step() {
        let p = Fixture::nonlinear();
        let mut x = p.start(10.0);
        let mut ws = p.ws();
        let mut tr = TrustRegion {
            radius: 1.0e-3,
            min_radius: 1.0e-6,
            max_radius: 1.0,
        };
        let s = dogleg(&p, &mut x, &mut ws, &mut tr, &budget(3)).unwrap();
        assert!(s.step_norm <= 1.0);
        assert!(x.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn budget_exhaustion_returns_best_partial() {
        let p = Fixture::nonlinear();
        let mut x = p.start(30.0);
        let mut ws = p.ws();
        let mut tr = TrustRegion::default();
        let s = dogleg(&p, &mut x, &mut ws, &mut tr, &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn overdetermined_block_reduces_residual() {
        let p = Fixture::over();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let mut tr = TrustRegion::default();
        let s = dogleg(&p, &mut x, &mut ws, &mut tr, &budget(200)).unwrap();
        assert!(s.residual_norm <= 1.5);
    }

    #[test]
    fn solve_is_bitwise_deterministic() {
        let p = Fixture::nonlinear();
        let mut a = p.start(1.0);
        let mut c = p.start(1.0);
        let mut wa = p.ws();
        let mut wc = p.ws();
        let mut ta = TrustRegion::default();
        let mut tc = TrustRegion::default();
        dogleg(&p, &mut a, &mut wa, &mut ta, &budget(200)).unwrap();
        dogleg(&p, &mut c, &mut wc, &mut tc, &budget(200)).unwrap();
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            c.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }
}
