// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/constrained/augmented_lagrangian.rs
// Назначение: расширенный лагранжиан Пауэлла–Хестенса–Рокфеллара для неравенств.
// Purpose   : the Powell–Hestenes–Rockafellar augmented Lagrangian for inequalities.
//
// Математика: MATH.md §12.8 (L = f + Σ(μ/2)max(0,g+λ/μ)² − Σλ²/(2μ);
//             λ ← max(0, λ+μg); μ ← μ·AL_MU_UP при медленном прогрессе),
//             §6 (g ≤ 0), §12.3 (внутренний LM), §20 (AL_MU_UP = 10)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: AlOptions — непрозрачный тип контракта (Q-001); поля определены минимально.
// Assumption 1: AlOptions is an opaque contract type (Q-001); fields are defined minimally.
// Допущение 2: постоянный член −Σλ²/(2μ) не влияет на argmin и во внутренние невязки
//              не входит; Inner-задача — взвешенный МНК с невязками √μ·max(0, g+λ/μ).
// Assumption 2: the constant −Σλ²/(2μ) does not affect the argmin and is not part of the
//               inner residuals; the inner problem adds √μ·max(0, g+λ/μ) rows.
// Допущение 3: Inequality предоставляет value/gradient; паттерн внутренней задачи
//              берётся от базовой (структура дополнительных строк плотная).
// Assumption 3: Inequality provides value/gradient; the inner pattern is taken from the
//               base problem (the extra rows are dense).

use std::cell::RefCell;

use ogcs_autodiff::ResidualModel;
use ogcs_core::{Budget, Error, Result, SmallVec, SolveStatus};
use ogcs_sparse::{Coo, Pattern};

use crate::least_squares::levenberg_marquardt::{
    levenberg_marquardt, LmOptions, LM_LAMBDA0, LM_MAX_ITERS, LM_NU,
};
use crate::problem::{
    clamp, dims, eval, exhausted, norm2, stats, Inequality, Problem, SolveStats,
    BUDGET_CHECK_EVERY, EPS_GUARD, TAU_RESIDUAL,
};
use crate::workspace::Workspace;

/// Рост штрафа, `MATH.md` §20: AL_MU_UP = 10.
/// Penalty growth, `MATH.md` §20: AL_MU_UP = 10.
pub(crate) const AL_MU_UP: f64 = 10.0;
/// Начальный штраф (умолчание, калибруется). / Initial penalty (a calibrated default).
const AL_MU0: f64 = 1.0;
/// Верхняя граница штрафа (умолчание). / Penalty upper bound (a default).
const AL_MU_MAX: f64 = 1.0e10;
/// Внешних итераций по умолчанию (умолчание). / Default outer iterations.
const AL_OUTER_ITERS: u32 = 20;
/// Порог медленного прогресса по нарушению. / Slow-progress threshold on the violation.
const AL_PROGRESS: f64 = 0.25;
/// Вместимость стекового буфера градиента. / Stack capacity of the gradient buffer.
const INLINE_BUF: usize = 64;

/// Настройки расширенного лагранжиана. / Augmented Lagrangian options.
///
/// # Математика / Math
/// `MATH.md` §12.8, §20. / `MATH.md` §12.8, §20.
///
/// # Единицы / Units
/// μ и λ безразмерны во внутренних единицах; tol — в единицах невязки.
/// μ and λ are dimensionless internally; tol is in residual units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AlOptions {
    /// Начальный штраф μ₀. / Initial penalty μ₀.
    pub mu0: f64,
    /// Верхняя граница штрафа. / Penalty upper bound.
    pub mu_max: f64,
    /// Множитель роста штрафа. / Penalty growth factor.
    pub mu_up: f64,
    /// Начальные множители λ₀ (единые для всех неравенств). / Initial multipliers λ₀.
    pub lambda0: f64,
    /// Лимит внешних итераций. / Outer iteration cap.
    pub outer_iters: u32,
    /// Лимит внутренних итераций LM. / Inner LM iteration cap.
    pub inner_iters: u32,
    /// Допуск невязки и нарушения. / Residual and violation tolerance.
    pub tol: f64,
}

impl Default for AlOptions {
    fn default() -> Self {
        Self {
            mu0: AL_MU0,
            mu_max: AL_MU_MAX,
            mu_up: AL_MU_UP,
            lambda0: 0.0,
            outer_iters: AL_OUTER_ITERS,
            inner_iters: LM_MAX_ITERS,
            tol: TAU_RESIDUAL,
        }
    }
}

/// Внутренняя задача PHR: невязки базовой задачи плюс штрафные строки.
/// The inner PHR problem: base residuals plus penalty rows.
struct AlProblem<'a> {
    /// Базовая задача. / The base problem.
    base: &'a dyn Problem,
    /// Неравенства. / The inequalities.
    ineq: &'a [&'a dyn Inequality],
    /// Множители. / The multipliers.
    lambda: Vec<f64>,
    /// Штраф. / The penalty.
    mu: f64,
    /// Буфер невязок базовой задачи. / Base residual buffer.
    rbuf: RefCell<Vec<f64>>,
    /// Буфер якобиана базовой задачи. / Base Jacobian buffer.
    jbuf: RefCell<Coo>,
}

impl ResidualModel for AlProblem<'_> {
    fn n_vars(&self) -> usize {
        self.base.n_vars()
    }
    fn n_residuals(&self) -> usize {
        self.base.n_residuals().saturating_add(self.ineq.len())
    }
    fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()> {
        let m = self.base.n_residuals();
        let mut rb = self.rbuf.borrow_mut();
        rb.resize(m, 0.0);
        self.base.residuals(x, &mut rb)?;
        for (i, v) in rb.iter().enumerate() {
            if let Some(slot) = r.get_mut(i) {
                *slot = *v;
            }
        }
        let sq = self.mu.sqrt();
        for (i, g) in self.ineq.iter().enumerate() {
            let lam = self.lambda.get(i).copied().unwrap_or(0.0);
            let v = g.value(x) + lam / self.mu.max(EPS_GUARD);
            let pen = if v > 0.0 { sq * v } else { 0.0 };
            if let Some(slot) = r.get_mut(m.saturating_add(i)) {
                *slot = pen;
            }
        }
        Ok(())
    }
}

impl Problem for AlProblem<'_> {
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()> {
        let n = self.base.n_vars();
        let m = self.base.n_residuals();
        let mut jb = self.jbuf.borrow_mut();
        jb.clear();
        self.base.jacobian(x, &mut jb)?;
        for k in 0..jb.vals.len() {
            let row = jb.rows.get(k).copied().unwrap_or(0) as usize;
            let col = jb.cols.get(k).copied().unwrap_or(0) as usize;
            let val = jb.vals.get(k).copied().unwrap_or(0.0);
            j.push(row, col, val);
        }
        let sq = self.mu.sqrt();
        let mut gr: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, n);
        for (i, g) in self.ineq.iter().enumerate() {
            let lam = self.lambda.get(i).copied().unwrap_or(0.0);
            let v = g.value(x) + lam / self.mu.max(EPS_GUARD);
            if v <= 0.0 {
                continue;
            }
            g.gradient(x, &mut gr);
            for (c, gv) in gr.iter().enumerate() {
                let val = sq * gv;
                if val != 0.0 {
                    j.push(m.saturating_add(i), c, val);
                }
            }
        }
        Ok(())
    }
    fn pattern(&self) -> &Pattern {
        self.base.pattern()
    }
}

/// Метод расширенного лагранжиана для неравенств.
/// The augmented Lagrangian method for inequalities.
///
/// # Математика / Math
/// `MATH.md` §12.8 (PHR): внутренняя минимизация LM (§12.3), затем
/// `λ ← max(0, λ + μg)`; при медленном падении нарушения `μ ← μ·AL_MU_UP`.
/// `MATH.md` §12.8 (PHR): an inner LM minimisation (§12.3), then the multiplier update;
/// the penalty grows by `AL_MU_UP` when the violation decreases slowly.
///
/// # Единицы / Units
/// Нарушение и невязка — в исходных величинах. / Violation and residual are unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — неверные настройки, несовпадение размерностей, NaN;
/// `Numerical` — отказ внутреннего решателя.
/// `InvalidModel` — invalid options, dimension mismatch, NaN;
/// `Numerical` — inner solver failure.
///
/// # Сложность / Complexity
/// O(outer · inner · (nnz + k³)); итеративно, буферы внутренней задачи вне её цикла.
/// O(outer · inner · (nnz + k³)); iterative, inner buffers outside its loop.
pub fn augmented_lagrangian(
    p: &dyn Problem,
    ineq: &[&dyn Inequality],
    x: &mut [f64],
    opt: &AlOptions,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if !opt.mu0.is_finite()
        || opt.mu0 <= 0.0
        || !opt.mu_up.is_finite()
        || opt.mu_up <= 1.0
        || !opt.tol.is_finite()
        || opt.tol <= 0.0
    {
        return Err(Error::InvalidModel("numeric: invalid AL options"));
    }
    if n == 0 {
        return Ok(stats(0, 0.0, 0.0, 0, SolveStatus::Solved));
    }
    let k = ineq.len();
    let lm_opt = LmOptions {
        lambda0: LM_LAMBDA0,
        lambda_up: LM_NU,
        lambda_down: 1.0 / 3.0,
        max_iters: opt.inner_iters,
        geodesic: true,
        marquardt_scaling: true,
    };
    let mut lambda: Vec<f64> = vec![opt.lambda0; k];
    let mut mu = opt.mu0;
    let mut ws = Workspace::with_capacity(n, m.saturating_add(k), 0);
    let mut r: Vec<f64> = vec![0.0; m];
    let mut best: Vec<f64> = x.to_vec();
    let mut best_merit = f64::INFINITY;
    let mut prev_violation = f64::INFINITY;
    let budget_iters = u32::try_from(b.max_iters).unwrap_or(u32::MAX);
    let mut total_iters: u32 = 0;
    let mut total_fact: u32 = 0;
    let mut step = 0.0;
    let mut outer: u32 = 0;

    let status = loop {
        if outer % BUDGET_CHECK_EVERY == 0 && exhausted(b, total_iters) {
            break SolveStatus::Timeout;
        }
        if outer >= opt.outer_iters || total_iters >= budget_iters {
            break SolveStatus::Timeout;
        }
        let inner = AlProblem {
            base: p,
            ineq,
            lambda: lambda.clone(),
            mu,
            rbuf: RefCell::new(vec![0.0; m]),
            jbuf: RefCell::new(Coo::default()),
        };
        let remaining = budget_iters.saturating_sub(total_iters).max(1);
        let inner_budget = Budget {
            deadline_us: b.deadline_us,
            max_iters: remaining,
            max_memory: b.max_memory,
        };
        let st = levenberg_marquardt(&inner, x, &mut ws, &lm_opt, &inner_budget)?;
        total_iters = total_iters.saturating_add(st.iters);
        total_fact = total_fact.saturating_add(st.factorizations);
        step = st.step_norm;
        clamp(x, p.bounds());

        eval(p, x, &mut r)?;
        let rn = norm2(&r);
        let mut violation: f64 = 0.0;
        for (i, g) in ineq.iter().enumerate() {
            let v = g.value(x);
            if v > violation {
                violation = v;
            }
            let lam = lambda.get(i).copied().unwrap_or(0.0);
            let updated = (lam + mu * v).max(0.0);
            if let Some(slot) = lambda.get_mut(i) {
                *slot = updated;
            }
        }
        let merit = rn + violation;
        if merit < best_merit {
            best_merit = merit;
            best.copy_from_slice(x);
        }
        if st.status == SolveStatus::Solved && violation <= opt.tol {
            break SolveStatus::Solved;
        }
        if violation > AL_PROGRESS * prev_violation {
            mu = (mu * opt.mu_up).min(opt.mu_max);
        }
        prev_violation = violation;
        outer = outer.saturating_add(1);
    };

    if status == SolveStatus::Timeout {
        for (i, v) in x.iter_mut().enumerate() {
            *v = best.get(i).copied().unwrap_or(0.0);
        }
    }
    eval(p, x, &mut r)?;
    Ok(stats(
        total_iters,
        norm2(&r),
        step,
        total_fact,
        status,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture, HalfSpace};

    #[test]
    fn violated_bound_is_enforced() {
        let p = Fixture::square();
        let c = HalfSpace { idx: 0, limit: 1.0 };
        let ineq: [&dyn Inequality; 1] = [&c];
        let mut x = p.start(0.0);
        let s = augmented_lagrangian(&p, &ineq, &mut x, &AlOptions::default(), &budget(2000)).unwrap();
        assert!(x[0] <= 1.0 + 1.0e-3);
        assert!((x[1] - 3.0).abs() <= 1.0e-2);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn empty_inequalities_reduce_to_lm() {
        let p = Fixture::square();
        let ineq: [&dyn Inequality; 0] = [];
        let mut x = p.start(0.0);
        let s = augmented_lagrangian(&p, &ineq, &mut x, &AlOptions::default(), &budget(500)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!((x[0] - 2.0).abs() <= 1.0e-6);
    }

    #[test]
    fn invalid_options_are_rejected() {
        let p = Fixture::square();
        let ineq: [&dyn Inequality; 0] = [];
        let mut x = p.start(0.0);
        let mut bad = AlOptions::default();
        bad.mu0 = 0.0;
        assert!(augmented_lagrangian(&p, &ineq, &mut x, &bad, &budget(10)).is_err());
    }

    #[test]
    fn exhausted_budget_returns_best_partial() {
        let p = Fixture::nonlinear();
        let c = HalfSpace { idx: 0, limit: 1.0 };
        let ineq: [&dyn Inequality; 1] = [&c];
        let mut x = p.start(30.0);
        let s = augmented_lagrangian(&p, &ineq, &mut x, &AlOptions::default(), &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn solve_is_bitwise_deterministic() {
        let p = Fixture::square();
        let c = HalfSpace { idx: 0, limit: 1.0 };
        let ineq: [&dyn Inequality; 1] = [&c];
        let mut a = p.start(0.0);
        let mut d = p.start(0.0);
        augmented_lagrangian(&p, &ineq, &mut a, &AlOptions::default(), &budget(500)).unwrap();
        augmented_lagrangian(&p, &ineq, &mut d, &AlOptions::default(), &budget(500)).unwrap();
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            d.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }
}
