// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/homotopy/continuation.rs
// Назначение: продолжение по параметру между двумя задачами — последняя ступень лестницы.
// Purpose   : parameter continuation between two problems — the last rung of the ladder.
//
// Математика: MATH.md §12.9 (H(x,s), касательная [H_x H_s], предиктор/корректор,
//             адаптация шага, отказ при ds < DS_MIN), §20 (HOMOTOPY_* константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: параметры задач непрозрачны, поэтому гомотопия строится на невязках:
//              H(x,s) = (1−s)·F_start(x) + s·F_target(x); H_s = F_target − F_start точно.
//              Это ближайший описанный метод (§12.9) при недоступных значениях размеров.
// Assumption 1: problem parameters are opaque, so the homotopy is built on residuals:
//               H(x,s) = (1−s)·F_start(x) + s·F_target(x); H_s is exact. This is the
//               closest described method (§12.9) when dimension values are unavailable.
// Допущение 2: start и target обязаны совпадать по n_vars и n_residuals.
// Assumption 2: start and target must agree in n_vars and n_residuals.
// Допущение 3: при m ≥ n+1 или большом блоке касательная заменяется нормированной секущей.
// Assumption 3: for m ≥ n+1 or a large block the tangent is replaced by a normalised secant.
// Буферы адаптера гомотопии создаются один раз; параметр s меняется через Cell.
// The homotopy adapter buffers are created once; the parameter s changes through a Cell.

use std::cell::{Cell, RefCell};

use ogcs_autodiff::ResidualModel;
use ogcs_core::{Budget, Error, Result, SolveStatus};
use ogcs_sparse::{Coo, Pattern};

use crate::homotopy::path_tracking::{
    validate_step, PathTracker, HOMOTOPY_DS_MAX, HOMOTOPY_DS_MIN,
};
use crate::linear::{at, orth_complement_last, set, v_at, v_set, LinScratch};
use crate::problem::{
    dims, eval, exhausted, norm2, stats, Problem, SolveStats, BUDGET_CHECK_EVERY, DENSE_LIMIT,
    TAU_RESIDUAL,
};
use crate::workspace::{assemble, dense_from_csr, Workspace};

/// Лимит шагов продолжения, `MATH.md` §20: HOMOTOPY_MAX_STEPS = 64.
/// Continuation step cap, `MATH.md` §20: HOMOTOPY_MAX_STEPS = 64.
pub(crate) const HOMOTOPY_MAX_STEPS: u32 = 64;

/// Настройки продолжения. / Continuation options.
///
/// # Математика / Math
/// `MATH.md` §12.9, §20. / `MATH.md` §12.9, §20.
///
/// # Единицы / Units
/// Шаги безразмерны (s ∈ [0,1]). / The steps are dimensionless (s ∈ [0,1]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HomotopyOptions {
    /// Лимит шагов продолжения. / Continuation step cap.
    pub max_steps: u32,
    /// Начальный шаг. / Initial step.
    pub ds0: f64,
    /// Минимальный шаг (ниже — отказ блока). / Minimum step (below it the block fails).
    pub ds_min: f64,
}

/// Гомотопия между двумя задачами на уровне невязок.
/// A residual-level homotopy between two problems.
struct HomotopyProblem<'a> {
    /// Начальная задача. / The start problem.
    start: &'a dyn Problem,
    /// Целевая задача. / The target problem.
    target: &'a dyn Problem,
    /// Параметр продолжения. / The continuation parameter.
    s: Cell<f64>,
    /// Буфер невязок старта. / Start residual buffer.
    r0: RefCell<Vec<f64>>,
    /// Буфер невязок цели. / Target residual buffer.
    r1: RefCell<Vec<f64>>,
    /// Буфер якобиана старта. / Start Jacobian buffer.
    j0: RefCell<Coo>,
    /// Буфер якобиана цели. / Target Jacobian buffer.
    j1: RefCell<Coo>,
}

impl ResidualModel for HomotopyProblem<'_> {
    fn n_vars(&self) -> usize {
        self.target.n_vars()
    }
    fn n_residuals(&self) -> usize {
        self.target.n_residuals()
    }
    fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()> {
        let m = self.n_residuals();
        let s = self.s.get();
        let mut a = self.r0.borrow_mut();
        let mut b = self.r1.borrow_mut();
        self.start.residuals(x, &mut a)?;
        self.target.residuals(x, &mut b)?;
        let w0 = 1.0 - s;
        for (i, slot) in r.iter_mut().enumerate().take(m) {
            *slot = w0 * a.get(i).copied().unwrap_or(0.0) + s * b.get(i).copied().unwrap_or(0.0);
        }
        Ok(())
    }
}

impl Problem for HomotopyProblem<'_> {
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()> {
        let _n = self.n_vars();
        let _m = self.n_residuals();
        let s = self.s.get();
        let w0 = 1.0 - s;
        let mut ja = self.j0.borrow_mut();
        let mut jb = self.j1.borrow_mut();
        ja.clear();
        jb.clear();
        self.start.jacobian(x, &mut ja)?;
        self.target.jacobian(x, &mut jb)?;
        for k in 0..ja.vals.len() {
            j.rows.push(ja.rows.get(k).copied().unwrap_or(0));
            j.cols.push(ja.cols.get(k).copied().unwrap_or(0));
            j.vals.push(w0 * ja.vals.get(k).copied().unwrap_or(0.0));
        }
        for k in 0..jb.vals.len() {
            j.rows.push(jb.rows.get(k).copied().unwrap_or(0));
            j.cols.push(jb.cols.get(k).copied().unwrap_or(0));
            j.vals.push(s * jb.vals.get(k).copied().unwrap_or(0.0));
        }
        Ok(())
    }
    fn pattern(&self) -> &Pattern {
        self.target.pattern()
    }
}

/// Продолжение от начальной задачи к целевой.
/// Continuation from the start problem to the target one.
///
/// # Математика / Math
/// `MATH.md` §12.9: `H(x,s) = F(x; d(s))`, `s: 0 → 1`; предиктор по касательной
/// `[H_x H_s]·[ẋ;ṡ] = 0`, корректор, адаптация шага, отказ при `ds < DS_MIN`.
/// `MATH.md` §12.9: the homotopy, the tangent predictor, the corrector, step adaptation
/// and failure below `DS_MIN`.
///
/// # Единицы / Units
/// Итоговая невязка — целевая, в исходных величинах.
/// The final residual is the target one, unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей задач, неверные шаги, NaN;
/// `Numerical` — отказ корректора при минимальном шаге.
/// `InvalidModel` — problem dimension mismatch, invalid steps, NaN;
/// `Numerical` — corrector failure at the minimum step.
///
/// # Вырождения / Degeneracies
/// Совпадающие задачи дают немедленную сходимость; пустой блок решён.
/// Identical problems converge immediately; an empty block is solved.
///
/// # Сложность / Complexity
/// O(steps · (nnz + (n+1)³)) для малых блоков; итеративно, без рекурсии;
/// буферы выделяются до цикла шагов.
/// O(steps · (nnz + (n+1)³)) for small blocks; iterative, non-recursive; buffers are
/// allocated before the step loop.
pub fn continuation(
    start: &dyn Problem,
    target: &dyn Problem,
    x: &mut [f64],
    opt: &HomotopyOptions,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(target, x)?;
    if start.n_vars() != n || start.n_residuals() != m {
        return Err(Error::InvalidModel(
            "numeric: homotopy endpoints differ in shape",
        ));
    }
    validate_step(opt.ds0, opt.ds_min)?;
    if n == 0 {
        return Ok(stats(0, 0.0, 0.0, 0, SolveStatus::Solved));
    }
    let mut tracker = PathTracker {
        s: 0.0,
        ds: opt.ds0.min(HOMOTOPY_DS_MAX),
    };
    let mut ws = Workspace::with_capacity(n, m, 0);
    let mut scratch = LinScratch::new(m, n.saturating_add(1));
    let mut order: Vec<usize> = Vec::new();
    let mut tangent: Vec<f64> = vec![0.0; n.saturating_add(1)];
    let mut dense: Vec<f64> = vec![0.0; m.saturating_mul(n)];
    let mut trial: Vec<f64> = vec![0.0; n];
    let mut r0: Vec<f64> = vec![0.0; m];
    let mut r1: Vec<f64> = vec![0.0; m];
    let mut rt: Vec<f64> = vec![0.0; m];
    let mut x_prev: Vec<f64> = x.to_vec();
    let mut best: Vec<f64> = x.to_vec();
    let mut best_res = f64::INFINITY;
    let hp = HomotopyProblem {
        start,
        target,
        s: Cell::new(0.0),
        r0: RefCell::new(vec![0.0; m]),
        r1: RefCell::new(vec![0.0; m]),
        j0: RefCell::new(Coo::default()),
        j1: RefCell::new(Coo::default()),
    };
    let budget_iters = u32::try_from(b.max_iters).unwrap_or(u32::MAX);
    let max_steps = opt.max_steps.min(HOMOTOPY_MAX_STEPS);
    let mut steps: u32 = 0;
    let mut iters: u32 = 0;
    let mut corrections: u32 = 0;
    let mut step_norm = 0.0;

    let start_iters = tracker.correct(start, x)?;
    iters = iters.saturating_add(start_iters);
    corrections = corrections.saturating_add(1);

    let status = loop {
        if steps % BUDGET_CHECK_EVERY == 0 && exhausted(b, iters) {
            break SolveStatus::Timeout;
        }
        if steps >= max_steps || iters >= budget_iters {
            break SolveStatus::Timeout;
        }
        eval(target, x, &mut rt)?;
        let rn = norm2(&rt);
        if rn < best_res {
            best_res = rn;
            best.copy_from_slice(x);
        }
        if tracker.s >= 1.0 {
            break SolveStatus::Solved;
        }
        hp.s.set(tracker.s);
        let mut usable_tangent = false;
        if n.saturating_add(1) <= DENSE_LIMIT && m <= DENSE_LIMIT && m < n.saturating_add(1) {
            assemble(&hp, x, &mut ws, &mut order)?;
            dense_from_csr(&ws.csr, n, &mut dense);
            eval(start, x, &mut r0)?;
            eval(target, x, &mut r1)?;
            for i in 0..m {
                for k in 0..n {
                    let v = at(&dense, i, k, n);
                    set(&mut scratch.a, k, i, m, v);
                }
                let hs = v_at(&r1, i) - v_at(&r0, i);
                set(&mut scratch.a, n, i, m, hs);
            }
            if orth_complement_last(&mut scratch, n.saturating_add(1), m, &mut tangent).is_ok() {
                usable_tangent = true;
            }
        }
        if !usable_tangent {
            for i in 0..n {
                let d = v_at(x, i) - v_at(&x_prev, i);
                v_set(&mut tangent, i, d);
            }
            v_set(&mut tangent, n, 1.0);
            let tn = norm2(&tangent);
            if tn > 0.0 {
                for v in tangent.iter_mut() {
                    *v /= tn;
                }
            }
        }
        let last = tangent.len().saturating_sub(1);
        if v_at(&tangent, last) < 0.0 {
            for v in tangent.iter_mut() {
                *v = -*v;
            }
        }
        x_prev.copy_from_slice(x);
        let s_prev = tracker.s;
        tracker.predict(&mut tangent);
        if tracker.s > 1.0 {
            let overshoot = tracker.s - 1.0;
            let sdot = v_at(&tangent, last);
            if sdot.abs() > 0.0 {
                let scale = ((sdot - overshoot) / sdot).max(0.0);
                for v in tangent.iter_mut().take(n) {
                    *v *= scale;
                }
            }
            tracker.s = 1.0;
        }
        trial.copy_from_slice(x);
        for i in 0..n {
            let cur = v_at(&trial, i);
            let d = v_at(&tangent, i);
            v_set(&mut trial, i, cur + d);
        }
        step_norm = norm2(&tangent);
        hp.s.set(tracker.s);
        let corrected = if tracker.s >= 1.0 {
            tracker.correct(target, &mut trial)
        } else {
            tracker.correct(&hp, &mut trial)
        };
        match corrected {
            Ok(k) => {
                iters = iters.saturating_add(k);
                corrections = corrections.saturating_add(1);
                x.copy_from_slice(&trial);
                tracker.adapt_step(true, k);
            }
            Err(_) => {
                tracker.s = s_prev;
                tracker.adapt_step(false, 0);
                if tracker.ds < opt.ds_min.max(HOMOTOPY_DS_MIN) {
                    break SolveStatus::Timeout;
                }
            }
        }
        steps = steps.saturating_add(1);
    };

    if status == SolveStatus::Timeout {
        for (i, v) in x.iter_mut().enumerate() {
            *v = best.get(i).copied().unwrap_or(0.0);
        }
    } else if let Ok(k) = tracker.correct(target, x) {
        iters = iters.saturating_add(k);
        corrections = corrections.saturating_add(1);
    }
    eval(target, x, &mut rt)?;
    let rn = norm2(&rt);
    let final_status = if status == SolveStatus::Solved && rn <= TAU_RESIDUAL {
        SolveStatus::Solved
    } else {
        SolveStatus::Timeout
    };
    Ok(stats(iters, rn, step_norm, corrections, final_status))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture};
    use crate::problem::TAU_RESIDUAL as TOL;

    fn opt() -> HomotopyOptions {
        HomotopyOptions {
            max_steps: HOMOTOPY_MAX_STEPS,
            ds0: 0.1,
            ds_min: HOMOTOPY_DS_MIN,
        }
    }

    #[test]
    fn continuation_reaches_the_target_solution() {
        let start = Fixture::new(2, 2, vec![2.0, 0.0, 0.0, 3.0], vec![0.0, 0.0]);
        let target = Fixture::square();
        let mut x = vec![0.0, 0.0];
        let s = continuation(&start, &target, &mut x, &opt(), &budget(4000)).unwrap();
        assert!(s.residual_norm <= TOL);
        assert!((x[0] - 2.0).abs() <= 1.0e-4);
        assert!((x[1] - 3.0).abs() <= 1.0e-4);
    }

    #[test]
    fn identical_endpoints_converge_immediately() {
        let p = Fixture::square();
        let mut x = vec![2.0, 3.0];
        let s = continuation(&p, &p, &mut x, &opt(), &budget(500)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!(s.residual_norm <= TOL);
    }

    #[test]
    fn shape_mismatch_is_rejected() {
        let start = Fixture::under();
        let target = Fixture::square();
        let mut x = vec![0.0, 0.0];
        assert!(continuation(&start, &target, &mut x, &opt(), &budget(10)).is_err());
    }

    #[test]
    fn invalid_step_options_are_rejected() {
        let p = Fixture::square();
        let mut x = p.start(0.0);
        let mut bad = opt();
        bad.ds0 = 0.0;
        assert!(continuation(&p, &p, &mut x, &bad, &budget(10)).is_err());
    }

    #[test]
    fn exhausted_budget_returns_best_partial() {
        let start = Fixture::new(2, 2, vec![2.0, 0.0, 0.0, 3.0], vec![0.0, 0.0]);
        let target = Fixture::nonlinear();
        let mut x = vec![40.0, 40.0];
        let s = continuation(&start, &target, &mut x, &opt(), &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn continuation_is_bitwise_deterministic() {
        let start = Fixture::new(2, 2, vec![2.0, 0.0, 0.0, 3.0], vec![0.0, 0.0]);
        let target = Fixture::square();
        let mut a = vec![0.0, 0.0];
        let mut c = vec![0.0, 0.0];
        continuation(&start, &target, &mut a, &opt(), &budget(4000)).unwrap();
        continuation(&start, &target, &mut c, &opt(), &budget(4000)).unwrap();
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            c.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }
}
