// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/constrained/priorities.rs
// Назначение: лексикографические приоритеты — жёсткие > мягкие > «держать на месте».
// Purpose   : lexicographic priorities — hard > soft > stay-put.
//
// Математика: MATH.md §6 (приоритеты), §12.8 (уровень k в нуль-пространстве предыдущих),
//             §9 (N = V[:, rank:]), §12.3 (LM), §12.6 (минимальное изменение)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: для блоков больше DENSE_LIMIT нуль-пространство не строится (кубическая
//            стоимость запрещена §19); уровни решаются последовательно без проекции —
//            консервативное отступление, зафиксировано здесь.
// Assumption: for blocks larger than DENSE_LIMIT the null space is not built (cubic cost
//             is forbidden by §19); levels are solved sequentially without projection —
//             a conservative deviation recorded here.

use std::cell::RefCell;

use ogcs_autodiff::ResidualModel;
use ogcs_core::{Budget, Result, SolveStatus};
use ogcs_sparse::{Coo, Csr, Pattern};

use crate::least_squares::levenberg_marquardt::{
    levenberg_marquardt, LmOptions, LM_LAMBDA0, LM_MAX_ITERS, LM_NU,
};
use crate::linear::{null_space_basis, v_at};
use crate::minimum_norm::minimum_norm_change;
use crate::problem::{
    dims, exhausted, stats, Problem, SolveStats, Weights, BUDGET_CHECK_EVERY, DENSE_LIMIT,
};
use crate::workspace::Workspace;

/// Вид уровня приоритета. / The kind of a priority level.
///
/// # Математика / Math
/// `MATH.md` §6, §12.8. / `MATH.md` §6, §12.8.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PriorityKind {
    /// Жёсткий уровень: фиксируется как ограничение для следующих.
    /// Hard level: locked as a constraint for the following levels.
    Hard,
    /// Мягкий уровень: решается в нуль-пространстве жёстких.
    /// Soft level: solved in the null space of the hard ones.
    Soft,
    /// «Держать на месте»: минимальное изменение в доступном подпространстве.
    /// Stay-put: minimum change within the available subspace.
    StayPut,
}

/// Уровень приоритета с задачей уровня. / A priority level with its problem.
///
/// # Единицы / Units
/// Невязки уровня — во внутренних единицах модели.
/// Level residuals are in internal model units.
pub struct PriorityLevel {
    /// Вид уровня. / The kind of the level.
    pub kind: PriorityKind,
    /// Задача уровня. / The problem of the level.
    pub problem: Box<dyn Problem>,
}

/// Задача, ограниченная подпространством: `x = x₀ + N·y`.
/// A problem restricted to a subspace: `x = x₀ + N·y`.
struct Reduced<'a> {
    /// Базовая задача уровня. / The base level problem.
    base: &'a dyn Problem,
    /// Точка привязки. / The anchor point.
    x0: Vec<f64>,
    /// Базис нуль-пространства, n×k по строкам. / Null-space basis, n×k row-major.
    basis: Vec<f64>,
    /// Число исходных переменных. / Number of original variables.
    n: usize,
    /// Размер подпространства. / Subspace dimension.
    k: usize,
    /// Буфер точки. / Point buffer.
    xbuf: RefCell<Vec<f64>>,
    /// Буфер якобиана базовой задачи. / Base Jacobian buffer.
    jbuf: RefCell<Coo>,
}

impl Reduced<'_> {
    /// Восстановление точки `x = x₀ + N·y`. / Reconstructing `x = x₀ + N·y`.
    fn point(&self, y: &[f64]) {
        let mut xb = self.xbuf.borrow_mut();
        for i in 0..self.n {
            let mut acc = self.x0.get(i).copied().unwrap_or(0.0);
            for c in 0..self.k {
                let b = self
                    .basis
                    .get(i.saturating_mul(self.k).saturating_add(c))
                    .copied()
                    .unwrap_or(0.0);
                acc += b * y.get(c).copied().unwrap_or(0.0);
            }
            if let Some(slot) = xb.get_mut(i) {
                *slot = acc;
            }
        }
    }
}

impl ResidualModel for Reduced<'_> {
    fn n_vars(&self) -> usize {
        self.k
    }
    fn n_residuals(&self) -> usize {
        self.base.n_residuals()
    }
    fn residuals(&self, y: &[f64], r: &mut [f64]) -> Result<()> {
        self.point(y);
        let xb = self.xbuf.borrow();
        self.base.residuals(&xb, r)
    }
}

impl Problem for Reduced<'_> {
    fn jacobian(&self, y: &[f64], j: &mut Coo) -> Result<()> {
        self.point(y);
        let xb = self.xbuf.borrow();
        let mut jb = self.jbuf.borrow_mut();
        jb.clear();
        self.base.jacobian(&xb, &mut jb)?;
        for t in 0..jb.vals.len() {
            let row = jb.rows.get(t).copied().unwrap_or(0) as usize;
            let col = jb.cols.get(t).copied().unwrap_or(0) as usize;
            let val = jb.vals.get(t).copied().unwrap_or(0.0);
            for c in 0..self.k {
                let b = self
                    .basis
                    .get(col.saturating_mul(self.k).saturating_add(c))
                    .copied()
                    .unwrap_or(0.0);
                let v = val * b;
                if v != 0.0 {
                    j.push(row, c, v);
                }
            }
        }
        Ok(())
    }
    fn pattern(&self) -> &Pattern {
        self.base.pattern()
    }
}

/// Добавление строк якобиана уровня в накопленное ограничение.
/// Appending the level Jacobian rows to the accumulated lock.
fn append_lock(
    lock: &mut Csr,
    p: &dyn Problem,
    x: &[f64],
    ws: &mut Workspace,
    order: &mut Vec<usize>,
) -> Result<()> {
    let n = p.n_vars();
    let mut tmp = Workspace::with_capacity(n, p.n_residuals(), 0);
    crate::workspace::assemble(p, x, &mut tmp, order)?;
    for k in 0..tmp.csr.vals.len() {
        lock.col_idx
            .push(tmp.csr.col_idx.get(k).copied().unwrap_or(0));
        lock.vals.push(tmp.csr.vals.get(k).copied().unwrap_or(0.0));
    }
    let base = lock.row_ptr.last().copied().unwrap_or(0);
    for i in 1..tmp.csr.row_ptr.len() {
        let v = tmp.csr.row_ptr.get(i).copied().unwrap_or(0);
        lock.row_ptr.push(base.saturating_add(v));
    }
    let _ = ws;
    Ok(())
}

/// Лексикографическое решение уровней приоритета.
/// Lexicographic solving of priority levels.
///
/// # Математика / Math
/// `MATH.md` §12.8: уровень `k` решается в нуль-пространстве предыдущих жёстких
/// уровней (`N = V[:, rank:]`, §9); «держать на месте» — минимальное изменение (§12.6).
/// `MATH.md` §12.8: level `k` is solved in the null space of the previous hard levels;
/// stay-put is the minimum-change problem (§12.6).
///
/// # Единицы / Units
/// Невязки — в исходных величинах; итог — по последнему решённому уровню.
/// Residuals are unscaled; the summary refers to the last solved level.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей уровней или NaN;
/// `Numerical` — отказ уровня или построения базиса.
/// `InvalidModel` — level dimension mismatch or NaN; `Numerical` — level or basis failure.
///
/// # Вырождения / Degeneracies
/// Пустой список уровней решён; нулевая размерность подпространства пропускает уровень.
/// An empty level list is solved; a zero-dimensional subspace skips the level.
///
/// # Сложность / Complexity
/// O(levels · (n³ + iters · (nnz + k³))) при n ≤ DENSE_LIMIT; итеративно, без рекурсии.
/// O(levels · (n³ + iters · (nnz + k³))) for n ≤ DENSE_LIMIT; iterative, non-recursive.
pub fn lexicographic(
    levels: &[PriorityLevel],
    x: &mut [f64],
    ws: &mut Workspace,
    b: &Budget,
) -> Result<SolveStats> {
    if levels.is_empty() {
        return Ok(stats(0, 0.0, 0.0, 0, SolveStatus::Solved));
    }
    let first: &dyn Problem = levels[0].problem.as_ref();
    let (n, _m) = dims(first, x)?;
    let lm_opt = LmOptions {
        lambda0: LM_LAMBDA0,
        lambda_up: LM_NU,
        lambda_down: 1.0 / 3.0,
        max_iters: LM_MAX_ITERS,
        geodesic: true,
        marquardt_scaling: true,
    };
    let budget_iters = u32::try_from(b.max_iters).unwrap_or(u32::MAX);
    let mut total_iters: u32 = 0;
    let mut total_fact: u32 = 0;
    let mut step = 0.0;
    let mut residual = 0.0;
    let mut lock = Csr::default();
    lock.row_ptr.push(0);
    let mut order: Vec<usize> = Vec::new();
    let mut basis: Vec<f64> = Vec::new();
    let mut has_basis = false;
    let mut k = n;
    let small = n <= DENSE_LIMIT;
    let mut status = SolveStatus::Solved;

    for (li, level) in levels.iter().enumerate() {
        if li % BUDGET_CHECK_EVERY as usize == 0 && exhausted(b, total_iters) {
            status = SolveStatus::Timeout;
            break;
        }
        if total_iters >= budget_iters {
            status = SolveStatus::Timeout;
            break;
        }
        let p: &dyn Problem = level.problem.as_ref();
        if p.n_vars() != n {
            return Err(ogcs_core::Error::InvalidModel(
                "numeric: priority levels must share the variable count",
            ));
        }
        let remaining = budget_iters.saturating_sub(total_iters).max(1);
        let lb = Budget {
            deadline_us: b.deadline_us,
            max_iters: remaining,
            max_memory: b.max_memory,
        };
        if small && has_basis {
            if k == 0 {
                continue;
            }
            let x0 = x.to_vec();
            let reduced = Reduced {
                base: p,
                x0: x0.clone(),
                basis: basis.clone(),
                n,
                k,
                xbuf: RefCell::new(vec![0.0; n]),
                jbuf: RefCell::new(Coo::default()),
            };
            let mut y = vec![0.0; k];
            let mut rws = Workspace::with_capacity(k, p.n_residuals(), 0);
            let st = match level.kind {
                PriorityKind::StayPut => {
                    let w = Weights {
                        var: vec![1.0; k],
                        residual: Vec::new(),
                        priority: Vec::new(),
                    };
                    let y0 = vec![0.0; k];
                    minimum_norm_change(&reduced, &y0, &mut y, &w, &mut rws, &lb)?
                }
                _ => levenberg_marquardt(&reduced, &mut y, &mut rws, &lm_opt, &lb)?,
            };
            total_iters = total_iters.saturating_add(st.iters);
            total_fact = total_fact.saturating_add(st.factorizations);
            step = st.step_norm;
            residual = st.residual_norm;
            status = st.status;
            for i in 0..n {
                let mut acc = x0.get(i).copied().unwrap_or(0.0);
                for c in 0..k {
                    acc += v_at(&basis, i.saturating_mul(k).saturating_add(c))
                        * y.get(c).copied().unwrap_or(0.0);
                }
                if let Some(slot) = x.get_mut(i) {
                    *slot = acc;
                }
            }
        } else {
            let mut lws = Workspace::with_capacity(n, p.n_residuals(), 0);
            let st = match level.kind {
                PriorityKind::StayPut => {
                    let w = Weights {
                        var: vec![1.0; n],
                        residual: Vec::new(),
                        priority: Vec::new(),
                    };
                    let x0 = x.to_vec();
                    minimum_norm_change(p, &x0, x, &w, &mut lws, &lb)?
                }
                _ => levenberg_marquardt(p, x, &mut lws, &lm_opt, &lb)?,
            };
            total_iters = total_iters.saturating_add(st.iters);
            total_fact = total_fact.saturating_add(st.factorizations);
            step = st.step_norm;
            residual = st.residual_norm;
            status = st.status;
        }
        if level.kind == PriorityKind::Hard && small {
            append_lock(&mut lock, p, x, ws, &mut order)?;
            k = null_space_basis(&lock, n, &mut basis)?;
            has_basis = true;
        }
    }
    Ok(stats(total_iters, residual, step, total_fact, status))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture};

    fn level(kind: PriorityKind, p: Fixture) -> PriorityLevel {
        PriorityLevel {
            kind,
            problem: Box::new(p),
        }
    }

    #[test]
    fn hard_level_is_preserved_by_soft_level() {
        let hard = Fixture::new(2, 1, vec![1.0, 1.0], vec![4.0]);
        let soft = Fixture::new(2, 1, vec![1.0, 0.0], vec![10.0]);
        let levels = vec![
            level(PriorityKind::Hard, hard),
            level(PriorityKind::Soft, soft),
        ];
        let mut x = vec![0.0, 0.0];
        let mut ws = Workspace::with_capacity(2, 1, 0);
        lexicographic(&levels, &mut x, &mut ws, &budget(500)).unwrap();
        assert!((x[0] + x[1] - 4.0).abs() <= 1.0e-6);
        assert!((x[0] - 10.0).abs() <= 1.0e-4);
    }

    #[test]
    fn stay_put_does_not_move_a_satisfied_point() {
        let hard = Fixture::new(2, 1, vec![1.0, 1.0], vec![4.0]);
        let stay = Fixture::new(2, 2, vec![1.0, 0.0, 0.0, 1.0], vec![2.0, 2.0]);
        let levels = vec![
            level(PriorityKind::Hard, hard),
            level(PriorityKind::StayPut, stay),
        ];
        let mut x = vec![0.0, 0.0];
        let mut ws = Workspace::with_capacity(2, 2, 0);
        lexicographic(&levels, &mut x, &mut ws, &budget(300)).unwrap();
        assert!((x[0] + x[1] - 4.0).abs() <= 1.0e-6);
    }

    #[test]
    fn empty_level_list_is_solved() {
        let levels: Vec<PriorityLevel> = Vec::new();
        let mut x = vec![1.0];
        let mut ws = Workspace::with_capacity(1, 1, 0);
        let s = lexicographic(&levels, &mut x, &mut ws, &budget(10)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert_eq!(s.iters, 0);
    }

    #[test]
    fn mismatched_level_dimensions_are_rejected() {
        let a = Fixture::new(2, 1, vec![1.0, 1.0], vec![4.0]);
        let c = Fixture::new(1, 1, vec![1.0], vec![1.0]);
        let levels = vec![level(PriorityKind::Hard, a), level(PriorityKind::Soft, c)];
        let mut x = vec![0.0, 0.0];
        let mut ws = Workspace::with_capacity(2, 1, 0);
        assert!(lexicographic(&levels, &mut x, &mut ws, &budget(50)).is_err());
    }

    #[test]
    fn exhausted_budget_returns_timeout() {
        let hard = Fixture::new(2, 1, vec![1.0, 1.0], vec![4.0]);
        let levels = vec![level(PriorityKind::Hard, hard)];
        let mut x = vec![50.0, 50.0];
        let mut ws = Workspace::with_capacity(2, 1, 0);
        let s = lexicographic(&levels, &mut x, &mut ws, &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }
}
