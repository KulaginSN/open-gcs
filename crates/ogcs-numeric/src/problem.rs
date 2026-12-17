// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/problem.rs
// Назначение: абстракция задачи, границы, веса, статистика решения и общие численные хелперы.
// Purpose   : problem abstraction, bounds, weights, solve statistics and shared numeric helpers.
//
// Математика: MATH.md §8 (компенсированное суммирование), §12 (мерит f = ½‖F‖²),
//             §20 (BUDGET_CHECK_EVERY, EPS_GUARD, TAU_*, DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: Budget проверяется по публичному полю max_iters (ENGINEERING.md B3);
//            токен отмены в сигнатурах контракта отсутствует, отмена доставляется бюджетом.
// Assumption: Budget is checked via the public max_iters field (ENGINEERING.md B3);
//             the contract signatures carry no cancellation token, cancellation arrives via Budget.
// Допущение: SolveStatus используется только в вариантах Converged и Timeout;
//            численный отказ возвращается как Error::Numerical.
// Assumption: SolveStatus is used only in the Converged and Timeout variants;
//             a numerical failure is returned as Error::Numerical.

use ogcs_autodiff::ResidualModel;
use ogcs_core::{Budget, Error, Result, SolveStatus};
use ogcs_sparse::{Coo, Pattern};

/// Границы переменных: `lo[i] ≤ x[i] ≤ hi[i]`.
/// Variable bounds: `lo[i] ≤ x[i] ≤ hi[i]`.
///
/// # Математика / Math
/// `MATH.md` §6: неравенства; проекция на коробку после шага.
/// `MATH.md` §6: inequalities; box projection after a step.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Internal dimensionless units.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Bounds {
    /// Нижние границы, по одной на переменную. / Lower bounds, one per variable.
    pub lo: Vec<f64>,
    /// Верхние границы, по одной на переменную. / Upper bounds, one per variable.
    pub hi: Vec<f64>,
}

/// Веса переменных, невязок и приоритеты.
/// Variable weights, residual weights and priorities.
///
/// # Математика / Math
/// `MATH.md` §12.6: `D = W⁻²`; §6: мягкие ограничения как `w·r`; §2: калибровочные
/// свободы гасятся весами, а не уравнениями.
/// `MATH.md` §12.6: `D = W⁻²`; §6: soft constraints as `w·r`; §2: gauge freedoms are
/// damped by weights, not by extra equations.
///
/// # Единицы / Units
/// Веса безразмерны; priority — уровень лексикографики.
/// Weights are dimensionless; priority is the lexicographic level.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Weights {
    /// Веса переменных `W` (положительные). / Variable weights `W` (positive).
    pub var: Vec<f64>,
    /// Веса невязок. / Residual weights.
    pub residual: Vec<f64>,
    /// Приоритет каждой невязки (0 — высший). / Priority of each residual (0 is the highest).
    pub priority: Vec<u8>,
}

impl Weights {
    /// Веса переменных с единичными весами невязок и нулевыми приоритетами.
    /// Variable weights with unit residual weights and zero priorities.
    pub fn from_vec(var: Vec<f64>) -> Self {
        let n = var.len();
        Self {
            var,
            residual: vec![1.0; n],
            priority: vec![0; n],
        }
    }
}

/// Нелинейная задача блока: невязки, якобиан, структура, границы и веса.
/// Nonlinear block problem: residuals, Jacobian, structure, bounds and weights.
///
/// # Математика / Math
/// `MATH.md` §12: `F(x) = 0` либо `min ½‖F(x)‖²`.
/// `MATH.md` §12: `F(x) = 0` or `min ½‖F(x)‖²`.
///
/// # Единицы / Units
/// Невязки масштабированы к единицам длины (`MATH.md` §3).
/// Residuals are scaled to length units (`MATH.md` §3).
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей или NaN; `Numerical` — отказ вычисления.
/// `InvalidModel` — dimension mismatch or NaN; `Numerical` — evaluation failure.
pub trait Problem: ResidualModel {
    /// Якобиан в COO; дубликаты суммируются при сборке CSR.
    /// Jacobian in COO; duplicates are summed during CSR assembly.
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()>;
    /// Структура разреженности (ключ символьного кэша).
    /// Sparsity pattern (the symbolic cache key).
    fn pattern(&self) -> &Pattern;
    /// Границы переменных, если заданы. / Variable bounds, if any.
    fn bounds(&self) -> Option<&Bounds> {
        None
    }
    /// Веса переменных и невязок, если заданы. / Variable and residual weights, if any.
    fn weights(&self) -> Option<&Weights> {
        None
    }
}

/// Неравенство `g(x) ≤ 0` численного слоя. / An inequality `g(x) ≤ 0` of the numeric layer.
///
/// # Математика / Math
/// `MATH.md` §6: активно при `g > −ε`; невязка `max(0, g)`.
/// `MATH.md` §6: active when `g > −ε`; residual `max(0, g)`.
pub trait Inequality {
    /// Значение `g(x)`. / The value `g(x)`.
    fn value(&self, x: &[f64]) -> f64;
    /// Градиент `∇g(x)` в `out` (длина n). / The gradient `∇g(x)` written to `out` (length n).
    fn gradient(&self, x: &[f64], out: &mut [f64]);
}

/// Статистика решения блока; метод пишет `solver::BlockResult` (D-005).
/// Block solve statistics; the method is written by `solver::BlockResult` (D-005).
///
/// # Математика / Math
/// `MATH.md` §12.12: нормы сходимости в исходных величинах.
/// `MATH.md` §12.12: convergence norms in unscaled quantities.
///
/// # Единицы / Units
/// Нормы — в единицах невязок и переменных; счётчики безразмерны.
/// Norms are in residual/variable units; the counters are dimensionless.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolveStats {
    /// Число выполненных итераций. / Number of performed iterations.
    pub iters: u32,
    /// Норма невязки ‖F‖₂ в исходных величинах. / Residual norm ‖F‖₂ in unscaled quantities.
    pub residual_norm: f64,
    /// Норма последнего шага ‖δ‖₂. / Norm of the last step ‖δ‖₂.
    pub step_norm: f64,
    /// Число факторизаций (численных разложений). / Number of factorizations (numeric decompositions).
    pub factorizations: u32,
    /// Итоговый статус. / The final status.
    pub status: SolveStatus,
}

impl Default for SolveStats {
    /// Пустая статистика: нули и статус `Solved` (пустой блок решён).
    /// Empty statistics: zeros and the `Solved` status (an empty block is solved).
    fn default() -> Self {
        Self {
            iters: 0,
            residual_norm: 0.0,
            step_norm: 0.0,
            factorizations: 0,
            status: SolveStatus::Solved,
        }
    }
}

/// Период проверки бюджета в итерациях, `MATH.md` §20: BUDGET_CHECK_EVERY = 16.
/// Budget check period in iterations, `MATH.md` §20: BUDGET_CHECK_EVERY = 16.
pub(crate) const BUDGET_CHECK_EVERY: u32 = 16;
/// Защита от деления на машинный ноль, `MATH.md` §20: EPS_GUARD = 1e-300.
/// Guard against division by machine zero, `MATH.md` §20: EPS_GUARD = 1e-300.
pub(crate) const EPS_GUARD: f64 = 1e-300;
/// Порог численного ранга, `MATH.md` §20: TAU_RANK = 1e-12.
/// Numerical rank threshold, `MATH.md` §20: TAU_RANK = 1e-12.
pub(crate) const TAU_RANK: f64 = 1e-12;
/// Относительный допуск невязки, `MATH.md` §20: TAU_RESIDUAL = 1e-9.
/// Relative residual tolerance, `MATH.md` §20: TAU_RESIDUAL = 1e-9.
pub(crate) const TAU_RESIDUAL: f64 = 1e-9;
/// Относительный критерий сходимости, `MATH.md` §20: TAU_RELATIVE = 1e-12.
/// Relative convergence criterion, `MATH.md` §20: TAU_RELATIVE = 1e-12.
pub(crate) const TAU_RELATIVE: f64 = 1e-12;
/// Порог плотного решателя, `MATH.md` §20: DENSE_LIMIT = 64.
/// Dense solver threshold, `MATH.md` §20: DENSE_LIMIT = 64.
pub(crate) const DENSE_LIMIT: usize = 64;
/// Шаг центральной разности, `MATH.md` §20: FD_H_REL = 6.06e-6.
/// Central difference step, `MATH.md` §20: FD_H_REL = 6.06e-6.
pub(crate) const FD_H_REL: f64 = 6.06e-6;

/// Проверка размерностей и конечности входа. / Dimension and finiteness check of the input.
pub(crate) fn dims(p: &dyn Problem, x: &[f64]) -> Result<(usize, usize)> {
    let n = p.n_vars();
    let m = p.n_residuals();
    if x.len() != n {
        return Err(Error::InvalidModel(
            "numeric: x length does not match n_vars",
        ));
    }
    if !all_finite(x) {
        return Err(Error::InvalidModel("numeric: non-finite starting point"));
    }
    Ok((n, m))
}

/// Вычисление невязок с проверкой длины и конечности.
/// Residual evaluation with length and finiteness checks.
pub(crate) fn eval(p: &dyn Problem, x: &[f64], r: &mut [f64]) -> Result<()> {
    if r.len() != p.n_residuals() {
        return Err(Error::InvalidModel(
            "numeric: residual buffer length mismatch",
        ));
    }
    p.residuals(x, r)?;
    if !all_finite(r) {
        return Err(numerical("numeric: non-finite residuals"));
    }
    Ok(())
}

/// Компенсированное суммирование Неймайера (`MATH.md` §8).
/// Neumaier compensated summation (`MATH.md` §8).
pub(crate) fn compensated_sum<I: Iterator<Item = f64>>(values: I) -> f64 {
    let mut s = 0.0;
    let mut c = 0.0;
    for x in values {
        let t = s + x;
        if s.abs() >= x.abs() {
            c += (s - t) + x;
        } else {
            c += (x - t) + s;
        }
        s = t;
    }
    s + c
}

/// Скалярное произведение с компенсированным суммированием.
/// Dot product with compensated summation.
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    compensated_sum(a.iter().zip(b.iter()).map(|(x, y)| x * y))
}

/// Евклидова норма. / Euclidean norm.
pub(crate) fn norm2(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// Норма ‖·‖∞. / The ‖·‖∞ norm.
pub(crate) fn norm_inf(a: &[f64]) -> f64 {
    let mut m: f64 = 0.0;
    for &v in a {
        let av = v.abs();
        if av > m {
            m = av;
        }
    }
    m
}

/// Мерит `f = ½‖F‖²` (`MATH.md` §12). / The merit `f = ½‖F‖²` (`MATH.md` §12).
pub(crate) fn cost(r: &[f64]) -> f64 {
    0.5 * dot(r, r)
}

/// Все элементы конечны. / All elements are finite.
pub(crate) fn all_finite(a: &[f64]) -> bool {
    a.iter().all(|v| v.is_finite())
}

/// Исчерпан ли лимит итераций бюджета. / Whether the budget iteration limit is exhausted.
pub(crate) fn exhausted(b: &Budget, it: u32) -> bool {
    let limit = b.max_iters as u64;
    u64::from(it) >= limit
}

/// Проекция на коробку границ. / Projection onto the bound box.
pub(crate) fn clamp(x: &mut [f64], bounds: Option<&Bounds>) {
    let Some(b) = bounds else { return };
    for (i, v) in x.iter_mut().enumerate() {
        if let Some(&lo) = b.lo.get(i) {
            if lo.is_finite() && *v < lo {
                *v = lo;
            }
        }
        if let Some(&hi) = b.hi.get(i) {
            if hi.is_finite() && *v > hi {
                *v = hi;
            }
        }
    }
}

/// Относительная норма шага ‖δ‖/(1 + ‖x‖) (`MATH.md` §12.12).
/// Relative step norm ‖δ‖/(1 + ‖x‖) (`MATH.md` §12.12).
pub(crate) fn rel_step(dx: &[f64], x: &[f64]) -> f64 {
    norm2(dx) / (1.0 + norm2(x))
}

/// Сборка статистики. / Statistics assembly.
pub(crate) fn stats(
    iters: u32,
    residual_norm: f64,
    step_norm: f64,
    factorizations: u32,
    status: SolveStatus,
) -> SolveStats {
    SolveStats {
        iters,
        residual_norm,
        step_norm,
        factorizations,
        status,
    }
}

/// Типизированная численная ошибка блока. / A typed numerical block error.
pub(crate) fn numerical(reason: &'static str) -> Error {
    Error::Numerical {
        block: 0,
        reason: reason.into(),
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::workspace::Workspace;

    // Приватная фикстура: линейно-квадратичная задача. / Private fixture: linear-quadratic problem.
    pub(crate) struct Fixture {
        pub n: usize,
        pub m: usize,
        pub a: Vec<f64>,
        pub b: Vec<f64>,
        pub quad: f64,
        pub pattern: Pattern,
        pub bounds: Option<Bounds>,
        pub weights: Option<Weights>,
    }

    impl Fixture {
        pub(crate) fn new(n: usize, m: usize, a: Vec<f64>, b: Vec<f64>) -> Self {
            Self {
                n,
                m,
                a,
                b,
                quad: 0.0,
                pattern: Pattern::default(),
                bounds: None,
                weights: None,
            }
        }

        pub(crate) fn square() -> Self {
            Self::new(2, 2, vec![2.0, 0.0, 0.0, 3.0], vec![4.0, 9.0])
        }

        pub(crate) fn under() -> Self {
            Self::new(3, 1, vec![1.0, 0.0, 0.0], vec![5.0])
        }

        pub(crate) fn over() -> Self {
            Self::new(1, 3, vec![1.0, 1.0, 1.0], vec![1.0, 2.0, 3.0])
        }

        pub(crate) fn singular() -> Self {
            Self::new(2, 2, vec![1.0, 1.0, 1.0, 1.0 + 1.0e-14], vec![2.0, 2.0])
        }

        pub(crate) fn nonlinear() -> Self {
            let mut f = Self::square();
            f.quad = 0.1;
            f
        }

        pub(crate) fn start(&self, v: f64) -> Vec<f64> {
            vec![v; self.n]
        }

        pub(crate) fn ws(&self) -> Workspace {
            Workspace::with_capacity(self.n, self.m, 0)
        }
    }

    pub(crate) fn budget(iters: u32) -> Budget {
        Budget {
            deadline_us: None,
            max_iters: iters,
            max_memory: usize::MAX,
        }
    }

    impl ResidualModel for Fixture {
        fn n_vars(&self) -> usize {
            self.n
        }
        fn n_residuals(&self) -> usize {
            self.m
        }
        fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()> {
            for i in 0..self.m {
                let mut acc = 0.0;
                for j in 0..self.n {
                    let a = self.a.get(i * self.n + j).copied().unwrap_or(0.0);
                    let xv = x.get(j).copied().unwrap_or(0.0);
                    acc += a * xv + self.quad * xv * xv;
                }
                let b = self.b.get(i).copied().unwrap_or(0.0);
                if let Some(slot) = r.get_mut(i) {
                    *slot = acc - b;
                }
            }
            Ok(())
        }
    }

    impl Problem for Fixture {
        fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()> {
            for i in 0..self.m {
                for k in 0..self.n {
                    let a = self.a.get(i * self.n + k).copied().unwrap_or(0.0);
                    let xv = x.get(k).copied().unwrap_or(0.0);
                    let v = a + 2.0 * self.quad * xv;
                    if v != 0.0 {
                        j.push(i, k, v);
                    }
                }
            }
            Ok(())
        }
        fn pattern(&self) -> &Pattern {
            &self.pattern
        }
        fn bounds(&self) -> Option<&Bounds> {
            self.bounds.as_ref()
        }
        fn weights(&self) -> Option<&Weights> {
            self.weights.as_ref()
        }
    }

    // Приватная фикстура неравенства x[idx] ≤ limit. / Private inequality fixture x[idx] ≤ limit.
    pub(crate) struct HalfSpace {
        pub idx: usize,
        pub limit: f64,
    }

    impl Inequality for HalfSpace {
        fn value(&self, x: &[f64]) -> f64 {
            x.get(self.idx).copied().unwrap_or(0.0) - self.limit
        }
        fn gradient(&self, _x: &[f64], g: &mut [f64]) {
            for v in g.iter_mut() {
                *v = 0.0;
            }
            if let Some(slot) = g.get_mut(self.idx) {
                *slot = 1.0;
            }
        }
    }

    #[test]
    fn dims_mismatch_is_rejected() {
        let p = Fixture::square();
        let x = vec![0.0];
        assert!(dims(&p, &x).is_err());
    }

    #[test]
    fn non_finite_start_is_rejected() {
        let p = Fixture::square();
        let x = vec![f64::NAN, 0.0];
        assert!(dims(&p, &x).is_err());
    }

    #[test]
    fn eval_produces_finite_residuals() {
        let p = Fixture::square();
        let x = p.start(0.0);
        let mut r = vec![0.0; 2];
        eval(&p, &x, &mut r).unwrap();
        assert_eq!(r, vec![-4.0, -9.0]);
    }

    #[test]
    fn compensated_sum_beats_naive_on_cancellation() {
        let values = [1.0e16, 1.0, -1.0e16, 1.0];
        let s = compensated_sum(values.iter().copied());
        assert!((s - 2.0).abs() <= 1.0e-9);
    }

    #[test]
    fn norms_and_cost_are_consistent() {
        let r = [3.0, 4.0];
        assert!((norm2(&r) - 5.0).abs() <= 1.0e-12);
        assert!((norm_inf(&r) - 4.0).abs() <= 1.0e-12);
        assert!((cost(&r) - 12.5).abs() <= 1.0e-12);
    }

    #[test]
    fn clamp_projects_onto_bounds() {
        let b = Bounds {
            lo: vec![-1.0, -1.0],
            hi: vec![1.0, 1.0],
        };
        let mut x = vec![-5.0, 5.0];
        clamp(&mut x, Some(&b));
        assert_eq!(x, vec![-1.0, 1.0]);
    }

    #[test]
    fn budget_limit_is_detected() {
        let b = budget(3);
        assert!(!exhausted(&b, 2));
        assert!(exhausted(&b, 3));
        assert!(exhausted(&budget(0), 0));
    }

    #[test]
    fn relative_step_is_scale_free() {
        let x = vec![100.0, 0.0];
        let dx = vec![1.0, 0.0];
        let rs = rel_step(&dx, &x);
        assert!(rs > 0.0 && rs < 0.02);
    }
}
