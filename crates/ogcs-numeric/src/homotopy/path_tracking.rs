// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/homotopy/path_tracking.rs
// Назначение: предиктор, корректор и адаптация шага отслеживания пути гомотопии.
// Purpose   : predictor, corrector and step adaptation of homotopy path tracking.
//
// Математика: MATH.md §12.9 (предиктор по касательной, корректор, правило шага:
//             ≤3 итераций → ds·1.5; >6 или отказ → ds/2; ds < DS_MIN → отказ),
//             §12.3 (корректор LM), §20 (HOMOTOPY_DS0, HOMOTOPY_DS_MIN)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: касательная имеет раскладку [ẋ (n), ṡ (1)]; predict сдвигает s на ds·ṡ
//            и масштабирует сам вектор на ds (приращение предиктора).
// Assumption: the tangent layout is [ẋ (n), ṡ (1)]; predict advances s by ds·ṡ and
//             scales the vector by ds (the predictor displacement).
// Допущение: correct выделяет Workspace на вызов — в контракте нет параметра буфера;
//            гомотопия — последняя ступень, вызовов не более HOMOTOPY_MAX_STEPS.
// Assumption: correct allocates a Workspace per call — the contract has no buffer
//             parameter; homotopy is the last rung with at most HOMOTOPY_MAX_STEPS calls.

use ogcs_core::{Budget, Error, Result, SolveStatus};

use crate::least_squares::levenberg_marquardt::{
    levenberg_marquardt, LmOptions, LM_LAMBDA0, LM_MAX_ITERS, LM_NU,
};
use crate::problem::{all_finite, dims, numerical, Problem, EPS_GUARD};
use crate::workspace::Workspace;

/// Начальный шаг продолжения, `MATH.md` §20: HOMOTOPY_DS0 = 0.1.
/// Initial continuation step, `MATH.md` §20: HOMOTOPY_DS0 = 0.1.
pub(crate) const HOMOTOPY_DS0: f64 = 0.1;
/// Минимальный шаг, `MATH.md` §20: HOMOTOPY_DS_MIN = 1e-4.
/// Minimum step, `MATH.md` §20: HOMOTOPY_DS_MIN = 1e-4.
pub(crate) const HOMOTOPY_DS_MIN: f64 = 1.0e-4;
/// Максимальный шаг продолжения (умолчание: s ∈ [0,1]).
/// Maximum continuation step (default: s ∈ [0,1]).
pub(crate) const HOMOTOPY_DS_MAX: f64 = 1.0;
/// Рост шага при быстрых коррекциях (`MATH.md` §12.9). / Step growth on fast corrections.
const HOMOTOPY_GROW: f64 = 1.5;
/// Сжатие шага при отказе (`MATH.md` §12.9). / Step shrink on failure.
const HOMOTOPY_SHRINK: f64 = 0.5;
/// Порог быстрых коррекций (`MATH.md` §12.9: ≤3). / Fast-correction threshold (§12.9: ≤3).
const HOMOTOPY_ITERS_FAST: u32 = 3;
/// Порог медленных коррекций (`MATH.md` §12.9: >6). / Slow-correction threshold (§12.9: >6).
const HOMOTOPY_ITERS_SLOW: u32 = 6;

/// Отслеживание пути гомотопии. / Homotopy path tracking.
///
/// # Математика / Math
/// `MATH.md` §12.9: параметр `s: 0 → 1`, шаг `ds`, предиктор и корректор.
/// `MATH.md` §12.9: the parameter `s: 0 → 1`, the step `ds`, predictor and corrector.
///
/// # Единицы / Units
/// s и ds безразмерны. / s and ds are dimensionless.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PathTracker {
    /// Текущее значение параметра продолжения. / The current continuation parameter.
    pub s: f64,
    /// Текущий шаг продолжения. / The current continuation step.
    pub ds: f64,
}

impl Default for PathTracker {
    fn default() -> Self {
        Self {
            s: 0.0,
            ds: HOMOTOPY_DS0,
        }
    }
}

impl PathTracker {
    /// Предиктор: сдвиг параметра и масштабирование касательной на шаг.
    /// Predictor: advancing the parameter and scaling the tangent by the step.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.9: `(x_p, s_p) = (x, s) + ds·(ẋ, ṡ)`, касательная нормирована.
    /// `MATH.md` §12.9: the predictor step along the unit tangent.
    ///
    /// # Единицы / Units
    /// Последний элемент — `ṡ`; остальные — приращение переменных.
    /// The last element is `ṡ`; the others are the variable displacement.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: пустая или неконечная касательная оставляет состояние без изменений.
    /// No errors: an empty or non-finite tangent leaves the state unchanged.
    pub fn predict(&mut self, tangent: &mut [f64]) {
        if tangent.is_empty() || !all_finite(tangent) || !self.ds.is_finite() {
            return;
        }
        let last = tangent.len().saturating_sub(1);
        let sdot = tangent.get(last).copied().unwrap_or(0.0);
        self.s += self.ds * sdot;
        for v in tangent.iter_mut() {
            *v *= self.ds;
        }
    }

    /// Корректор: решение задачи при текущем `s` методом LM.
    /// Corrector: solving the problem at the current `s` by LM.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.9: корректор по расширенной системе; здесь расширенная система
    /// подаётся вызывающим как задача `p` (псевдодлина дуги включается в неё).
    /// `MATH.md` §12.9: the corrector on the augmented system; here the augmented system
    /// is supplied by the caller as `p` (the pseudo-arclength row is part of it).
    ///
    /// # Единицы / Units
    /// Возвращается число итераций корректора. / The corrector iteration count is returned.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — несовпадение размерностей или NaN;
    /// `Numerical` — корректор не сошёлся.
    /// `InvalidModel` — dimension mismatch or NaN; `Numerical` — the corrector failed.
    pub fn correct(&mut self, p: &dyn Problem, x: &mut [f64]) -> Result<u32> {
        let (n, m) = dims(p, x)?;
        if n == 0 {
            return Ok(0);
        }
        let opt = LmOptions {
            lambda0: LM_LAMBDA0,
            lambda_up: LM_NU,
            lambda_down: 1.0 / 3.0,
            max_iters: LM_MAX_ITERS,
            geodesic: true,
            marquardt_scaling: true,
        };
        let budget = Budget {
            deadline_us: None,
            max_iters: LM_MAX_ITERS,
            max_memory: usize::MAX,
        };
        let mut ws = Workspace::with_capacity(n, m, 0);
        let st = levenberg_marquardt(p, x, &mut ws, &opt, &budget)?;
        if st.status != SolveStatus::Solved {
            return Err(numerical("numeric: homotopy corrector did not converge"));
        }
        Ok(st.iters)
    }

    /// Адаптация шага по результату коррекции.
    /// Step adaptation from the correction outcome.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.9: итераций ≤ 3 → `ds·1.5`; > 6 или отказ → `ds/2`;
    /// шаг ограничивается сверху единицей.
    /// `MATH.md` §12.9: ≤3 iterations grow the step, >6 or failure halve it; the step is
    /// capped by one.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn adapt_step(&mut self, ok: bool, iters: u32) {
        if !ok || iters > HOMOTOPY_ITERS_SLOW {
            self.ds *= HOMOTOPY_SHRINK;
        } else if iters <= HOMOTOPY_ITERS_FAST {
            self.ds *= HOMOTOPY_GROW;
        }
        if !self.ds.is_finite() || self.ds <= EPS_GUARD {
            self.ds = HOMOTOPY_DS_MIN;
        }
        self.ds = self.ds.min(HOMOTOPY_DS_MAX);
    }
}

/// Проверка допустимости шага продолжения. / Validity check of a continuation step.
pub(crate) fn validate_step(ds: f64, ds_min: f64) -> Result<()> {
    if !ds.is_finite() || !ds_min.is_finite() || ds_min <= 0.0 || ds < ds_min {
        return Err(Error::InvalidModel(
            "numeric: continuation step below the minimum",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::Fixture;

    #[test]
    fn predict_advances_parameter_and_scales_tangent() {
        let mut t = PathTracker { s: 0.0, ds: 0.1 };
        let mut tan = vec![1.0, 0.0, 1.0];
        t.predict(&mut tan);
        assert!((t.s - 0.1).abs() <= 1.0e-12);
        assert!((tan[0] - 0.1).abs() <= 1.0e-12);
        assert_eq!(tan[1], 0.0);
    }

    #[test]
    fn predict_ignores_non_finite_tangent() {
        let mut t = PathTracker::default();
        let s0 = t.s;
        let mut tan = vec![f64::NAN, 1.0];
        t.predict(&mut tan);
        assert_eq!(t.s, s0);
    }

    #[test]
    fn fast_correction_grows_the_step() {
        let mut t = PathTracker::default();
        let ds0 = t.ds;
        t.adapt_step(true, 2);
        assert!(t.ds > ds0);
        assert!(t.ds <= HOMOTOPY_DS_MAX);
    }

    #[test]
    fn failed_or_slow_correction_halves_the_step() {
        let mut t = PathTracker::default();
        let ds0 = t.ds;
        t.adapt_step(false, 0);
        assert!((t.ds - ds0 * HOMOTOPY_SHRINK).abs() <= 1.0e-15);
        let ds1 = t.ds;
        t.adapt_step(true, 10);
        assert!((t.ds - ds1 * HOMOTOPY_SHRINK).abs() <= 1.0e-15);
    }

    #[test]
    fn corrector_converges_near_the_solution() {
        let p = Fixture::square();
        let mut x = vec![1.9, 3.1];
        let mut t = PathTracker::default();
        let iters = t.correct(&p, &mut x).unwrap();
        assert!(iters <= 10);
        assert!((x[0] - 2.0).abs() <= 1.0e-6);
    }

    #[test]
    fn corrector_rejects_dimension_mismatch() {
        let p = Fixture::square();
        let mut x = vec![0.0];
        let mut t = PathTracker::default();
        assert!(t.correct(&p, &mut x).is_err());
    }

    #[test]
    fn step_validation_rejects_tiny_steps() {
        assert!(validate_step(HOMOTOPY_DS0, HOMOTOPY_DS_MIN).is_ok());
        assert!(validate_step(HOMOTOPY_DS_MIN * 0.5, HOMOTOPY_DS_MIN).is_err());
    }
}
