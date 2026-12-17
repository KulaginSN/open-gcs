// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/convergence.rs
// Назначение: критерии сходимости в исходных величинах и их проверка.
// Purpose   : convergence criteria in unscaled quantities and their evaluation.
//
// Математика: MATH.md §12.12 (сходимость), §1 (допуски), §20 (TAU_RESIDUAL, TAU_RELATIVE)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: IterState.step — уже относительная норма ‖δ‖/(1+‖x‖); масштабируемые
//            абсолютные допуски задаёт вызывающий слой через Tolerances (MATH.md §1).
// Assumption: IterState.step is already the relative norm ‖δ‖/(1+‖x‖); scale-dependent
//             absolute tolerances are supplied by the caller via Tolerances (MATH.md §1).

use crate::problem::{EPS_GUARD, TAU_RELATIVE, TAU_RESIDUAL};

/// Пороги сходимости. / Convergence thresholds.
///
/// # Математика / Math
/// `MATH.md` §12.12: ‖F‖∞ ≤ ε_res, ‖δ‖ ≤ ε_x(1+‖x‖), ‖JᵀF‖∞ ≤ ε_grad,
/// относительное падение ‖F‖ < τ_rel.
/// `MATH.md` §12.12: ‖F‖∞ ≤ ε_res, ‖δ‖ ≤ ε_x(1+‖x‖), ‖JᵀF‖∞ ≤ ε_grad,
/// a relative drop ‖F‖ < τ_rel.
///
/// # Единицы / Units
/// Абсолютные пороги — в единицах невязок; относительные безразмерны.
/// Absolute thresholds are in residual units; the relative ones are dimensionless.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Criteria {
    /// Абсолютный порог невязки. / Absolute residual threshold.
    pub residual_abs: f64,
    /// Порог относительного падения невязки за итерацию.
    /// Threshold of the relative residual drop per iteration.
    pub residual_rel: f64,
    /// Порог относительного шага. / Relative step threshold.
    pub step_rel: f64,
    /// Абсолютный порог градиента мерита. / Absolute merit gradient threshold.
    pub gradient_abs: f64,
}

/// Причина сходимости. / The reason of convergence.
///
/// # Математика / Math
/// `MATH.md` §12.12: сходимость по любому из критериев.
/// `MATH.md` §12.12: convergence by any of the criteria.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Converged {
    /// Малая невязка. / Small residual.
    Residual,
    /// Малый шаг. / Small step.
    Step,
    /// Малый градиент. / Small gradient.
    Gradient,
    /// Стагнация по относительному падению. / Stagnation by relative drop.
    Stationary,
}

/// Состояние итерации для проверки сходимости.
/// Iteration state used by the convergence check.
///
/// # Единицы / Units
/// residual/prev_residual — нормы невязки; step — относительный; gradient — ‖JᵀF‖∞.
/// residual/prev_residual are residual norms; step is relative; gradient is ‖JᵀF‖∞.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IterState {
    /// Текущая норма невязки. / The current residual norm.
    pub residual: f64,
    /// Норма невязки предыдущей итерации. / The residual norm of the previous iteration.
    pub prev_residual: f64,
    /// Относительная норма шага ‖δ‖/(1+‖x‖). / Relative step norm ‖δ‖/(1+‖x‖).
    pub step: f64,
    /// Норма градиента мерита. / The merit gradient norm.
    pub gradient: f64,
}

/// Проверка сходимости; порядок — невязка, шаг, градиент, стационарность.
/// Convergence check; the order is residual, step, gradient, stationarity.
///
/// # Математика / Math
/// `MATH.md` §12.12. Проверка выполняется в немасштабированных величинах.
/// `MATH.md` §12.12. The check is performed in unscaled quantities.
///
/// # Единицы / Units
/// См. `Criteria` и `IterState`. / See `Criteria` and `IterState`.
///
/// # Ошибки / Errors
/// Ошибок нет: неконечные состояния не считаются сходимостью.
/// No errors: non-finite states are not treated as convergence.
///
/// # Сложность / Complexity
/// O(1). / O(1).
pub fn check_convergence(s: &IterState, c: &Criteria) -> Option<Converged> {
    if !s.residual.is_finite() || !s.step.is_finite() || !s.gradient.is_finite() {
        return None;
    }
    if s.residual <= c.residual_abs {
        return Some(Converged::Residual);
    }
    if s.step <= c.step_rel {
        return Some(Converged::Step);
    }
    if s.gradient <= c.gradient_abs {
        return Some(Converged::Gradient);
    }
    if s.prev_residual > EPS_GUARD && s.prev_residual.is_finite() {
        let drop = s.prev_residual - s.residual;
        if drop >= 0.0 && drop <= c.residual_rel * s.prev_residual {
            return Some(Converged::Stationary);
        }
    }
    None
}

/// Умолчания критериев в безразмерных внутренних единицах (`MATH.md` §20).
/// Default criteria in dimensionless internal units (`MATH.md` §20).
pub(crate) fn default_criteria() -> Criteria {
    Criteria {
        residual_abs: TAU_RESIDUAL,
        residual_rel: TAU_RELATIVE,
        step_rel: TAU_RELATIVE,
        gradient_abs: TAU_RELATIVE,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn state(residual: f64, prev: f64, step: f64, gradient: f64) -> IterState {
        IterState {
            residual,
            prev_residual: prev,
            step,
            gradient,
        }
    }

    #[test]
    fn small_residual_converges_first() {
        let c = default_criteria();
        let s = state(1.0e-12, 1.0, 1.0, 1.0);
        assert_eq!(check_convergence(&s, &c), Some(Converged::Residual));
    }

    #[test]
    fn small_step_converges() {
        let c = default_criteria();
        let s = state(1.0, 2.0, 1.0e-15, 1.0);
        assert_eq!(check_convergence(&s, &c), Some(Converged::Step));
    }

    #[test]
    fn small_gradient_converges() {
        let c = default_criteria();
        let s = state(1.0, 2.0, 1.0, 1.0e-15);
        assert_eq!(check_convergence(&s, &c), Some(Converged::Gradient));
    }

    #[test]
    fn tiny_relative_drop_is_stationary() {
        let c = default_criteria();
        let s = state(1.0, 1.0 + 1.0e-15, 1.0, 1.0);
        assert_eq!(check_convergence(&s, &c), Some(Converged::Stationary));
    }

    #[test]
    fn progress_is_not_convergence() {
        let c = default_criteria();
        let s = state(0.5, 1.0, 1.0, 1.0);
        assert_eq!(check_convergence(&s, &c), None);
    }

    #[test]
    fn non_finite_state_never_converges() {
        let c = default_criteria();
        let s = state(f64::NAN, 1.0, 1.0, 1.0);
        assert_eq!(check_convergence(&s, &c), None);
    }

    #[test]
    fn growing_residual_is_not_stationary() {
        let c = default_criteria();
        let s = state(2.0, 1.0, 1.0, 1.0);
        assert_eq!(check_convergence(&s, &c), None);
    }
}
