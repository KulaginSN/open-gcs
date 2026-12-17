// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/limits.rs
// Назначение: события движения — упоры, особые положения, перевороты ветви.
// Purpose   : motion events — limit stops, singularities, branch flips.
//
// Математика: MATH.md §17 (пределы: срабатывание LimitDistance/LimitAngle → событие),
//             §6 (неравенства и активность), §20 (TAU_LINEAR, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `check_limits` получает только механизм и вектор состояния; типы и
// значения ограничений (`LimitDistance`/`LimitAngle`) в сигнатуру не передаются.
// Консервативно проверяются упоры приводов: нулевой ход закона движения и нулевая
// подвижность механизма (движение невозможно). Полная проверка неравенств требует
// доступа к ограничениям модели — запрос владельцам контракта.
// Assumption: `check_limits` receives only the mechanism and the state vector; the
// kinds and values of `LimitDistance`/`LimitAngle` are not passed. Conservatively it
// checks drive stops: zero travel of a motion law and zero mechanism mobility
// (motion is impossible). Full inequality checking requires model constraint access
// — a request to the contract owners.

use ogcs_branch::Flip;
use ogcs_core::ConstraintId;

use crate::drivers::travel_bounds;
use crate::mechanism::Mechanism;
use crate::singularity::Singularity;

/// Относительный линейный допуск. / Relative linear tolerance.
/// `MATH.md` §20: `TAU_LINEAR = 1e-10`.
const TAU_LINEAR: f64 = 1e-10;

/// Событие движения. / A motion event.
///
/// # Математика / Math
/// `MATH.md` §17: упор, особое положение; `MATH.md` §16: переворот ветви.
/// `MATH.md` §17: a limit stop, a singularity; `MATH.md` §16: a branch flip.
///
/// # Единицы / Units
/// `t` — время в единицах вызывающего. / `t` is time in the caller's units.
pub enum MotionEvent {
    /// Достигнут упор ограничения. / A constraint limit was reached.
    LimitReached {
        /// Ограничение-упор. / The limiting constraint.
        c: ConstraintId,
        /// Момент времени. / Time of the event.
        t: f64,
    },
    /// Особое положение. / A singular configuration.
    Singularity(Singularity),
    /// Переворот ветви решения. / A solution branch flip.
    BranchFlip(Flip),
}

/// Проверить упоры механизма в текущем состоянии.
/// Check mechanism stops at the current state.
///
/// # Математика / Math
/// `MATH.md` §17: срабатывание упора даёт событие; при нулевой подвижности любой
/// привод стоит на упоре; ход закона `|to − from| ≤ τ_lin·s` считается нулевым.
/// `MATH.md` §17: a triggered stop yields an event; with zero mobility every drive is
/// at a stop; travel `|to − from| ≤ τ_lin·s` is treated as zero.
///
/// # Единицы / Units
/// Допуск относительный, масштаб берётся из размаха состояния.
/// The tolerance is relative; the scale is taken from the state span.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: неконечное состояние даёт пустой список.
/// Returns no errors: a non-finite state yields an empty list.
///
/// # Сложность / Complexity
/// O(числа приводов + длины состояния), без рекурсии.
/// O(drivers + state length), no recursion.
pub fn check_limits(m: &Mechanism, x: &[f64]) -> Vec<MotionEvent> {
    let mut out = Vec::new();
    if x.is_empty() {
        return out;
    }
    let mut scale = 0.0f64;
    for &v in x.iter() {
        if !v.is_finite() {
            return out;
        }
        scale = scale.max(v.abs());
    }
    let eps = (TAU_LINEAR * scale).max(f64::MIN_POSITIVE);
    let locked = m.dof.saturating_sub(m.drivers.len()) == 0;

    for d in m.drivers.iter() {
        let stopped = match travel_bounds(&d.law) {
            Some((lo, hi)) => (hi - lo).abs() <= eps,
            None => false,
        };
        if stopped || locked {
            out.push(MotionEvent::LimitReached {
                c: d.target,
                t: 0.0,
            });
        }
    }
    out
}

/// Проставить время в событиях упоров (используется исследованием движения).
/// Stamp the time into limit events (used by the motion study).
pub(crate) fn stamp_time(events: &mut [MotionEvent], t: f64) {
    for e in events.iter_mut() {
        match e {
            MotionEvent::LimitReached { t: slot, .. } => *slot = t,
            MotionEvent::Singularity(s) => s.t = t,
            MotionEvent::BranchFlip(_) => {}
        }
    }
}

/// Масштаб для допусков состояния. / Scale for state tolerances.
#[cfg(test)]
pub(crate) fn state_tolerances(x: &[f64]) -> ogcs_core::Tolerances {
    let mut scale = 0.0f64;
    for &v in x.iter() {
        if v.is_finite() {
            scale = scale.max(v.abs());
        }
    }
    ogcs_core::Tolerances::for_scale(if scale > 0.0 { scale } else { 1.0 })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_state_gives_no_events() {
        let m = Mechanism {
            bodies: Vec::new(),
            mates: Vec::new(),
            drivers: Vec::new(),
            dof: 1,
        };
        assert!(check_limits(&m, &[]).is_empty());
    }

    #[test]
    fn non_finite_state_gives_no_events() {
        let m = Mechanism {
            bodies: Vec::new(),
            mates: Vec::new(),
            drivers: Vec::new(),
            dof: 0,
        };
        assert!(check_limits(&m, &[f64::NAN]).is_empty());
    }

    #[test]
    fn mechanism_without_drivers_has_no_stop_events() {
        let m = Mechanism {
            bodies: Vec::new(),
            mates: Vec::new(),
            drivers: Vec::new(),
            dof: 0,
        };
        assert!(check_limits(&m, &[1.0, 2.0]).is_empty());
    }

    #[test]
    fn state_tolerances_are_positive() {
        let t = state_tolerances(&[0.0, 0.0]);
        assert!(t.abs_residual(1.0) > 0.0);
    }
}
