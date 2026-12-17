// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/drivers.rs
// Назначение: приводы как функции времени со значениями и производными.
// Purpose   : drivers as time functions with values and derivatives.
//
// Математика: MATH.md §11 (цепное правило, sin′ = cos·a′), §12.3 (вторая разность),
//             §20 (FD_H_REL, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// ДОПУЩЕНИЯ О ВНЕШНЕМ API (запрос владельцам; контракты нижних уровней не присланы):
// ASSUMPTIONS ON THE EXTERNAL API (request to owners; lower contracts not provided):
//   ogcs_expr::Program::eval(&self, inputs: &[f64]) -> Result<f64> (вход — время).
//   ogcs_expr::Program::eval(&self, inputs: &[f64]) -> Result<f64> (input is time).
//   Assembly::{body_ids, mates, constraint}; Model::{snapshot, params, params_mut,
//     scale, entity_ids, constraint_ids, constraint, entity, set_constraint_value}
//   Snapshot::{model, params, layout}; ParamLayout: Clone; ChangeSet: Default
//   Engine::snapshot() -> Snapshot; Coo::{new, push, clear, to_csr}
//   Csr::{n_rows, n_cols, row_ptr, col_idx, values}; Tolerances::for_scale
//   Vec3::new(x, y, z), поля `.x`, `.y`, `.z`, Vec3: Copy
//
// Допущение о приводе-функции: символьное дифференцирование `Program` в контракте
// не задано, поэтому производные берутся центральными разностями (§11, шаг
// `FD_H_REL`), вторая производная — второй разностью (§12.3). Отступление
// зафиксировано: §11 разрешает конечные разности для проверки, здесь они вынуждены.
// Function-driver assumption: symbolic differentiation of `Program` is not specified
// by the contract, so derivatives use central differences (§11, step `FD_H_REL`) and
// the second derivative uses the second difference (§12.3). The deviation is recorded:
// §11 allows finite differences for checks, here they are forced.
//
// Допущение об ошибках: `value`/`velocity`/`acceleration` возвращают `f64`, поэтому
// отказ вычисления обозначается `f64::NAN`; вызывающий (`MotionStudy::run`) обязан
// проверить конечность и вернуть типизированную ошибку.
// Error assumption: `value`/`velocity`/`acceleration` return `f64`, so an evaluation
// failure is signalled by `f64::NAN`; the caller (`MotionStudy::run`) must check
// finiteness and return a typed error.

use ogcs_core::ConstraintId;
use ogcs_expr::Program;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
const EPS_GUARD: f64 = 1e-300;

/// Шаг центральной разности. / Central difference step.
/// `MATH.md` §20: `FD_H_REL = 6.06e-6` (∛ε_machine).
const FD_H_REL: f64 = 6.06e-6;

/// Закон движения привода. / Driver motion law.
///
/// # Математика / Math
/// `MATH.md` §17: привод — функция времени; скорости и ускорения — её производные.
/// `MATH.md` §17: a driver is a time function; rates and accelerations are its derivatives.
///
/// # Единицы / Units
/// Внутри всё безразмерное; время в единицах вызывающего.
/// Dimensionless internally; time is in the caller's units.
pub enum MotionLaw {
    /// Постоянное значение. / Constant value.
    Constant(f64),
    /// Линейный переход за длительность `dur`. / Linear ramp over `dur`.
    Ramp {
        /// Начальное значение. / Initial value.
        from: f64,
        /// Конечное значение. / Final value.
        to: f64,
        /// Длительность перехода. / Transition duration.
        dur: f64,
    },
    /// Произвольная программа-функция времени. / Arbitrary time-function program.
    Function(Program),
    /// Гармонический закон. / Harmonic law.
    Sinusoidal {
        /// Амплитуда. / Amplitude.
        amp: f64,
        /// Частота (оборотов на единицу времени). / Frequency (cycles per time unit).
        freq: f64,
        /// Фаза, рад. / Phase, rad.
        phase: f64,
    },
}

impl MotionLaw {
    /// Значение привода в момент `t`. / Driver value at time `t`.
    ///
    /// # Математика / Math
    /// `Ramp`: `from + (to−from)·clamp(t/dur,0,1)`; `Sinusoidal`: `A·sin(2πf t + φ)`.
    /// `Ramp`: `from + (to−from)·clamp(t/dur,0,1)`; `Sinusoidal`: `A·sin(2πf t + φ)`.
    ///
    /// # Единицы / Units
    /// Безразмерное значение (длина или угол — по типу привода).
    /// Dimensionless value (length or angle, depending on the driver).
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает: отказ вычисления или неконечные данные дают `NAN`.
    /// Returns no errors: evaluation failure or non-finite data yields `NAN`.
    pub fn value(&self, t: f64) -> f64 {
        if !t.is_finite() {
            return f64::NAN;
        }
        match self {
            MotionLaw::Constant(v) => finite_or_nan(*v),
            MotionLaw::Ramp { from, to, dur } => {
                if !from.is_finite() || !to.is_finite() || !dur.is_finite() {
                    return f64::NAN;
                }
                if *dur <= EPS_GUARD {
                    return if t >= 0.0 { *to } else { *from };
                }
                let u = (t / dur).clamp(0.0, 1.0);
                finite_or_nan(from + (to - from) * u)
            }
            MotionLaw::Function(p) => {
                let mut stack = Vec::new();
                let v: f64 = ogcs_expr::eval(p, &[t], &mut stack);
                finite_or_nan(v)
            }
            MotionLaw::Sinusoidal { amp, freq, phase } => {
                if !amp.is_finite() || !freq.is_finite() || !phase.is_finite() {
                    return f64::NAN;
                }
                let arg = core::f64::consts::TAU * freq * t + phase;
                finite_or_nan(amp * arg.sin())
            }
        }
    }

    /// Первая производная по времени. / First time derivative.
    ///
    /// # Математика / Math
    /// `Ramp`: `(to−from)/dur` внутри интервала, иначе 0; `Sinusoidal`: `A·ω·cos(ωt+φ)`;
    /// `Function`: центральная разность (§11), `h = FD_H_REL·max(1,|t|)`.
    /// `Ramp`: `(to−from)/dur` inside the interval, else 0; `Sinusoidal`: `A·ω·cos(ωt+φ)`;
    /// `Function`: central difference (§11) with `h = FD_H_REL·max(1,|t|)`.
    ///
    /// # Единицы / Units
    /// Значение на единицу времени. / Value per time unit.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает: отказ вычисления даёт `NAN`.
    /// Returns no errors: evaluation failure yields `NAN`.
    pub fn velocity(&self, t: f64) -> f64 {
        if !t.is_finite() {
            return f64::NAN;
        }
        match self {
            MotionLaw::Constant(_) => 0.0,
            MotionLaw::Ramp { from, to, dur } => {
                if !from.is_finite() || !to.is_finite() || !dur.is_finite() {
                    return f64::NAN;
                }
                if *dur <= EPS_GUARD || t <= 0.0 || t >= *dur {
                    return 0.0;
                }
                finite_or_nan((to - from) / dur)
            }
            MotionLaw::Function(_) => {
                let h = FD_H_REL * t.abs().max(1.0);
                let fp = self.value(t + h);
                let fm = self.value(t - h);
                if !fp.is_finite() || !fm.is_finite() || h <= EPS_GUARD {
                    return f64::NAN;
                }
                finite_or_nan((fp - fm) / (2.0 * h))
            }
            MotionLaw::Sinusoidal { amp, freq, phase } => {
                if !amp.is_finite() || !freq.is_finite() || !phase.is_finite() {
                    return f64::NAN;
                }
                let w = core::f64::consts::TAU * freq;
                let arg = w * t + phase;
                finite_or_nan(amp * w * arg.cos())
            }
        }
    }

    /// Вторая производная по времени. / Second time derivative.
    ///
    /// # Математика / Math
    /// `Sinusoidal`: `−A·ω²·sin(ωt+φ)`; `Function`: вторая разность
    /// `(f(t+h) − 2f(t) + f(t−h))/h²` (`MATH.md` §12.3); кусочно-линейные законы — 0.
    /// `Sinusoidal`: `−A·ω²·sin(ωt+φ)`; `Function`: the second difference
    /// `(f(t+h) − 2f(t) + f(t−h))/h²` (`MATH.md` §12.3); piecewise-linear laws give 0.
    ///
    /// # Единицы / Units
    /// Значение на квадрат единицы времени. / Value per squared time unit.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает: отказ вычисления даёт `NAN`.
    /// Returns no errors: evaluation failure yields `NAN`.
    pub fn acceleration(&self, t: f64) -> f64 {
        if !t.is_finite() {
            return f64::NAN;
        }
        match self {
            MotionLaw::Constant(_) | MotionLaw::Ramp { .. } => 0.0,
            MotionLaw::Function(_) => {
                let h = FD_H_REL * t.abs().max(1.0);
                let fp = self.value(t + h);
                let f0 = self.value(t);
                let fm = self.value(t - h);
                if !fp.is_finite() || !f0.is_finite() || !fm.is_finite() || h <= EPS_GUARD {
                    return f64::NAN;
                }
                finite_or_nan((fp - 2.0 * f0 + fm) / (h * h))
            }
            MotionLaw::Sinusoidal { amp, freq, phase } => {
                if !amp.is_finite() || !freq.is_finite() || !phase.is_finite() {
                    return f64::NAN;
                }
                let w = core::f64::consts::TAU * freq;
                let arg = w * t + phase;
                finite_or_nan(-amp * w * w * arg.sin())
            }
        }
    }
}

/// Привод: целевое ограничение и закон движения.
/// Driver: the target constraint and the motion law.
///
/// # Математика / Math
/// `MATH.md` §17: привод снимает одну степень свободы и задаёт `F_t` в уравнении скоростей.
/// `MATH.md` §17: a driver removes one DOF and defines `F_t` in the velocity equation.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
pub struct Driver {
    /// Ограничение, значением которого управляет привод.
    /// The constraint whose value the driver controls.
    pub target: ConstraintId,
    /// Закон движения. / Motion law.
    pub law: MotionLaw,
}

/// Конечное значение либо `NAN`. / A finite value or `NAN`.
fn finite_or_nan(v: f64) -> f64 {
    if v.is_finite() {
        v
    } else {
        f64::NAN
    }
}

/// Признак ограниченного хода привода и его границы.
/// Whether the driver travel is bounded, and its bounds.
pub(crate) fn travel_bounds(law: &MotionLaw) -> Option<(f64, f64)> {
    match law {
        MotionLaw::Ramp { from, to, .. } => {
            if from.is_finite() && to.is_finite() {
                Some((from.min(*to), from.max(*to)))
            } else {
                None
            }
        }
        MotionLaw::Constant(v) => {
            if v.is_finite() {
                Some((*v, *v))
            } else {
                None
            }
        }
        MotionLaw::Sinusoidal { amp, .. } => {
            if amp.is_finite() {
                Some((-amp.abs(), amp.abs()))
            } else {
                None
            }
        }
        MotionLaw::Function(_) => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constant_law_has_zero_derivatives() {
        let l = MotionLaw::Constant(3.0);
        assert_eq!(l.value(1.0), 3.0);
        assert_eq!(l.velocity(1.0), 0.0);
        assert_eq!(l.acceleration(1.0), 0.0);
    }

    #[test]
    fn ramp_is_clamped_outside_interval() {
        let l = MotionLaw::Ramp {
            from: 0.0,
            to: 10.0,
            dur: 2.0,
        };
        assert_eq!(l.value(-1.0), 0.0);
        assert_eq!(l.value(1.0), 5.0);
        assert_eq!(l.value(3.0), 10.0);
        assert_eq!(l.velocity(1.0), 5.0);
        assert_eq!(l.velocity(3.0), 0.0);
        assert_eq!(l.acceleration(1.0), 0.0);
    }

    #[test]
    fn zero_duration_ramp_is_a_step() {
        let l = MotionLaw::Ramp {
            from: 1.0,
            to: 7.0,
            dur: 0.0,
        };
        assert_eq!(l.value(0.0), 7.0);
        assert_eq!(l.velocity(0.5), 0.0);
    }

    #[test]
    fn sinusoidal_derivatives_are_consistent() {
        let l = MotionLaw::Sinusoidal {
            amp: 2.0,
            freq: 1.0,
            phase: 0.0,
        };
        let w = core::f64::consts::TAU;
        assert!(l.value(0.0).abs() < 1e-12);
        assert!((l.velocity(0.0) - 2.0 * w).abs() < 1e-9);
        assert!(l.acceleration(0.0).abs() < 1e-9);
        assert!((l.value(0.25) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn non_finite_time_yields_nan() {
        let l = MotionLaw::Constant(1.0);
        assert!(l.value(f64::NAN).is_nan());
        assert!(l.velocity(f64::INFINITY).is_nan());
    }

    #[test]
    fn travel_bounds_are_ordered() {
        let l = MotionLaw::Ramp {
            from: 5.0,
            to: 1.0,
            dur: 1.0,
        };
        let (lo, hi) = travel_bounds(&l).unwrap();
        assert_eq!(lo, 1.0);
        assert_eq!(hi, 5.0);
    }
}
