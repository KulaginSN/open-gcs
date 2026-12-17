// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/functions.rs
// Назначение: встроенные функции выражений и гладкие аппроксимации.
// Purpose   : built-in expression functions and smooth approximations.
//
// Математика: MATH.md §11 (sin′, sqrt′, atan2), §8 (atan2_robust(0,0)=0);
//             гладкие формы — консервативный выбор (см. «Допущения» модуля).
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use ogcs_core::{Scalar, EPS_GUARD};

/// Встроенная функция выражения. / A built-in expression function.
///
/// # Единицы / Units
/// Тригонометрия принимает радианы; `Asin`/`Atan2` возвращают радианы.
/// Trigonometry takes radians; `Asin`/`Atan2` return radians.
///
/// # Ошибки / Errors
/// Паник нет: при неверной арности `eval` возвращает ноль, вырождения дают NaN.
/// No panics: on wrong arity `eval` returns zero, degeneracies yield NaN.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Func {
    /// Синус, аргумент в радианах. / Sine, argument in radians.
    Sin,
    /// Косинус, аргумент в радианах. / Cosine, argument in radians.
    Cos,
    /// Тангенс, аргумент в радианах. / Tangent, argument in radians.
    Tan,
    /// Арксинус, аргумент в [−1, 1], результат в радианах.
    /// Arcsine, argument in [−1, 1], result in radians.
    Asin,
    /// `atan2(y, x)` — угол вектора `(x, y)`, радианы.
    /// `atan2(y, x)` — angle of `(x, y)`, radians.
    Atan2,
    /// Квадратный корень. / Square root.
    Sqrt,
    /// Модуль (негладкий в нуле). / Absolute value (non-smooth at zero).
    Abs,
    /// Минимум двух (негладкий на равенстве). / Minimum of two (non-smooth at ties).
    Min,
    /// Максимум двух (негладкий на равенстве). / Maximum of two (non-smooth at ties).
    Max,
    /// `if(cond, then, else)`: `cond > 0` → `then`, иначе `else`.
    /// `if(cond, then, else)`: `cond > 0` → `then`, otherwise `else`.
    If,
    /// Гладкий модуль `sqrt(x² + eps²)`. / Smooth absolute value `sqrt(x² + eps²)`.
    SmoothAbs {
        /// Параметр сглаживания (>0). / Smoothing parameter (>0).
        eps: f64,
    },
    /// Гладкая ступенька: кубический smoothstep на `[−eps, eps]` от 0 до 1.
    /// Smooth step: cubic smoothstep on `[−eps, eps]` from 0 to 1.
    SmoothStep {
        /// Полуширина перехода (>0). / Transition half-width (>0).
        eps: f64,
    },
}

/// Ограничивает значение отрезком `[lo, hi]`; NaN проходит насквозь.
/// Clamps a value to `[lo, hi]`; NaN passes through.
fn clamp(v: f64, lo: f64, hi: f64) -> f64 {
    if v < lo {
        lo
    } else if v > hi {
        hi
    } else {
        v
    }
}

/// Берёт аргумент или ноль при выходе за границы (без паники).
/// Fetches an argument or zero when out of bounds (no panic).
fn arg<S: Scalar>(args: &[S], i: usize) -> S {
    args.get(i).copied().unwrap_or_else(S::zero)
}

impl Func {
    /// Число аргументов функции. / The function's argument count.
    ///
    /// # Единицы / Units
    /// Безразмерное целое. / Dimensionless integer.
    pub fn arity(&self) -> usize {
        match self {
            Func::Sin
            | Func::Cos
            | Func::Tan
            | Func::Asin
            | Func::Sqrt
            | Func::Abs
            | Func::SmoothAbs { .. }
            | Func::SmoothStep { .. } => 1,
            Func::Atan2 | Func::Min | Func::Max => 2,
            Func::If => 3,
        }
    }

    /// Гладкость функции на её области определения.
    /// Smoothness of the function on its domain.
    ///
    /// `Abs`, `Min`, `Max`, `If` негладкие; остальные гладкие там, где определены
    /// (у `Tan`/`Asin`/`Sqrt` есть граничные вырождения).
    /// `Abs`, `Min`, `Max`, `If` are non-smooth; the rest are smooth where defined
    /// (`Tan`/`Asin`/`Sqrt` have boundary degeneracies).
    pub fn is_smooth(&self) -> bool {
        !matches!(self, Func::Abs | Func::Min | Func::Max | Func::If)
    }

    /// Вычисляет функцию над скалярами. / Evaluates the function over scalars.
    ///
    /// # Математика / Math
    /// `MATH.md` §11: `sin`, `cos`, `sqrt`, `atan2` — через трейт `Scalar`;
    /// `Asin(x) = atan2_robust(x, √(1−x²))` (`MATH.md` §8). `Tan`, `SmoothAbs`,
    /// `SmoothStep` считаются в `f64` (в трайте `Scalar` нет деления/степеней).
    /// `MATH.md` §11: `sin`, `cos`, `sqrt`, `atan2` via the `Scalar` trait;
    /// `Asin(x) = atan2_robust(x, √(1−x²))` (`MATH.md` §8). `Tan`, `SmoothAbs`,
    /// `SmoothStep` are computed in `f64` (the `Scalar` trait has no division/powers).
    ///
    /// # Единицы / Units
    /// Углы в радианах. / Angles in radians.
    ///
    /// # Ошибки / Errors
    /// При `args.len() != arity()` возвращает ноль; вырождения дают NaN, паник нет.
    /// Returns zero when `args.len() != arity()`; degeneracies yield NaN, no panics.
    pub fn eval<S: Scalar>(&self, args: &[S]) -> S {
        if args.len() != self.arity() {
            return S::zero();
        }
        let a0 = arg(args, 0);
        match self {
            Func::Sin => a0.sin(),
            Func::Cos => a0.cos(),
            Func::Tan => S::from_f64(a0.to_f64().tan()),
            Func::Asin => {
                let x = clamp(a0.to_f64(), -1.0, 1.0);
                S::from_f64(ogcs_math::atan2_robust(x, (1.0 - x * x).sqrt()))
            }
            Func::Sqrt => a0.sqrt(),
            Func::Abs => a0.abs(),
            Func::Atan2 => a0.atan2(arg(args, 1)),
            Func::Min => a0.min(arg(args, 1)),
            Func::Max => a0.max(arg(args, 1)),
            Func::If => {
                if a0 > S::zero() {
                    arg(args, 1)
                } else {
                    arg(args, 2)
                }
            }
            Func::SmoothAbs { eps } => {
                let x = a0.to_f64();
                let e = *eps;
                S::from_f64((x * x + e * e).sqrt())
            }
            Func::SmoothStep { eps } => {
                let x = a0.to_f64();
                let e = *eps;
                let t = if e > EPS_GUARD {
                    clamp(x / e, -1.0, 1.0)
                } else if x > 0.0 {
                    1.0
                } else if x < 0.0 {
                    -1.0
                } else {
                    0.0
                };
                // Кубический smoothstep: s(t) = ½(1 + 1.5t − 0.5t³), s(−1)=0, s(1)=1.
                // Cubic smoothstep: s(t) = ½(1 + 1.5t − 0.5t³), s(−1)=0, s(1)=1.
                S::from_f64(0.5 * (1.0 + 1.5 * t - 0.5 * t * t * t))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Func;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn arity_matches_each_variant() {
        assert_eq!(Func::Sin.arity(), 1);
        assert_eq!(Func::Atan2.arity(), 2);
        assert_eq!(Func::If.arity(), 3);
        assert_eq!(Func::SmoothAbs { eps: 0.1 }.arity(), 1);
        assert_eq!(Func::SmoothStep { eps: 0.1 }.arity(), 1);
    }

    #[test]
    fn is_smooth_flags_non_smooth() {
        assert!(!Func::Abs.is_smooth());
        assert!(!Func::Min.is_smooth());
        assert!(!Func::Max.is_smooth());
        assert!(!Func::If.is_smooth());
        assert!(Func::Sin.is_smooth());
        assert!(Func::SmoothAbs { eps: 0.1 }.is_smooth());
    }

    #[test]
    fn eval_trig_and_sqrt_match_f64() {
        assert!(close(Func::Sin.eval(&[0.5f64]), 0.5f64.sin()));
        assert!(close(Func::Cos.eval(&[0.5f64]), 0.5f64.cos()));
        assert!(close(Func::Tan.eval(&[0.5f64]), 0.5f64.tan()));
        assert!(close(Func::Sqrt.eval(&[9.0f64]), 3.0));
        assert!(close(Func::Abs.eval(&[-2.0f64]), 2.0));
    }

    #[test]
    fn eval_asin_matches_std_asin() {
        for x in [-0.9f64, -0.3, 0.0, 0.4, 0.99] {
            assert!(close(Func::Asin.eval(&[x]), x.asin()));
        }
    }

    #[test]
    fn eval_atan2_min_max_if() {
        assert!(close(
            Func::Atan2.eval(&[1.0f64, 1.0]),
            core::f64::consts::FRAC_PI_4
        ));
        assert!(close(Func::Min.eval(&[2.0f64, 3.0]), 2.0));
        assert!(close(Func::Max.eval(&[2.0f64, 3.0]), 3.0));
        assert!(close(Func::If.eval(&[1.0f64, 7.0, 9.0]), 7.0));
        assert!(close(Func::If.eval(&[-1.0f64, 7.0, 9.0]), 9.0));
    }

    #[test]
    fn eval_wrong_arity_returns_zero() {
        assert!(close(Func::Sin.eval::<f64>(&[]), 0.0));
        assert!(close(Func::Atan2.eval(&[1.0f64]), 0.0));
    }

    #[test]
    fn smooth_abs_approximates_abs_and_is_positive() {
        let f = Func::SmoothAbs { eps: 0.01 };
        assert!(close(f.eval(&[2.0f64]), (4.0 + 0.0001f64).sqrt()));
        assert!(f.eval(&[0.0f64]) > 0.0);
    }

    #[test]
    fn smooth_step_bounds_and_midpoint() {
        let f = Func::SmoothStep { eps: 1.0 };
        assert!(close(f.eval(&[-2.0f64]), 0.0));
        assert!(close(f.eval(&[2.0f64]), 1.0));
        assert!(close(f.eval(&[0.0f64]), 0.5));
    }

    #[test]
    fn smooth_step_zero_eps_is_hard_step() {
        let f = Func::SmoothStep { eps: 0.0 };
        assert!(close(f.eval(&[1.0f64]), 1.0));
        assert!(close(f.eval(&[-1.0f64]), 0.0));
    }
}
