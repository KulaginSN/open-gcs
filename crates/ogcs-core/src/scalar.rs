// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/scalar.rs
// Назначение: трейт Scalar — обобщение над f64, дуальными числами и интервалами.
// Purpose   : the Scalar trait — abstraction over f64, dual numbers and intervals.
//
// Математика: MATH.md §8 (устойчивые формы), §11 (дуальные), §18 (интервалы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — libm.

/// Маска очистки знакового бита IEEE-754 binary64.
/// Mask clearing the sign bit of IEEE-754 binary64.
const ABS_MASK: u64 = 0x7FFF_FFFF_FFFF_FFFF;

/// Минимальная скалярная арифметика решателя.
/// Minimal scalar arithmetic of the solver.
///
/// # Математика / Math
/// `MATH.md` §11: дуальные `(v, d)`; `MATH.md` §18: интервалы с округлением наружу.
/// `MATH.md` §11: duals `(v, d)`; `MATH.md` §18: outward-rounded intervals.
///
/// # Единицы / Units
/// Безразмерные внутренние величины; углы в радианах.
/// Dimensionless internal quantities; angles in radians.
///
/// # Ошибки / Errors
/// Паник нет; вырождения выражаются через NaN/интервал и детекторы вызывающего.
/// No panics; degeneracies surface as NaN/interval and caller-side detectors.
pub trait Scalar: Copy + PartialOrd + Send + Sync {
    /// Строит скаляр из `f64`. / Builds a scalar from an `f64`.
    fn from_f64(v: f64) -> Self;
    /// Значение как `f64` (для интервала — середина).
    /// Value as `f64` (midpoint for an interval).
    fn to_f64(self) -> f64;
    /// Аддитивный ноль. / Additive zero.
    fn zero() -> Self;
    /// Мультипликативная единица. / Multiplicative one.
    fn one() -> Self;
    /// Модуль. / Absolute value.
    fn abs(self) -> Self;
    /// Квадратный корень (отрицательный аргумент → NaN для `f64`).
    /// Square root (negative argument yields NaN for `f64`).
    fn sqrt(self) -> Self;
    /// Синус, аргумент в радианах. / Sine, argument in radians.
    fn sin(self) -> Self;
    /// Косинус, аргумент в радианах. / Cosine, argument in radians.
    fn cos(self) -> Self;
    /// `atan2(self, x)` — угол вектора `(x, self)` в `(−π, π]`.
    /// `atan2(self, x)` — angle of `(x, self)` in `(−π, π]`.
    fn atan2(self, x: Self) -> Self;
    /// Меньшее; при неопределённом сравнении (NaN) возвращается `self`.
    /// The smaller; on an undefined comparison (NaN) `self` is returned.
    fn min(self, o: Self) -> Self;
    /// Большее; при неопределённом сравнении (NaN) возвращается `self`.
    /// The larger; on an undefined comparison (NaN) `self` is returned.
    fn max(self, o: Self) -> Self;
    /// Конечность: не NaN и не бесконечность. / Finiteness: neither NaN nor infinity.
    fn is_finite(self) -> bool;
}

impl Scalar for f64 {
    #[inline]
    fn from_f64(v: f64) -> Self {
        v
    }

    #[inline]
    fn to_f64(self) -> f64 {
        self
    }

    #[inline]
    fn zero() -> Self {
        0.0
    }

    #[inline]
    fn one() -> Self {
        1.0
    }

    #[inline]
    fn abs(self) -> Self {
        // Битовая маска вместо std-метода: доступно в no_std.
        // Bit mask instead of the std method: available in no_std.
        f64::from_bits(self.to_bits() & ABS_MASK)
    }

    #[inline]
    fn sqrt(self) -> Self {
        libm::sqrt(self)
    }

    #[inline]
    fn sin(self) -> Self {
        libm::sin(self)
    }

    #[inline]
    fn cos(self) -> Self {
        libm::cos(self)
    }

    #[inline]
    fn atan2(self, x: Self) -> Self {
        libm::atan2(self, x)
    }

    #[inline]
    fn min(self, o: Self) -> Self {
        if o < self {
            o
        } else {
            self
        }
    }

    #[inline]
    fn max(self, o: Self) -> Self {
        if self < o {
            o
        } else {
            self
        }
    }

    #[inline]
    fn is_finite(self) -> bool {
        !self.is_nan() && !self.is_infinite()
    }
}

#[cfg(test)]
mod tests {
    use super::Scalar;
    use core::f64::consts::PI;

    /// Относительный допуск сверки тригонометрии (не абсолютный).
    /// Relative tolerance for trigonometric checks (not absolute).
    const TOL_REL: f64 = 1.0e-12;

    fn close(a: f64, b: f64) -> bool {
        Scalar::abs(a - b) <= TOL_REL * (1.0 + Scalar::abs(b))
    }

    #[test]
    fn scalar_from_and_to_f64_roundtrip() {
        let s: f64 = Scalar::from_f64(3.5);
        assert!(close(Scalar::to_f64(s), 3.5));
    }

    #[test]
    fn scalar_zero_and_one_are_identities() {
        let z: f64 = Scalar::zero();
        let o: f64 = Scalar::one();
        assert!(close(z, 0.0));
        assert!(close(o, 1.0));
    }

    #[test]
    fn scalar_abs_removes_sign() {
        assert!(close(Scalar::abs(-2.5f64), 2.5));
        assert!(close(Scalar::abs(2.5f64), 2.5));
        assert!(close(Scalar::abs(-0.0f64), 0.0));
    }

    #[test]
    fn scalar_sqrt_matches_known_value() {
        assert!(close(Scalar::sqrt(4.0f64), 2.0));
        assert!(Scalar::sqrt(-1.0f64).is_nan());
    }

    #[test]
    fn scalar_sin_cos_satisfy_pythagorean_identity() {
        for a in [0.0f64, 0.3, 1.0, -2.0, PI] {
            let s = Scalar::sin(a);
            let c = Scalar::cos(a);
            assert!(close(s * s + c * c, 1.0));
        }
    }

    #[test]
    fn scalar_atan2_covers_quadrants() {
        assert!(close(Scalar::atan2(1.0f64, 1.0), PI / 4.0));
        assert!(close(Scalar::atan2(1.0f64, -1.0), 3.0 * PI / 4.0));
        assert!(close(Scalar::atan2(-1.0f64, -1.0), -3.0 * PI / 4.0));
        assert!(close(Scalar::atan2(0.0f64, 0.0), 0.0));
    }

    #[test]
    fn scalar_min_max_order_values() {
        assert!(close(Scalar::min(2.0f64, 3.0), 2.0));
        assert!(close(Scalar::max(2.0f64, 3.0), 3.0));
    }

    #[test]
    fn scalar_min_max_with_nan_return_self() {
        assert!(Scalar::min(f64::NAN, 1.0f64).is_nan());
        assert!(close(Scalar::min(1.0f64, f64::NAN), 1.0));
        assert!(Scalar::max(f64::NAN, 1.0f64).is_nan());
        assert!(close(Scalar::max(1.0f64, f64::NAN), 1.0));
    }

    #[test]
    fn scalar_is_finite_rejects_nan_and_infinity() {
        assert!(Scalar::is_finite(1.0f64));
        assert!(!Scalar::is_finite(f64::NAN));
        assert!(!Scalar::is_finite(f64::INFINITY));
        assert!(!Scalar::is_finite(f64::NEG_INFINITY));
    }

    #[test]
    fn scalar_f64_is_send_sync() {
        fn assert_scalar<T: Scalar>() {}
        assert_scalar::<f64>();
    }
}
