// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-autodiff (уровень 1)
// Файл   : src/hyperdual.rs
// Назначение: гипердуальные числа — точные вторые и смешанные производные.
// Purpose   : hyperdual numbers — exact second and mixed derivatives.
//
// Математика: MATH.md §11 (Hyperdual: (v, d₁, d₂, d₁₂) — вторые производные точно),
//             §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use core::cmp::Ordering;
use core::ops::{Add, Div, Mul, Neg, Sub};
use ogcs_core::{Scalar, EPS_GUARD};

/// Гипердуальное число: значение, две первые и одна смешанная вторая производная.
/// Hyperdual number: a value, two first derivatives and one mixed second derivative.
///
/// # Математика / Math
/// `MATH.md` §11: `(v, d₁, d₂, d₁₂)`; для `f(u)` справедливо
/// `∂₁₂f = f′(u)·u₁₂ + f″(u)·u₁·u₂`.
/// `MATH.md` §11: `(v, d₁, d₂, d₁₂)`; for `f(u)` the chain rule is
/// `∂₁₂f = f′(u)·u₁₂ + f″(u)·u₁·u₂`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// Все операции O(1), без аллокаций. / All operations are O(1), allocation-free.
///
/// # Ошибки / Errors
/// Паник нет; вырожденные знаменатели дают нулевые производные.
/// No panics; degenerate denominators yield zero derivatives.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HyperDual {
    /// Значение. / The value.
    pub v: f64,
    /// Первая производная по направлению 1. / First derivative along direction 1.
    pub d1: f64,
    /// Первая производная по направлению 2. / First derivative along direction 2.
    pub d2: f64,
    /// Смешанная вторая производная. / The mixed second derivative.
    pub d12: f64,
}

impl HyperDual {
    /// Переменная с единичными первыми производными по обоим направлениям.
    /// A variable with unit first derivatives along both directions.
    ///
    /// # Математика / Math
    /// `MATH.md` §11: затравка `d₁ = d₂ = 1`, `d₁₂ = 0` даёт `second() = f″(x)`.
    /// `MATH.md` §11: seeding `d₁ = d₂ = 1`, `d₁₂ = 0` makes `second() = f″(x)`.
    pub fn var(v: f64) -> Self {
        Self {
            v,
            d1: 1.0,
            d2: 1.0,
            d12: 0.0,
        }
    }

    /// Смешанная вторая производная. / The mixed second derivative.
    pub fn second(&self) -> f64 {
        self.d12
    }

    /// Константа с нулевыми производными. / A constant with zero derivatives.
    fn constant(v: f64) -> Self {
        Self {
            v,
            d1: 0.0,
            d2: 0.0,
            d12: 0.0,
        }
    }

    /// Применяет цепное правило с первой и второй производными внешней функции.
    /// Applies the chain rule with the outer function's first and second derivatives.
    fn chain(self, v: f64, f1: f64, f2: f64) -> Self {
        Self {
            v,
            d1: f1 * self.d1,
            d2: f1 * self.d2,
            d12: f1 * self.d12 + f2 * self.d1 * self.d2,
        }
    }
}

impl PartialOrd for HyperDual {
    /// Порядок по значению; при равных значениях и разных производных — `None`.
    /// Order by value; equal values with different derivatives are incomparable.
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        if self.v < other.v {
            return Some(Ordering::Less);
        }
        if self.v > other.v {
            return Some(Ordering::Greater);
        }
        if self == other {
            return Some(Ordering::Equal);
        }
        None
    }
}

impl Add for HyperDual {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            v: self.v + o.v,
            d1: self.d1 + o.d1,
            d2: self.d2 + o.d2,
            d12: self.d12 + o.d12,
        }
    }
}

impl Sub for HyperDual {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self {
            v: self.v - o.v,
            d1: self.d1 - o.d1,
            d2: self.d2 - o.d2,
            d12: self.d12 - o.d12,
        }
    }
}

impl Neg for HyperDual {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            v: -self.v,
            d1: -self.d1,
            d2: -self.d2,
            d12: -self.d12,
        }
    }
}

impl Mul for HyperDual {
    type Output = Self;
    /// Правило произведения до второго порядка.
    /// Product rule up to second order.
    fn mul(self, o: Self) -> Self {
        Self {
            v: self.v * o.v,
            d1: self.d1 * o.v + self.v * o.d1,
            d2: self.d2 * o.v + self.v * o.d2,
            d12: self.d12 * o.v + self.d1 * o.d2 + self.d2 * o.d1 + self.v * o.d12,
        }
    }
}

impl Div for HyperDual {
    type Output = Self;
    /// Правило частного до второго порядка.
    /// Quotient rule up to second order.
    fn div(self, o: Self) -> Self {
        if !(o.v.abs() > EPS_GUARD) {
            return Self {
                v: self.v / o.v,
                d1: 0.0,
                d2: 0.0,
                d12: 0.0,
            };
        }
        let q = self.v / o.v;
        let q1 = (self.d1 - q * o.d1) / o.v;
        let q2 = (self.d2 - q * o.d2) / o.v;
        let q12 = (self.d12 - q1 * o.d2 - q2 * o.d1 - q * o.d12) / o.v;
        Self {
            v: q,
            d1: q1,
            d2: q2,
            d12: q12,
        }
    }
}

impl Scalar for HyperDual {
    fn from_f64(v: f64) -> Self {
        Self::constant(v)
    }

    fn to_f64(self) -> f64 {
        self.v
    }

    fn zero() -> Self {
        Self::constant(0.0)
    }

    fn one() -> Self {
        Self::constant(1.0)
    }

    /// Модуль: негладкая операция, вторые производные нулевые.
    /// Absolute value: a non-smooth operation, second derivatives are zero.
    fn abs(self) -> Self {
        let s = if self.v > 0.0 {
            1.0
        } else if self.v < 0.0 {
            -1.0
        } else {
            0.0
        };
        Self {
            v: self.v.abs(),
            d1: s * self.d1,
            d2: s * self.d2,
            d12: 0.0,
        }
    }

    /// Корень: `f′ = 1/(2√u)`, `f″ = −1/(4u^{3/2})`.
    /// Square root: `f′ = 1/(2√u)`, `f″ = −1/(4u^{3/2})`.
    fn sqrt(self) -> Self {
        let r = self.v.sqrt();
        if !(self.v > EPS_GUARD) {
            return Self::constant(r);
        }
        let f1 = 0.5 / r;
        let f2 = -0.25 / (r * r * r);
        self.chain(r, f1, f2)
    }

    fn sin(self) -> Self {
        let s = self.v.sin();
        let c = self.v.cos();
        self.chain(s, c, -s)
    }

    fn cos(self) -> Self {
        let s = self.v.sin();
        let c = self.v.cos();
        self.chain(c, -s, -c)
    }

    /// `atan2(self, x)` до второго порядка по обоим направлениям.
    /// `atan2(self, x)` up to second order along both directions.
    ///
    /// # Математика / Math
    /// `θ = atan2(y, x)`, `D = x² + y²`, `N₁ = x·y₁ − y·x₁`;
    /// `θ₁ = N₁/D`, `θ₁₂ = (x₂y₁ + x·y₁₂ − y₂x₁ − y·x₁₂)/D − N₁·D₂/D²`,
    /// `D₂ = 2(x·x₂ + y·y₂)`.
    /// The same formulas in English notation.
    fn atan2(self, x: Self) -> Self {
        let den = self.v * self.v + x.v * x.v;
        if !(den > EPS_GUARD) {
            return Self::constant(self.v.atan2(x.v));
        }
        let n1 = x.v * self.d1 - self.v * x.d1;
        let n2 = x.v * self.d2 - self.v * x.d2;
        let dn12 = x.d2 * self.d1 + x.v * self.d12 - self.d2 * x.d1 - self.v * x.d12;
        let dden = 2.0 * (x.v * x.d2 + self.v * self.d2);
        let t12 = dn12 / den - n1 * dden / (den * den);
        Self {
            v: self.v.atan2(x.v),
            d1: n1 / den,
            d2: n2 / den,
            d12: t12,
        }
    }

    fn min(self, o: Self) -> Self {
        if o.v < self.v {
            o
        } else {
            self
        }
    }

    fn max(self, o: Self) -> Self {
        if self.v < o.v {
            o
        } else {
            self
        }
    }

    fn is_finite(self) -> bool {
        self.v.is_finite() && self.d1.is_finite() && self.d2.is_finite() && self.d12.is_finite()
    }
}

#[cfg(test)]
mod tests {
    use super::HyperDual;
    use ogcs_core::{Scalar, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn hyperdual_var_seeds_both_directions() {
        let x = HyperDual::var(2.0);
        assert!(close(x.d1, 1.0));
        assert!(close(x.d2, 1.0));
        assert!(close(x.second(), 0.0));
    }

    #[test]
    fn hyperdual_cube_second_derivative_is_six_x() {
        // f = x³, f″ = 6x
        let x = HyperDual::var(3.0);
        let f = x * x * x;
        assert!(close(f.v, 27.0));
        assert!(close(f.d1, 27.0));
        assert!(close(f.second(), 18.0));
    }

    #[test]
    fn hyperdual_product_mixed_partial_matches_analytic() {
        // f = x·y, ∂₁₂f = 1 при независимых направлениях
        let x = HyperDual {
            v: 3.0,
            d1: 1.0,
            d2: 0.0,
            d12: 0.0,
        };
        let y = HyperDual {
            v: 4.0,
            d1: 0.0,
            d2: 1.0,
            d12: 0.0,
        };
        let f = x * y;
        assert!(close(f.v, 12.0));
        assert!(close(f.d1, 4.0));
        assert!(close(f.d2, 3.0));
        assert!(close(f.second(), 1.0));
    }

    #[test]
    fn hyperdual_quotient_second_derivative_matches_analytic() {
        // f = 1/x, f′ = −1/x², f″ = 2/x³
        let x = HyperDual::var(2.0);
        let f = HyperDual::one() / x;
        assert!(close(f.v, 0.5));
        assert!(close(f.d1, -0.25));
        assert!(close(f.second(), 0.25));
    }

    #[test]
    fn hyperdual_sin_second_derivative_is_minus_sin() {
        let x = HyperDual::var(0.9);
        let f = Scalar::sin(x);
        assert!(close(f.v, 0.9f64.sin()));
        assert!(close(f.d1, 0.9f64.cos()));
        assert!(close(f.second(), -0.9f64.sin()));
    }

    #[test]
    fn hyperdual_cos_second_derivative_is_minus_cos() {
        let x = HyperDual::var(0.4);
        let f = Scalar::cos(x);
        assert!(close(f.second(), -0.4f64.cos()));
    }

    #[test]
    fn hyperdual_sqrt_second_derivative_matches_analytic() {
        // f = √x, f″ = −1/(4 x^{3/2})
        let x = HyperDual::var(4.0);
        let f = Scalar::sqrt(x);
        assert!(close(f.v, 2.0));
        assert!(close(f.d1, 0.25));
        assert!(close(f.second(), -1.0 / 32.0));
    }

    #[test]
    fn hyperdual_atan2_mixed_partial_matches_analytic() {
        // θ = atan2(y, x), ∂₁₂θ при y по направлению 1 и x по направлению 2:
        // ∂₂(x/D) = (D − x·2x)/D² = (y² − x²)/D²
        let y = HyperDual {
            v: 1.0,
            d1: 1.0,
            d2: 0.0,
            d12: 0.0,
        };
        let x = HyperDual {
            v: 2.0,
            d1: 0.0,
            d2: 1.0,
            d12: 0.0,
        };
        let t = Scalar::atan2(y, x);
        let den = 5.0f64;
        assert!(close(t.d1, 2.0 / den));
        assert!(close(t.d2, -1.0 / den));
        assert!(close(t.second(), (1.0 - 4.0) / (den * den)));
    }

    #[test]
    fn hyperdual_abs_second_derivative_is_zero() {
        let x = HyperDual::var(-2.0);
        let f = Scalar::abs(x);
        assert!(close(f.v, 2.0));
        assert!(close(f.d1, -1.0));
        assert!(close(f.second(), 0.0));
    }

    #[test]
    fn hyperdual_min_max_select_branch() {
        let a = HyperDual::var(1.0);
        let b = HyperDual::var(3.0);
        assert!(close(Scalar::min(a, b).v, 1.0));
        assert!(close(Scalar::max(a, b).v, 3.0));
    }

    #[test]
    fn hyperdual_is_finite_checks_all_components() {
        let mut x = HyperDual::var(1.0);
        assert!(Scalar::is_finite(x));
        x.d12 = f64::INFINITY;
        assert!(!Scalar::is_finite(x));
    }

    #[test]
    fn hyperdual_div_by_zero_has_zero_derivatives() {
        let x = HyperDual::var(1.0);
        let z = HyperDual::zero();
        let f = x / z;
        assert!(close(f.d1, 0.0));
        assert!(close(f.second(), 0.0));
    }

    #[test]
    fn hyperdual_order_compares_values() {
        let a = HyperDual::var(1.0);
        let b = HyperDual::var(2.0);
        assert!(a < b);
        let c = HyperDual::from_f64(1.0);
        assert!(a.partial_cmp(&c).is_none());
    }

    #[test]
    fn hyperdual_neg_flips_all_components() {
        let x = HyperDual {
            v: 2.0,
            d1: 3.0,
            d2: 4.0,
            d12: 5.0,
        };
        let n = -x;
        assert!(close(n.v, -2.0));
        assert!(close(n.d1, -3.0));
        assert!(close(n.d2, -4.0));
        assert!(close(n.d12, -5.0));
    }
}
