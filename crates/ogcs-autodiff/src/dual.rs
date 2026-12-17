// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-autodiff (уровень 1)
// Файл   : src/dual.rs
// Назначение: дуальные числа фиксированной ширины — прямой режим на стеке.
// Purpose   : fixed-width dual numbers — stack-based forward mode.
//
// Математика: MATH.md §11 (дуальные: (a·b)′ = a′b + ab′; (a/b)′ = (a′b − ab′)/b²;
//             sin′ = cos·a′; sqrt′ = a′/(2√a)), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use core::cmp::Ordering;
use core::ops::{Add, Div, Mul, Neg, Sub};
use ogcs_core::{Scalar, EPS_GUARD};

/// Дуальное число: значение и `N` частных производных.
/// Dual number: a value and `N` partial derivatives.
///
/// # Математика / Math
/// `MATH.md` §11: `(v, d)`; правила `(a·b)′ = a′b + ab′`,
/// `(a/b)′ = (a′b − ab′)/b²`, `sin′ = cos·a′`, `sqrt′ = a′/(2√a)`.
/// `MATH.md` §11: `(v, d)` with the product, quotient, sine and square-root rules.
///
/// # Единицы / Units
/// Безразмерные внутренние величины; производные — по внутренним переменным.
/// Dimensionless internal quantities; derivatives are w.r.t. internal variables.
///
/// # Сложность / Complexity
/// Все операции O(N), без аллокаций (хранение на стеке).
/// All operations are O(N), allocation-free (stack storage).
///
/// # Ошибки / Errors
/// Паник нет; вырожденные знаменатели дают нулевую производную.
/// No panics; degenerate denominators yield a zero derivative.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dual<const N: usize> {
    /// Значение. / The value.
    pub v: f64,
    /// Частные производные. / The partial derivatives.
    pub d: [f64; N],
}

impl<const N: usize> Dual<N> {
    /// Переменная с единичной производной по направлению `i`.
    /// A variable with a unit derivative along direction `i`.
    ///
    /// # Вырождения / Degeneracies
    /// `i ≥ N` → все производные нулевые (константа).
    /// `i ≥ N` leaves all derivatives zero (a constant).
    pub fn var(v: f64, i: usize) -> Self {
        let mut d = [0.0; N];
        if let Some(slot) = d.get_mut(i) {
            *slot = 1.0;
        }
        Self { v, d }
    }

    /// Константа с нулевыми производными. / A constant with zero derivatives.
    pub fn constant(v: f64) -> Self {
        Self { v, d: [0.0; N] }
    }

    /// Поэлементное преобразование производных.
    /// Element-wise transformation of the derivatives.
    fn map(self, f: impl Fn(usize, f64) -> f64) -> Self {
        let mut d = [0.0; N];
        for (i, slot) in d.iter_mut().enumerate() {
            *slot = f(i, self.d.get(i).copied().unwrap_or(0.0));
        }
        Self { v: self.v, d }
    }
}

impl<const N: usize> Default for Dual<N> {
    fn default() -> Self {
        Self::constant(0.0)
    }
}

impl<const N: usize> PartialOrd for Dual<N> {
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

impl<const N: usize> Add for Dual<N> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let mut d = [0.0; N];
        for (i, slot) in d.iter_mut().enumerate() {
            *slot = self.d.get(i).copied().unwrap_or(0.0) + o.d.get(i).copied().unwrap_or(0.0);
        }
        Self { v: self.v + o.v, d }
    }
}

impl<const N: usize> Sub for Dual<N> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        let mut d = [0.0; N];
        for (i, slot) in d.iter_mut().enumerate() {
            *slot = self.d.get(i).copied().unwrap_or(0.0) - o.d.get(i).copied().unwrap_or(0.0);
        }
        Self { v: self.v - o.v, d }
    }
}

impl<const N: usize> Neg for Dual<N> {
    type Output = Self;
    fn neg(self) -> Self {
        self.map(|_, x| -x).with_value(-self.v)
    }
}

impl<const N: usize> Mul for Dual<N> {
    type Output = Self;
    /// Правило произведения: `(a·b)′ = a′b + ab′`.
    /// Product rule: `(a·b)′ = a′b + ab′`.
    fn mul(self, o: Self) -> Self {
        let mut d = [0.0; N];
        for (i, slot) in d.iter_mut().enumerate() {
            let a = self.d.get(i).copied().unwrap_or(0.0);
            let b = o.d.get(i).copied().unwrap_or(0.0);
            *slot = a * o.v + self.v * b;
        }
        Self { v: self.v * o.v, d }
    }
}

impl<const N: usize> Div for Dual<N> {
    type Output = Self;
    /// Правило частного: `(a/b)′ = (a′b − ab′)/b²`.
    /// Quotient rule: `(a/b)′ = (a′b − ab′)/b²`.
    fn div(self, o: Self) -> Self {
        let ok = o.v.abs() > EPS_GUARD;
        let den = o.v * o.v;
        let mut d = [0.0; N];
        if ok {
            for (i, slot) in d.iter_mut().enumerate() {
                let a = self.d.get(i).copied().unwrap_or(0.0);
                let b = o.d.get(i).copied().unwrap_or(0.0);
                *slot = (a * o.v - self.v * b) / den;
            }
        }
        Self { v: self.v / o.v, d }
    }
}

impl<const N: usize> Dual<N> {
    /// Заменяет значение, сохраняя производные (приватный строитель).
    /// Replaces the value, keeping the derivatives (private builder).
    fn with_value(self, v: f64) -> Self {
        Self { v, d: self.d }
    }
}

impl<const N: usize> Scalar for Dual<N> {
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

    /// Модуль: производная знака; в нуле — нулевая производная.
    /// Absolute value: the sign derivative; zero derivative at zero.
    fn abs(self) -> Self {
        let s = if self.v > 0.0 {
            1.0
        } else if self.v < 0.0 {
            -1.0
        } else {
            0.0
        };
        self.map(|_, x| s * x).with_value(self.v.abs())
    }

    /// Корень: `sqrt′ = a′/(2√a)`; при `a ≤ EPS_GUARD` производная нулевая.
    /// Square root: `sqrt′ = a′/(2√a)`; zero derivative for `a ≤ EPS_GUARD`.
    fn sqrt(self) -> Self {
        let r = self.v.sqrt();
        let ok = self.v > EPS_GUARD;
        let k = if ok { 0.5 / r } else { 0.0 };
        self.map(|_, x| k * x).with_value(r)
    }

    fn sin(self) -> Self {
        let c = self.v.cos();
        self.map(|_, x| c * x).with_value(self.v.sin())
    }

    fn cos(self) -> Self {
        let s = -self.v.sin();
        self.map(|_, x| s * x).with_value(self.v.cos())
    }

    /// `atan2(self, x)`: `dθ = (x·dy − y·dx)/(x² + y²)`.
    /// `atan2(self, x)`: `dθ = (x·dy − y·dx)/(x² + y²)`.
    fn atan2(self, x: Self) -> Self {
        let den = self.v * self.v + x.v * x.v;
        let ok = den > EPS_GUARD;
        let mut d = [0.0; N];
        if ok {
            for (i, slot) in d.iter_mut().enumerate() {
                let dy = self.d.get(i).copied().unwrap_or(0.0);
                let dx = x.d.get(i).copied().unwrap_or(0.0);
                *slot = (x.v * dy - self.v * dx) / den;
            }
        }
        Self {
            v: self.v.atan2(x.v),
            d,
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
        if !self.v.is_finite() {
            return false;
        }
        for &x in &self.d {
            if !x.is_finite() {
                return false;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::Dual;
    use ogcs_core::{Scalar, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn dual_var_seeds_single_direction() {
        let x: Dual<3> = Dual::var(2.0, 1);
        assert!(close(x.v, 2.0));
        assert!(close(x.d[0], 0.0));
        assert!(close(x.d[1], 1.0));
        assert!(close(x.d[2], 0.0));
    }

    #[test]
    fn dual_var_out_of_range_is_constant() {
        let x: Dual<2> = Dual::var(5.0, 7);
        assert!(close(x.d[0], 0.0));
        assert!(close(x.d[1], 0.0));
    }

    #[test]
    fn dual_constant_has_zero_derivatives() {
        let c: Dual<2> = Dual::constant(3.0);
        assert!(close(c.v, 3.0));
        assert!(close(c.d[0], 0.0));
    }

    #[test]
    fn dual_product_matches_analytic_derivative() {
        // f = x·y, ∂x = y, ∂y = x
        let x: Dual<2> = Dual::var(3.0, 0);
        let y: Dual<2> = Dual::var(4.0, 1);
        let f = x * y;
        assert!(close(f.v, 12.0));
        assert!(close(f.d[0], 4.0));
        assert!(close(f.d[1], 3.0));
    }

    #[test]
    fn dual_quotient_matches_analytic_derivative() {
        // f = x/y, ∂x = 1/y, ∂y = −x/y²
        let x: Dual<2> = Dual::var(6.0, 0);
        let y: Dual<2> = Dual::var(2.0, 1);
        let f = x / y;
        assert!(close(f.v, 3.0));
        assert!(close(f.d[0], 0.5));
        assert!(close(f.d[1], -1.5));
    }

    #[test]
    fn dual_sin_cos_match_analytic_derivatives() {
        let x: Dual<1> = Dual::var(0.7, 0);
        let s = Scalar::sin(x);
        let c = Scalar::cos(x);
        assert!(close(s.v, 0.7f64.sin()));
        assert!(close(s.d[0], 0.7f64.cos()));
        assert!(close(c.d[0], -0.7f64.sin()));
    }

    #[test]
    fn dual_sqrt_matches_analytic_derivative() {
        let x: Dual<1> = Dual::var(9.0, 0);
        let r = Scalar::sqrt(x);
        assert!(close(r.v, 3.0));
        assert!(close(r.d[0], 1.0 / 6.0));
    }

    #[test]
    fn dual_sqrt_at_zero_has_zero_derivative() {
        let x: Dual<1> = Dual::var(0.0, 0);
        let r = Scalar::sqrt(x);
        assert!(close(r.v, 0.0));
        assert!(close(r.d[0], 0.0));
    }

    #[test]
    fn dual_atan2_matches_analytic_gradient() {
        // θ = atan2(y, x): ∂y = x/(x²+y²), ∂x = −y/(x²+y²)
        let y: Dual<2> = Dual::var(1.0, 0);
        let x: Dual<2> = Dual::var(2.0, 1);
        let t = Scalar::atan2(y, x);
        assert!(close(t.v, 1.0f64.atan2(2.0)));
        assert!(close(t.d[0], 2.0 / 5.0));
        assert!(close(t.d[1], -1.0 / 5.0));
    }

    #[test]
    fn dual_chain_rule_matches_polynomial() {
        // f = (x² + 1)·x, f′ = 3x² + 1
        let x: Dual<1> = Dual::var(2.0, 0);
        let f = (x * x + Dual::constant(1.0)) * x;
        assert!(close(f.v, 10.0));
        assert!(close(f.d[0], 13.0));
    }

    #[test]
    fn dual_abs_and_neg_match_sign_rule() {
        let x: Dual<1> = Dual::var(-3.0, 0);
        let a = Scalar::abs(x);
        assert!(close(a.v, 3.0));
        assert!(close(a.d[0], -1.0));
        let n = -x;
        assert!(close(n.v, 3.0));
        assert!(close(n.d[0], -1.0));
    }

    #[test]
    fn dual_min_max_select_branch() {
        let a: Dual<1> = Dual::var(1.0, 0);
        let b: Dual<1> = Dual::var(2.0, 0);
        assert!(close(Scalar::min(a, b).v, 1.0));
        assert!(close(Scalar::max(a, b).v, 2.0));
    }

    #[test]
    fn dual_is_finite_checks_derivatives() {
        let mut x: Dual<1> = Dual::var(1.0, 0);
        assert!(Scalar::is_finite(x));
        x.d[0] = f64::NAN;
        assert!(!Scalar::is_finite(x));
    }

    #[test]
    fn dual_order_compares_values() {
        let a: Dual<1> = Dual::var(1.0, 0);
        let b: Dual<1> = Dual::var(2.0, 0);
        assert!(a < b);
        let c: Dual<1> = Dual::constant(1.0);
        assert!(a.partial_cmp(&c).is_none());
    }

    #[test]
    fn dual_zero_width_behaves_as_constant() {
        let x: Dual<0> = Dual::var(4.0, 0);
        let f = x * x;
        assert!(close(f.v, 16.0));
        assert!(close(Scalar::to_f64(f), 16.0));
    }
}
