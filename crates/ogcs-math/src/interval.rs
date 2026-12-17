// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/interval.rs
// Назначение: интервальная арифметика с округлением концов наружу для верификации корней.
// Purpose   : interval arithmetic with outward-rounded endpoints for root verification.
//
// Математика: MATH.md §18 (округление наружу; sin/cos/sqrt по монотонным участкам;
//             интервальный Ньютон/Кравчик — у потребителя), §8 (atan2_robust)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use core::cmp::Ordering;
use core::f64::consts::{FRAC_PI_2, PI, TAU};
use core::ops::{Add, Div, Mul, Sub};
use ogcs_core::Scalar;

/// Граница разрешимости периодичности: `2^53`, выше шаг f64 больше периода/2π.
/// Resolvability limit of periodicity: `2^53`, above it the f64 step exceeds the period/2π.
const SIN_ARG_LIMIT: f64 = 9_007_199_254_740_992.0;

/// Число проверяемых критических точек: при ширине < 2π их не больше двух,
/// третий кандидат — запас на округление границ.
/// Number of critical points checked: with width < 2π there are at most two,
/// the third candidate is a margin for endpoint rounding.
const SIN_MAX_CRITICAL: u32 = 3;

/// Округляет конец вниз (наружу). / Rounds an endpoint downward (outward).
fn round_down(v: f64) -> f64 {
    if v.is_nan() || v.is_infinite() {
        return v;
    }
    libm::nextafter(v, f64::NEG_INFINITY)
}

/// Округляет конец вверх (наружу). / Rounds an endpoint upward (outward).
fn round_up(v: f64) -> f64 {
    if v.is_nan() || v.is_infinite() {
        return v;
    }
    libm::nextafter(v, f64::INFINITY)
}

/// Минимум четырёх значений (вход без NaN). / Minimum of four values (NaN-free input).
fn min4(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let mut m = a;
    for v in [b, c, d] {
        if v < m {
            m = v;
        }
    }
    m
}

/// Максимум четырёх значений (вход без NaN). / Maximum of four values (NaN-free input).
fn max4(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let mut m = a;
    for v in [b, c, d] {
        if v > m {
            m = v;
        }
    }
    m
}

/// Интервал `[lo, hi]` с округлением концов наружу.
/// The interval `[lo, hi]` with outward-rounded endpoints.
///
/// # Математика / Math
/// `MATH.md` §18: арифметика с округлением концов наружу; `sin`/`cos`/`sqrt` —
/// по монотонным участкам с учётом критических точек. Результат всегда содержит
/// точное множество значений (сверх-аппроксимация).
/// `MATH.md` §18: outward-rounded arithmetic; `sin`/`cos`/`sqrt` follow monotone
/// segments including critical points. The result always contains the exact
/// value set (an over-approximation).
///
/// # Единицы / Units
/// Безразмерные внутренние величины; углы в радианах.
/// Dimensionless internal quantities; angles in radians.
///
/// # Вырождения / Degeneracies
/// Деление на интервал, содержащий ноль, даёт всю прямую; `sqrt` при `hi < 0`
/// и неупорядоченные границы дают NaN-интервал; слишком широкие или большие
/// аргументы тригонометрии дают `[-1, 1]`.
/// Division by an interval containing zero yields the whole line; `sqrt` with
/// `hi < 0` and unordered bounds yield a NaN interval; overly wide or large
/// trigonometric arguments yield `[-1, 1]`.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug)]
pub struct Interval {
    /// Нижняя граница. / The lower bound.
    pub lo: f64,
    /// Верхняя граница. / The upper bound.
    pub hi: f64,
}

impl Interval {
    /// Вся прямая. / The whole real line.
    fn whole() -> Self {
        Self {
            lo: f64::NEG_INFINITY,
            hi: f64::INFINITY,
        }
    }

    /// NaN-интервал (неопределённый результат). / A NaN interval (undefined result).
    fn nan() -> Self {
        Self {
            lo: f64::NAN,
            hi: f64::NAN,
        }
    }

    /// Вырожденный интервал-точка. / A degenerate point interval.
    fn point(v: f64) -> Self {
        Self { lo: v, hi: v }
    }

    /// Упорядоченность границ. / Whether the bounds are ordered.
    fn ordered(self) -> bool {
        self.lo <= self.hi
    }

    /// Содержит ли интервал ноль. / Whether the interval contains zero.
    ///
    /// # Математика / Math
    /// `MATH.md` §18: признак неопределённости деления и знакопеременности.
    /// `MATH.md` §18: the marker of undefined division and of a sign change.
    #[inline]
    pub fn contains_zero(&self) -> bool {
        self.lo <= 0.0 && 0.0 <= self.hi
    }

    /// Ширина интервала (диагностическая, без округления наружу).
    /// The interval width (diagnostic, not outward-rounded).
    ///
    /// # Единицы / Units
    /// Те же безразмерные единицы, что и границы.
    /// The same dimensionless units as the bounds.
    #[inline]
    pub fn width(&self) -> f64 {
        self.hi - self.lo
    }

    /// Квадратный корень по монотонной ветви. / Square root over the monotone branch.
    ///
    /// # Математика / Math
    /// `MATH.md` §18: `sqrt` монотонен на `[0, ∞)`; отрицательная часть
    /// отсекается, при `hi < 0` результат не определён (NaN).
    /// `MATH.md` §18: `sqrt` is monotone on `[0, ∞)`; the negative part is
    /// clipped, and `hi < 0` yields an undefined (NaN) result.
    pub fn sqrt(self) -> Self {
        if !self.ordered() || self.hi < 0.0 {
            return Self::nan();
        }
        let lo = if self.lo > 0.0 { self.lo } else { 0.0 };
        Self {
            lo: round_down(libm::sqrt(lo)),
            hi: round_up(libm::sqrt(self.hi)),
        }
    }

    /// Синус: оболочка по концам и критическим точкам `π/2 + kπ`.
    /// Sine: the hull over the endpoints and the critical points `π/2 + kπ`.
    ///
    /// # Математика / Math
    /// `MATH.md` §18: монотонные участки; максимум `+1` при чётном `k`,
    /// минимум `−1` при нечётном.
    /// `MATH.md` §18: monotone segments; the maximum `+1` for even `k`, the
    /// minimum `−1` for odd `k`.
    ///
    /// # Сложность / Complexity
    /// O(1), не более трёх кандидатов, без аллокаций.
    /// O(1), at most three candidates, allocation-free.
    pub fn sin(self) -> Self {
        if !self.ordered() {
            return Self::nan();
        }
        if !self.lo.is_finite()
            || !self.hi.is_finite()
            || self.width() >= TAU
            || self.lo.abs() > SIN_ARG_LIMIT
            || self.hi.abs() > SIN_ARG_LIMIT
        {
            return Self::point(-1.0).join_hi(1.0);
        }
        let a = libm::sin(self.lo);
        let b = libm::sin(self.hi);
        let mut lo = if a < b { a } else { b };
        let mut hi = if a > b { a } else { b };
        let k0 = libm::ceil((self.lo - FRAC_PI_2) / PI);
        for i in 0..SIN_MAX_CRITICAL {
            let k = k0 + f64::from(i);
            let x = FRAC_PI_2 + k * PI;
            if x < self.lo || x > self.hi {
                continue;
            }
            if libm::fmod(k, 2.0) == 0.0 {
                hi = 1.0;
            } else {
                lo = -1.0;
            }
        }
        Self {
            lo: round_down(lo),
            hi: round_up(hi),
        }
    }

    /// Косинус: оболочка по концам и критическим точкам `kπ`.
    /// Cosine: the hull over the endpoints and the critical points `kπ`.
    ///
    /// # Математика / Math
    /// `MATH.md` §18: монотонные участки; максимум `+1` при чётном `k`,
    /// минимум `−1` при нечётном. Требуется трейтом `Scalar`.
    /// `MATH.md` §18: monotone segments; the maximum `+1` for even `k`, the
    /// minimum `−1` for odd `k`. Required by the `Scalar` trait.
    pub fn cos(self) -> Self {
        if !self.ordered() {
            return Self::nan();
        }
        if !self.lo.is_finite()
            || !self.hi.is_finite()
            || self.width() >= TAU
            || self.lo.abs() > SIN_ARG_LIMIT
            || self.hi.abs() > SIN_ARG_LIMIT
        {
            return Self::point(-1.0).join_hi(1.0);
        }
        let a = libm::cos(self.lo);
        let b = libm::cos(self.hi);
        let mut lo = if a < b { a } else { b };
        let mut hi = if a > b { a } else { b };
        let k0 = libm::ceil(self.lo / PI);
        for i in 0..SIN_MAX_CRITICAL {
            let k = k0 + f64::from(i);
            let x = k * PI;
            if x < self.lo || x > self.hi {
                continue;
            }
            if libm::fmod(k, 2.0) == 0.0 {
                hi = 1.0;
            } else {
                lo = -1.0;
            }
        }
        Self {
            lo: round_down(lo),
            hi: round_up(hi),
        }
    }

    /// Заменяет верхнюю границу (приватный строитель широких оболочек).
    /// Replaces the upper bound (private builder of wide hulls).
    fn join_hi(self, hi: f64) -> Self {
        Self { lo: self.lo, hi }
    }
}

// Равенство структурное; порядок — частичный: сравнимы только непересекающиеся
// интервалы и совпадающие пары границ.
// Equality is structural; the order is partial: only disjoint intervals and
// identical bound pairs are comparable.
impl PartialEq for Interval {
    fn eq(&self, other: &Self) -> bool {
        self.lo == other.lo && self.hi == other.hi
    }
}

impl PartialOrd for Interval {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        if self == other {
            return Some(Ordering::Equal);
        }
        if self.hi < other.lo {
            return Some(Ordering::Less);
        }
        if self.lo > other.hi {
            return Some(Ordering::Greater);
        }
        None
    }
}

impl Add for Interval {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            lo: round_down(self.lo + o.lo),
            hi: round_up(self.hi + o.hi),
        }
    }
}

impl Sub for Interval {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self {
            lo: round_down(self.lo - o.hi),
            hi: round_up(self.hi - o.lo),
        }
    }
}

impl Mul for Interval {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let p = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        for v in p {
            if v.is_nan() {
                return Self::whole();
            }
        }
        Self {
            lo: round_down(min4(p[0], p[1], p[2], p[3])),
            hi: round_up(max4(p[0], p[1], p[2], p[3])),
        }
    }
}

impl Div for Interval {
    type Output = Self;
    /// Деление: при нуле в делителе — вся прямая (консервативно).
    /// Division: with zero in the divisor — the whole line (conservative).
    fn div(self, o: Self) -> Self {
        if o.contains_zero() || !self.ordered() || !o.ordered() {
            return Self::whole();
        }
        let q = [
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ];
        for v in q {
            if v.is_nan() {
                return Self::whole();
            }
        }
        Self {
            lo: round_down(min4(q[0], q[1], q[2], q[3])),
            hi: round_up(max4(q[0], q[1], q[2], q[3])),
        }
    }
}

impl Scalar for Interval {
    fn from_f64(v: f64) -> Self {
        Self::point(v)
    }

    /// Середина интервала; для неограниченных — консервативное представление.
    /// The midpoint; for unbounded intervals a conservative representative.
    fn to_f64(self) -> f64 {
        if self.lo.is_finite() && self.hi.is_finite() {
            return 0.5 * self.lo + 0.5 * self.hi;
        }
        if self.lo == f64::NEG_INFINITY && self.hi == f64::INFINITY {
            return 0.0;
        }
        if self.lo == f64::NEG_INFINITY {
            return f64::MIN;
        }
        if self.hi == f64::INFINITY {
            return f64::MAX;
        }
        f64::NAN
    }

    fn zero() -> Self {
        Self::point(0.0)
    }

    fn one() -> Self {
        Self::point(1.0)
    }

    /// Модуль: оболочка `|X|`. / Absolute value: the hull of `|X|`.
    fn abs(self) -> Self {
        if self.lo >= 0.0 {
            return self;
        }
        if self.hi <= 0.0 {
            return Self {
                lo: -self.hi,
                hi: -self.lo,
            };
        }
        let hi = if -self.lo > self.hi {
            -self.lo
        } else {
            self.hi
        };
        Self {
            lo: 0.0,
            hi: round_up(hi),
        }
    }

    fn sqrt(self) -> Self {
        Interval::sqrt(self)
    }

    fn sin(self) -> Self {
        Interval::sin(self)
    }

    fn cos(self) -> Self {
        Interval::cos(self)
    }

    /// Грубая оболочка `atan2`: точка — только для вырожденных интервалов.
    /// A coarse `atan2` hull: a point only for degenerate intervals.
    ///
    /// # Математика / Math
    /// `MATH.md` §18 не задаёт интервальный `atan2`; взята консервативная
    /// оболочка `(−π, π]`, точное значение — через `atan2_robust` для точек.
    /// `MATH.md` §18 gives no interval `atan2`; the conservative hull `(−π, π]`
    /// is used, with the exact `atan2_robust` value for point intervals.
    fn atan2(self, x: Self) -> Self {
        if self.lo == self.hi && x.lo == x.hi {
            return Self::point(crate::robust::angles::atan2_robust(self.lo, x.lo));
        }
        Self { lo: -PI, hi: PI }
    }

    fn min(self, o: Self) -> Self {
        Self {
            lo: <f64 as Scalar>::min(self.lo, o.lo),
            hi: <f64 as Scalar>::min(self.hi, o.hi),
        }
    }

    fn max(self, o: Self) -> Self {
        Self {
            lo: <f64 as Scalar>::max(self.lo, o.lo),
            hi: <f64 as Scalar>::max(self.hi, o.hi),
        }
    }

    fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite()
    }
}

#[cfg(test)]
mod tests {
    use super::Interval;
    use ogcs_core::Scalar;
    use proptest::prelude::*;

    fn iv(lo: f64, hi: f64) -> Interval {
        Interval { lo, hi }
    }

    fn holds(x: Interval, v: f64) -> bool {
        x.lo <= v && v <= x.hi
    }

    #[test]
    fn interval_contains_zero_detects_sign_change() {
        assert!(iv(-1.0, 2.0).contains_zero());
        assert!(iv(0.0, 1.0).contains_zero());
        assert!(!iv(1.0, 2.0).contains_zero());
        assert!(!iv(-2.0, -1.0).contains_zero());
    }

    #[test]
    fn interval_width_matches_bounds() {
        let w = iv(-1.0, 3.0).width();
        assert!((w - 4.0).abs() <= 1.0e-12);
    }

    #[test]
    fn interval_add_contains_exact_sums() {
        let x = iv(-1.0, 2.0);
        let y = iv(3.0, 5.0);
        let z = x + y;
        for a in [x.lo, x.hi] {
            for b in [y.lo, y.hi] {
                assert!(holds(z, a + b));
            }
        }
    }

    #[test]
    fn interval_sub_contains_exact_differences() {
        let x = iv(-1.0, 2.0);
        let y = iv(3.0, 5.0);
        let z = x - y;
        for a in [x.lo, x.hi] {
            for b in [y.lo, y.hi] {
                assert!(holds(z, a - b));
            }
        }
    }

    #[test]
    fn interval_mul_contains_exact_products() {
        let x = iv(-2.0, 3.0);
        let y = iv(-4.0, 5.0);
        let z = x * y;
        for a in [x.lo, x.hi] {
            for b in [y.lo, y.hi] {
                assert!(holds(z, a * b));
            }
        }
    }

    #[test]
    fn interval_div_contains_exact_quotients() {
        let x = iv(-2.0, 3.0);
        let y = iv(2.0, 5.0);
        let z = x / y;
        for a in [x.lo, x.hi] {
            for b in [y.lo, y.hi] {
                assert!(holds(z, a / b));
            }
        }
    }

    #[test]
    fn interval_div_by_zero_span_is_whole_line() {
        let z = iv(1.0, 2.0) / iv(-1.0, 1.0);
        assert!(z.lo.is_infinite());
        assert!(z.hi.is_infinite());
    }

    #[test]
    fn interval_sqrt_contains_exact_roots() {
        let x = iv(1.0, 9.0);
        let r = x.sqrt();
        for v in [1.0f64, 2.0, 4.0, 9.0] {
            assert!(holds(r, libm::sqrt(v)));
        }
    }

    #[test]
    fn interval_sqrt_of_negative_is_nan() {
        let r = iv(-4.0, -1.0).sqrt();
        assert!(r.lo.is_nan());
        assert!(r.hi.is_nan());
    }

    #[test]
    fn interval_sqrt_clips_negative_lower_bound() {
        let r = iv(-1.0, 4.0).sqrt();
        assert!(r.lo <= 0.0);
        assert!(r.hi >= 2.0);
    }

    #[test]
    fn interval_sin_contains_exact_values_and_extremum() {
        let x = iv(0.0, core::f64::consts::PI);
        let s = x.sin();
        for v in [0.0f64, 0.5, 1.5, 3.0] {
            assert!(holds(s, libm::sin(v)));
        }
        assert!(s.hi >= 1.0);
        assert!(s.lo <= 0.0);
    }

    #[test]
    fn interval_sin_spanning_minimum_includes_minus_one() {
        let x = iv(3.0, 5.0);
        let s = x.sin();
        assert!(s.lo <= -1.0);
        for v in [3.0f64, 4.0, 4.7, 5.0] {
            assert!(holds(s, libm::sin(v)));
        }
    }

    #[test]
    fn interval_sin_of_wide_interval_is_full_range() {
        let s = iv(0.0, 10.0).sin();
        assert!(s.lo <= -1.0);
        assert!(s.hi >= 1.0);
    }

    #[test]
    fn interval_sin_of_huge_argument_is_full_range() {
        let s = iv(1.0e18, 1.0e18 + 1.0).sin();
        assert!(s.lo <= -1.0);
        assert!(s.hi >= 1.0);
    }

    #[test]
    fn interval_cos_contains_exact_values_and_extremum() {
        let x = iv(-1.0, 1.0);
        let c = x.cos();
        for v in [-1.0f64, -0.3, 0.0, 0.7, 1.0] {
            assert!(holds(c, libm::cos(v)));
        }
        assert!(c.hi >= 1.0);
    }

    #[test]
    fn interval_scalar_point_matches_f64_arithmetic() {
        let a: Interval = Scalar::from_f64(3.0);
        let b: Interval = Scalar::from_f64(-2.0);
        let sum = a + b;
        let prod = a * b;
        assert!((Scalar::to_f64(sum) - 1.0).abs() <= 1.0e-12);
        assert!((Scalar::to_f64(prod) + 6.0).abs() <= 1.0e-12);
    }

    #[test]
    fn interval_scalar_zero_and_one_are_points() {
        let z: Interval = Scalar::zero();
        let o: Interval = Scalar::one();
        assert!(z.lo == z.hi);
        assert!(o.lo == o.hi);
        assert!((Scalar::to_f64(o) - 1.0).abs() <= 1.0e-12);
    }

    #[test]
    fn interval_scalar_abs_spans_zero() {
        let a = Scalar::abs(iv(-3.0, 2.0));
        assert!(a.lo <= 0.0);
        assert!(a.hi >= 3.0);
        let b = Scalar::abs(iv(-5.0, -2.0));
        assert!(b.lo >= 2.0);
        assert!(b.hi >= 5.0);
    }

    #[test]
    fn interval_scalar_min_max_form_hull() {
        let x = iv(0.0, 2.0);
        let y = iv(1.0, 3.0);
        let mn = Scalar::min(x, y);
        let mx = Scalar::max(x, y);
        assert!(mn.lo <= 0.0);
        assert!(mn.hi <= 2.0);
        assert!(mx.lo >= 1.0);
        assert!(mx.hi >= 3.0);
    }

    #[test]
    fn interval_scalar_atan2_of_points_matches_f64() {
        let y: Interval = Scalar::from_f64(1.0);
        let x: Interval = Scalar::from_f64(1.0);
        let a = Scalar::atan2(y, x);
        let want = core::f64::consts::PI / 4.0;
        assert!((Scalar::to_f64(a) - want).abs() <= 1.0e-12);
    }

    #[test]
    fn interval_scalar_atan2_of_spans_is_coarse_hull() {
        let a = Scalar::atan2(iv(-1.0, 1.0), iv(-1.0, 1.0));
        assert!(a.lo <= -core::f64::consts::PI);
        assert!(a.hi >= core::f64::consts::PI);
    }

    #[test]
    fn interval_scalar_sqrt_and_sin_match_inherent() {
        let x = iv(1.0, 4.0);
        let a = Scalar::sqrt(x);
        let b = x.sqrt();
        assert_eq!(a.lo.to_bits(), b.lo.to_bits());
        let s1 = Scalar::sin(x);
        let s2 = x.sin();
        assert_eq!(s1.hi.to_bits(), s2.hi.to_bits());
    }

    #[test]
    fn interval_scalar_is_finite_checks_both_bounds() {
        assert!(Scalar::is_finite(iv(-1.0, 1.0)));
        assert!(!Scalar::is_finite(iv(f64::NEG_INFINITY, 1.0)));
        assert!(!Scalar::is_finite(iv(0.0, f64::NAN)));
    }

    #[test]
    fn interval_partial_order_compares_disjoint_only() {
        assert!(iv(0.0, 1.0) < iv(2.0, 3.0));
        assert!(iv(2.0, 3.0) > iv(0.0, 1.0));
        assert_eq!(
            iv(0.0, 1.0).partial_cmp(&iv(0.0, 1.0)),
            Some(core::cmp::Ordering::Equal)
        );
        assert!(iv(0.0, 2.0).partial_cmp(&iv(1.0, 3.0)).is_none());
    }

    #[test]
    fn interval_unordered_bounds_give_nan_functions() {
        let bad = iv(2.0, 1.0);
        assert!(bad.sqrt().lo.is_nan());
        assert!(bad.sin().lo.is_nan());
        assert!(bad.cos().hi.is_nan());
    }

    proptest! {
        #[test]
        fn interval_mul_always_contains_exact_products(
            a in -1.0e3f64..1.0e3,
            b in -1.0e3f64..1.0e3,
            c in -1.0e3f64..1.0e3,
            d in -1.0e3f64..1.0e3,
        ) {
            let x = iv(a.min(b), a.max(b));
            let y = iv(c.min(d), c.max(d));
            let z = x * y;
            for p in [a, b] {
                for q in [c, d] {
                    prop_assert!(z.lo <= p * q);
                    prop_assert!(p * q <= z.hi);
                }
            }
        }
    }
}
