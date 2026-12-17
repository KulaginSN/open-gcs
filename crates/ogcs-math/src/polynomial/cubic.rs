// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/polynomial/cubic.rs
// Назначение: кубическое уравнение — depressed-форма, тригонометрическая ветвь и Кардано.
// Purpose   : the cubic equation — depressed form, trigonometric branch and Cardano.
//
// Математика: MATH.md §8 (приведение к t³ + pt + q, дискриминант, тригонометрическая
//             форма при трёх действительных корнях, Кардано при одном, полировка
//             Ньютоном 1–2 шага), §20 (EPS_GUARD, TAU_RELATIVE)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use crate::polynomial::quadratic::{push_finite, quadratic, sort_ascending, Roots};
use core::f64::consts::TAU;
use ogcs_core::{EPS_GUARD, TAU_RELATIVE};

/// Делитель приведения `x = t − B/3` и коэффициентов depressed-формы.
/// The divisor of the shift `x = t − B/3` and of the depressed coefficients.
const THIRD: f64 = 1.0 / 3.0;
/// Знаменатель члена `2B³/27` в `q` depressed-кубики.
/// Denominator of the `2B³/27` term in the depressed `q`.
const Q_DEN: f64 = 27.0;
/// Коэффициент производной `3a·x²`. / Coefficient of the derivative `3a·x²`.
const THREE: f64 = 3.0;
/// Число шагов полировки Ньютоном (`MATH.md` §8: 1–2).
/// Number of Newton polishing steps (`MATH.md` §8: 1–2).
const POLISH_STEPS: u32 = 2;

/// Значение полинома по схеме Горнера. / Horner evaluation of the polynomial.
fn horner(coeffs: &[f64], x: f64) -> f64 {
    let mut acc = 0.0;
    for &c in coeffs {
        acc = acc * x + c;
    }
    acc
}

/// Полировка корня Ньютоном (1–2 шага), с защитой от нулевой производной.
/// Newton polishing of a root (1–2 steps), guarded against a zero derivative.
fn polish(coeffs: &[f64], x: f64) -> f64 {
    let a = coeffs.first().copied().unwrap_or(0.0);
    let b = coeffs.get(1).copied().unwrap_or(0.0);
    let c = coeffs.get(2).copied().unwrap_or(0.0);
    let mut v = x;
    for _ in 0..POLISH_STEPS {
        if !v.is_finite() {
            break;
        }
        let f = horner(coeffs, v);
        let df = (THREE * a * v + 2.0 * b) * v + c;
        if !(df.abs() > EPS_GUARD) {
            break;
        }
        v -= f / df;
    }
    v
}

/// Кубическое уравнение `a·x³ + b·x² + c·x + d = 0`.
/// The cubic equation `a·x³ + b·x² + c·x + d = 0`.
///
/// # Математика / Math
/// `MATH.md` §8: приведение `x = t − B/3` к `t³ + p·t + q`, дискриминант
/// `Δ = (q/2)² + (p/3)³`; при `Δ < 0` — тригонометрическая форма (три
/// действительных корня), при `Δ > 0` — Кардано (один), при `Δ = 0` — кратные
/// корни; далее полировка Ньютоном.
/// `MATH.md` §8: the shift `x = t − B/3` gives `t³ + p·t + q`, the discriminant
/// is `Δ = (q/2)² + (p/3)³`; `Δ < 0` uses the trigonometric form (three real
/// roots), `Δ > 0` uses Cardano (one root), `Δ = 0` gives multiple roots;
/// Newton polishing follows.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// `|a| ≤ τ_rel·max(|b|,|c|,|d|)` или `a = 0` → квадратное уравнение;
/// неконечные коэффициенты → пустой набор.
/// `|a| ≤ τ_rel·max(|b|,|c|,|d|)` or `a = 0` → the quadratic case; non-finite
/// coefficients → an empty set.
///
/// # Сложность / Complexity
/// O(1), без аллокаций и рекурсии. / O(1), allocation-free and non-recursive.
pub fn cubic(a: f64, b: f64, c: f64, d: f64) -> Roots {
    let mut roots = Roots::default();
    if !a.is_finite() || !b.is_finite() || !c.is_finite() || !d.is_finite() {
        return roots;
    }
    let scale = b.abs().max(c.abs()).max(d.abs());
    if a == 0.0 || a.abs() <= TAU_RELATIVE * scale {
        return quadratic(b, c, d);
    }

    let cb = b / a;
    let cc = c / a;
    let cd = d / a;
    let shift = -cb * THIRD;
    let p = cc - cb * cb * THIRD;
    let q = 2.0 * cb * cb * cb / Q_DEN - cb * cc * THIRD + cd;

    let half_q = 0.5 * q;
    let p3 = p * THIRD;
    let delta = half_q * half_q + p3 * p3 * p3;

    if delta > 0.0 {
        // Кардано: один действительный корень / Cardano: one real root.
        let sq = libm::sqrt(delta);
        let u = libm::cbrt(-half_q + sq);
        let v = libm::cbrt(-half_q - sq);
        push_finite(&mut roots, polish(&[a, b, c, d], u + v + shift));
    } else if delta < 0.0 {
        // Тригонометрическая форма: три действительных корня.
        // Trigonometric form: three real roots.
        let r = libm::sqrt(-(p3 * p3 * p3));
        if r > EPS_GUARD {
            let mut cos_arg = -half_q / r;
            if cos_arg > 1.0 {
                cos_arg = 1.0;
            }
            if cos_arg < -1.0 {
                cos_arg = -1.0;
            }
            let phi = libm::acos(cos_arg);
            let m = 2.0 * libm::sqrt(-p3);
            for k in 0..3 {
                let angle = (phi + TAU * f64::from(k)) * THIRD;
                let t = m * libm::cos(angle);
                push_finite(&mut roots, polish(&[a, b, c, d], t + shift));
            }
        }
    } else if p3 == 0.0 && half_q == 0.0 {
        // Тройной корень / a triple root.
        push_finite(&mut roots, polish(&[a, b, c, d], shift));
    } else {
        // Двойной и простой корни / a double and a simple root.
        let u = libm::cbrt(-half_q);
        push_finite(&mut roots, polish(&[a, b, c, d], 2.0 * u + shift));
        push_finite(&mut roots, polish(&[a, b, c, d], -u + shift));
    }

    sort_ascending(&mut roots);
    roots
}

#[cfg(test)]
mod tests {
    use super::cubic;
    use ogcs_core::{TAU_RELATIVE, TAU_RESIDUAL};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn resid(coeffs: &[f64], x: f64) -> f64 {
        let mut acc = 0.0;
        for &c in coeffs {
            acc = acc * x + c;
        }
        acc
    }

    #[test]
    fn cubic_three_real_roots_are_found_and_sorted() {
        let coeffs = [1.0, -6.0, 11.0, -6.0];
        let r = cubic(coeffs[0], coeffs[1], coeffs[2], coeffs[3]);
        assert_eq!(r.real.len(), 3);
        assert!(close(r.real[0], 1.0));
        assert!(close(r.real[1], 2.0));
        assert!(close(r.real[2], 3.0));
    }

    #[test]
    fn cubic_one_real_root_matches_cardano() {
        let coeffs = [1.0, 0.0, 1.0, 1.0];
        let r = cubic(coeffs[0], coeffs[1], coeffs[2], coeffs[3]);
        assert_eq!(r.real.len(), 1);
        let x = r.real[0];
        assert!(close(x, -0.6823278038280193));
        assert!(resid(&coeffs, x).abs() <= TAU_RESIDUAL);
    }

    #[test]
    fn cubic_triple_root_at_zero_returns_single_value() {
        let r = cubic(1.0, 0.0, 0.0, 0.0);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 0.0));
    }

    #[test]
    fn cubic_triple_root_shifted_is_recovered() {
        // (x−1)³ = x³ − 3x² + 3x − 1
        let coeffs = [1.0, -3.0, 3.0, -1.0];
        let r = cubic(coeffs[0], coeffs[1], coeffs[2], coeffs[3]);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 1.0));
    }

    #[test]
    fn cubic_double_root_returns_two_distinct_values() {
        // (x−1)²(x+2) = x³ − 3x + 2
        let coeffs = [1.0, 0.0, -3.0, 2.0];
        let r = cubic(coeffs[0], coeffs[1], coeffs[2], coeffs[3]);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], -2.0));
        assert!(close(r.real[1], 1.0));
    }

    #[test]
    fn cubic_zero_leading_falls_back_to_quadratic() {
        let r = cubic(0.0, 1.0, -3.0, 2.0);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], 1.0));
        assert!(close(r.real[1], 2.0));
    }

    #[test]
    fn cubic_tiny_leading_uses_quadratic_branch() {
        let r = cubic(1.0e-20, 1.0, -3.0, 2.0);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], 1.0));
    }

    #[test]
    fn cubic_roots_satisfy_polynomial() {
        let coeffs = [2.0, -4.0, -22.0, 24.0];
        let r = cubic(coeffs[0], coeffs[1], coeffs[2], coeffs[3]);
        assert!(!r.real.is_empty());
        for &x in r.real.iter() {
            let scale = 24.0 + 22.0 * x.abs() + 4.0 * x * x + 2.0 * x * x * x.abs();
            assert!(resid(&coeffs, x).abs() <= TAU_RESIDUAL * (1.0 + scale));
        }
    }

    #[test]
    fn cubic_non_finite_input_is_empty() {
        assert!(cubic(f64::NAN, 1.0, 1.0, 1.0).real.is_empty());
        assert!(cubic(1.0, 1.0, f64::INFINITY, 1.0).real.is_empty());
    }

    #[test]
    fn cubic_depressed_shift_is_applied() {
        // x³ − 1: единственный действительный корень 1.
        // x³ − 1: the only real root is 1.
        let r = cubic(1.0, 0.0, 0.0, -1.0);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 1.0));
    }
}
