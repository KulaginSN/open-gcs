// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/polynomial/quartic.rs
// Назначение: квартика методом Феррари — приведение, резольвента-кубика, две квадратуры.
// Purpose   : the quartic by Ferrari's method — depression, resolvent cubic, two quadratics.
//
// Математика: MATH.md §8 (квартика: Феррари либо сопровождающая матрица; полировка
//             Ньютоном), §8 (устойчивая квадратура), §20 (EPS_GUARD, TAU_RELATIVE)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use crate::polynomial::cubic::cubic;
use crate::polynomial::quadratic::{push_finite, quadratic, sort_ascending, Roots};
use ogcs_core::{SmallVec, EPS_GUARD, TAU_RELATIVE};

/// Делитель сдвига `x = u − B/4`. / Divisor of the shift `x = u − B/4`.
const FOURTH: f64 = 1.0 / 4.0;
/// Знаменатель члена `3B²/8` в `p`. / Denominator of `3B²/8` in `p`.
const EIGHTH: f64 = 1.0 / 8.0;
/// Знаменатель члена `B²C/16` в `r`. / Denominator of `B²C/16` in `r`.
const SIXTEENTH: f64 = 1.0 / 16.0;
/// Знаменатель члена `3B⁴/256` в `r`. / Denominator of `3B⁴/256` in `r`.
const R_DEN: f64 = 256.0;
/// Коэффициент `3` в `3B²` и `3B⁴`. / The coefficient `3` in `3B²` and `3B⁴`.
const THREE: f64 = 3.0;
/// Коэффициент `8` резольвенты `8y³ + 8py² + (2p²−8r)y − q² = 0`.
/// The coefficient `8` of the resolvent `8y³ + 8py² + (2p²−8r)y − q² = 0`.
const EIGHT: f64 = 8.0;
/// Число шагов полировки Ньютоном (`MATH.md` §8: 1–2).
/// Number of Newton polishing steps (`MATH.md` §8: 1–2).
const POLISH_STEPS: u32 = 2;

/// Значение полинома и производной по схеме Горнера.
/// Horner evaluation of the polynomial and its derivative.
fn horner_pair(coeffs: &[f64], x: f64) -> (f64, f64) {
    let mut p = 0.0;
    let mut dp = 0.0;
    for &c in coeffs {
        dp = dp * x + p;
        p = p * x + c;
    }
    (p, dp)
}

/// Полировка корня Ньютоном с защитой от нулевой производной.
/// Newton polishing guarded against a zero derivative.
fn polish(coeffs: &[f64], x: f64) -> f64 {
    let mut v = x;
    for _ in 0..POLISH_STEPS {
        if !v.is_finite() {
            break;
        }
        let (p, dp) = horner_pair(coeffs, v);
        if !(dp.abs() > EPS_GUARD) {
            break;
        }
        v -= p / dp;
    }
    v
}

/// Удаляет соседние почти-совпадающие корни (кратные возвращаются один раз).
/// Removes adjacent nearly equal roots (multiple roots are returned once).
fn dedup_close(roots: &mut Roots) {
    let mut out: SmallVec<f64, 4> = SmallVec::new();
    for &x in roots.real.iter() {
        let dup = out
            .last()
            .is_some_and(|&p| (x - p).abs() <= TAU_RELATIVE * (1.0 + x.abs()));
        if !dup {
            out.push(x);
        }
    }
    roots.real = out;
}

/// Добавляет пару `±√t²` при неотрицательном квадрате.
/// Pushes the pair `±√t²` for a non-negative square.
fn push_square_pair(roots: &mut Roots, t2: f64, shift: f64, coeffs: &[f64]) {
    if t2 < 0.0 {
        return;
    }
    let u = libm::sqrt(t2);
    push_finite(roots, polish(coeffs, u + shift));
    if u > 0.0 {
        push_finite(roots, polish(coeffs, -u + shift));
    }
}

/// Квартика `a·x⁴ + b·x³ + c·x² + d·x + e = 0` методом Феррари.
/// The quartic `a·x⁴ + b·x³ + c·x² + d·x + e = 0` by Ferrari's method.
///
/// # Математика / Math
/// `MATH.md` §8: «Квартика: Феррари либо сопровождающая матрица».
/// Сдвиг `x = u − B/4` даёт `u⁴ + p·u² + q·u + r`; резольвента
/// `8y³ + 8p·y² + (2p² − 8r)·y − q² = 0` делает правую часть полным квадратом,
/// после чего решаются две квадратуры устойчивой формулой `MATH.md` §8.
/// `MATH.md` §8: "quartic: Ferrari or the companion matrix". The shift
/// `x = u − B/4` gives `u⁴ + p·u² + q·u + r`; the resolvent
/// `8y³ + 8p·y² + (2p² − 8r)·y − q² = 0` turns the right-hand side into a perfect
/// square, after which two quadratics are solved by the stable formula.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// `|a| ≤ τ_rel·max(|b|,|c|,|d|,|e|)` или `a = 0` → кубика; `q ≈ 0` →
/// биквадратное уравнение; неконечные коэффициенты → пустой набор;
/// кратные корни возвращаются один раз.
/// `|a| ≤ τ_rel·max(...)` or `a = 0` → the cubic; `q ≈ 0` → the biquadratic
/// case; non-finite coefficients → an empty set; multiple roots appear once.
///
/// # Сложность / Complexity
/// O(1), без аллокаций в inline-ёмкости `Roots`, без рекурсии.
/// O(1), allocation-free within the inline capacity of `Roots`, non-recursive.
pub fn quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> Roots {
    let mut roots = Roots::default();
    if !a.is_finite() || !b.is_finite() || !c.is_finite() || !d.is_finite() || !e.is_finite() {
        return roots;
    }
    let scale = b.abs().max(c.abs()).max(d.abs()).max(e.abs());
    if a == 0.0 || a.abs() <= TAU_RELATIVE * scale {
        return cubic(b, c, d, e);
    }

    let coeffs = [a, b, c, d, e];
    let cb = b / a;
    let cc = c / a;
    let cd = d / a;
    let ce = e / a;
    let shift = -cb * FOURTH;
    let b2 = cb * cb;
    let p = cc - THREE * b2 * EIGHTH;
    let q = cd - cb * cc * 0.5 + b2 * cb * EIGHTH;
    let r = ce - cb * cd * FOURTH + b2 * cc * SIXTEENTH - THREE * b2 * b2 / R_DEN;

    let qscale = p.abs().max(r.abs());
    let biquadratic = q == 0.0 || q.abs() <= TAU_RELATIVE * qscale;

    if biquadratic {
        // u⁴ + p·u² + r = 0 → квадратура по u².
        // u⁴ + p·u² + r = 0 → a quadratic in u².
        let sq = quadratic(1.0, p, r);
        for &t2 in sq.real.iter() {
            push_square_pair(&mut roots, t2, shift, &coeffs);
        }
    } else {
        // Резольвента Феррари / Ferrari's resolvent.
        let res = cubic(EIGHT, EIGHT * p, 2.0 * p * p - EIGHT * r, -q * q);
        let mut chosen = None;
        for &y in res.real.iter().rev() {
            let w = libm::sqrt(2.0 * y);
            if y > 0.0 && w > EPS_GUARD {
                chosen = Some((y, w));
                break;
            }
        }
        match chosen {
            Some((y, w)) => {
                let base = p * 0.5 + y;
                let off = q / (2.0 * w);
                let q1 = quadratic(1.0, -w, base + off);
                let q2 = quadratic(1.0, w, base - off);
                for &u in q1.real.iter().chain(q2.real.iter()) {
                    push_finite(&mut roots, polish(&coeffs, u + shift));
                }
            }
            None => {
                // Консервативный откат: биквадратная аппроксимация.
                // Conservative fallback: the biquadratic approximation.
                let sq = quadratic(1.0, p, r);
                for &t2 in sq.real.iter() {
                    push_square_pair(&mut roots, t2, shift, &coeffs);
                }
            }
        }
    }

    sort_ascending(&mut roots);
    dedup_close(&mut roots);
    roots
}

#[cfg(test)]
mod tests {
    use super::quartic;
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
    fn quartic_four_distinct_roots_are_found_and_sorted() {
        // (x−1)(x−2)(x−3)(x−4)
        let coeffs = [1.0, -10.0, 35.0, -50.0, 24.0];
        let r = quartic(coeffs[0], coeffs[1], coeffs[2], coeffs[3], coeffs[4]);
        assert_eq!(r.real.len(), 4);
        for (k, want) in [1.0, 2.0, 3.0, 4.0].iter().enumerate() {
            assert!(close(r.real[k], *want));
        }
    }

    #[test]
    fn quartic_biquadratic_returns_symmetric_roots() {
        // x⁴ − 5x² + 4
        let r = quartic(1.0, 0.0, -5.0, 0.0, 4.0);
        assert_eq!(r.real.len(), 4);
        for (k, want) in [-2.0, -1.0, 1.0, 2.0].iter().enumerate() {
            assert!(close(r.real[k], *want));
        }
    }

    #[test]
    fn quartic_without_real_roots_is_empty() {
        let r = quartic(1.0, 0.0, 0.0, 0.0, 1.0);
        assert!(r.real.is_empty());
    }

    #[test]
    fn quartic_double_roots_are_returned_once() {
        // (x−1)²(x+1)² = x⁴ − 2x² + 1
        let r = quartic(1.0, 0.0, -2.0, 0.0, 1.0);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], -1.0));
        assert!(close(r.real[1], 1.0));
    }

    #[test]
    fn quartic_quadruple_root_is_returned_once() {
        // (x−2)⁴ = x⁴ − 8x³ + 24x² − 32x + 16
        let r = quartic(1.0, -8.0, 24.0, -32.0, 16.0);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 2.0));
    }

    #[test]
    fn quartic_two_real_two_complex_roots() {
        // x⁴ − 1
        let r = quartic(1.0, 0.0, 0.0, 0.0, -1.0);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], -1.0));
        assert!(close(r.real[1], 1.0));
    }

    #[test]
    fn quartic_zero_leading_falls_back_to_cubic() {
        let r = quartic(0.0, 1.0, -6.0, 11.0, -6.0);
        assert_eq!(r.real.len(), 3);
        assert!(close(r.real[0], 1.0));
        assert!(close(r.real[2], 3.0));
    }

    #[test]
    fn quartic_tiny_leading_uses_cubic_branch() {
        let r = quartic(1.0e-20, 1.0, -6.0, 11.0, -6.0);
        assert_eq!(r.real.len(), 3);
        assert!(close(r.real[0], 1.0));
    }

    #[test]
    fn quartic_roots_satisfy_polynomial() {
        let coeffs = [1.0, -10.0, 35.0, -50.0, 24.0];
        let r = quartic(coeffs[0], coeffs[1], coeffs[2], coeffs[3], coeffs[4]);
        assert!(!r.real.is_empty());
        for &x in r.real.iter() {
            let scale = 24.0 + 50.0 * x.abs() + 35.0 * x * x + 10.0 * x * x * x.abs();
            assert!(resid(&coeffs, x).abs() <= TAU_RESIDUAL * (1.0 + scale));
        }
    }

    #[test]
    fn quartic_non_finite_input_is_empty() {
        assert!(quartic(f64::NAN, 1.0, 1.0, 1.0, 1.0).real.is_empty());
        assert!(quartic(1.0, 1.0, 1.0, f64::INFINITY, 1.0).real.is_empty());
    }
}
