// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/polynomial/companion.rs
// Назначение: корни полинома через собственные значения сопровождающей матрицы.
// Purpose   : polynomial roots via the eigenvalues of the companion matrix.
//
// Математика: MATH.md §8 (прочее: корни через собственные значения сопровождающей
//             матрицы; полировка Ньютоном), §9 (QR со сдвигом, дефляция),
//             §20 (EPS_GUARD, TAU_RELATIVE, DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc, libm.

use crate::matrix::dense::DenseMat;
use crate::polynomial::cubic::cubic;
use crate::polynomial::quadratic::{push_finite, quadratic, sort_ascending, Roots};
use crate::polynomial::quartic::quartic;
use alloc::vec::Vec;
use ogcs_core::{Error, Result, SmallVec, EPS_GUARD, TAU_RELATIVE};

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT = 64) — inline-ёмкость буферов.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT = 64) — inline buffer capacity.
const DENSE_LIMIT: usize = 64;

/// Относительный порог дефляции поддиагонали (машинная точность).
/// Relative subdiagonal deflation threshold (machine precision).
const DEFLATE_REL: f64 = f64::EPSILON;

/// Лимит QR-итераций на одно собственное значение; гарантирует завершение.
/// Для комплексных пар вещественный сдвиг Уилкинсона сходится медленнее.
/// QR iteration limit per eigenvalue; guarantees termination. For complex pairs
/// the real Wilkinson shift converges more slowly.
const COMPANION_MAX_ITERS: u32 = 200;

/// Период исключительного сдвига при застое (стандартная эвристика QR).
/// Exceptional-shift period on stagnation (a standard QR heuristic).
const EXCEPTIONAL_EVERY: u32 = 10;

/// Число шагов полировки Ньютоном (`MATH.md` §8: 1–2).
/// Number of Newton polishing steps (`MATH.md` §8: 1–2).
const POLISH_STEPS: u32 = 2;

/// Полировка корня Ньютоном: значение и производная одним проходом Горнера.
/// Newton polishing: value and derivative in a single Horner pass.
fn polish(coeffs: &[f64], x: f64) -> f64 {
    let mut v = x;
    for _ in 0..POLISH_STEPS {
        if !v.is_finite() {
            break;
        }
        let mut p = 0.0;
        let mut dp = 0.0;
        for &c in coeffs {
            dp = dp * v + p;
            p = p * v + c;
        }
        if !(dp.abs() > EPS_GUARD) {
            break;
        }
        v -= p / dp;
    }
    v
}

/// Удаляет соседние почти-совпадающие корни. / Removes adjacent nearly equal roots.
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

/// Строит сопровождающую матрицу монического полинома (верхняя форма Хессенберга).
/// Builds the companion matrix of a monic polynomial (upper Hessenberg form).
fn companion(monic: &[f64]) -> DenseMat {
    let n = monic.len().saturating_sub(1);
    let mut h = DenseMat::new(n, n);
    for i in 1..n {
        h.set(i, i.saturating_sub(1), 1.0);
    }
    for i in 0..n {
        // Коэффициент при x^i — monic[n − i]. / The coefficient of x^i is monic[n − i].
        let c = monic.get(n.saturating_sub(i)).copied().unwrap_or(0.0);
        h.set(i, n.saturating_sub(1), -c);
    }
    h
}

/// Один QR-шаг со сдвигом на активном блоке `[lo, hi)` вращениями Гивенса.
/// One shifted QR step on the active block `[lo, hi)` using Givens rotations.
fn qr_step(h: &mut DenseMat, lo: usize, hi: usize, iters: u32) {
    let n = h.cols();
    let m = hi.saturating_sub(1);
    let a11 = h.get(m.saturating_sub(1), m.saturating_sub(1));
    let a12 = h.get(m.saturating_sub(1), m);
    let a21 = h.get(m, m.saturating_sub(1));
    let a22 = h.get(m, m);
    let tr = a11 + a22;
    let det = a11 * a22 - a12 * a21;
    let disc = tr * tr - 4.0 * det;
    let mut mu = if disc >= 0.0 {
        // Сдвиг Уилкинсона: собственное значение ближе к a22.
        // Wilkinson shift: the eigenvalue closer to a22.
        let sq = libm::sqrt(disc);
        let l1 = (tr + sq) * 0.5;
        let l2 = (tr - sq) * 0.5;
        if (l1 - a22).abs() <= (l2 - a22).abs() {
            l1
        } else {
            l2
        }
    } else {
        // Комплексная пара: действительная часть. / A complex pair: the real part.
        tr * 0.5
    };
    if iters > 0 && iters % EXCEPTIONAL_EVERY == 0 {
        mu = a21.abs() + h.get(m.saturating_sub(1), m.saturating_sub(2)).abs();
    }

    for i in lo..hi {
        let v = h.get(i, i) - mu;
        h.set(i, i, v);
    }
    let mut cs: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut ss: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    for k in lo..(hi.saturating_sub(1)) {
        let x = h.get(k, k);
        let y = h.get(k.saturating_add(1), k);
        let r = libm::hypot(x, y);
        let (c, s) = if r > EPS_GUARD {
            (x / r, -y / r)
        } else {
            (1.0, 0.0)
        };
        for j in k..n {
            let a = h.get(k, j);
            let b = h.get(k.saturating_add(1), j);
            h.set(k, j, c * a - s * b);
            h.set(k.saturating_add(1), j, s * a + c * b);
        }
        cs.push(c);
        ss.push(s);
    }
    for k in lo..(hi.saturating_sub(1)) {
        let idx = k.saturating_sub(lo);
        let c = cs.get(idx).copied().unwrap_or(1.0);
        let s = ss.get(idx).copied().unwrap_or(0.0);
        let rows = k.saturating_add(2).min(hi);
        for i in 0..rows {
            let a = h.get(i, k);
            let b = h.get(i, k.saturating_add(1));
            h.set(i, k, c * a - s * b);
            h.set(i, k.saturating_add(1), s * a + c * b);
        }
    }
    for i in lo..hi {
        let v = h.get(i, i) + mu;
        h.set(i, i, v);
    }
}

/// Действительные корни полинома со старшей степенью первой.
/// Real roots of a polynomial given highest degree first.
///
/// # Математика / Math
/// `MATH.md` §8: «Прочее: корни через собственные значения сопровождающей
/// матрицы». Степени 1–4 делегируются устойчивым замкнутым формам
/// (`quadratic`, `cubic`, `quartic`); при степени ≥ 5 сопровождающая матрица
/// уже верхняя хессенбергова, и её собственные значения находятся QR со
/// сдвигом Уилкинсона и дефляцией; блоки 2×2 решаются квадратурой, комплексные
/// пары действительных корней не дают. Корни полируются Ньютоном (1–2 шага).
/// `MATH.md` §8: "other: roots via the eigenvalues of the companion matrix".
/// Degrees 1–4 are delegated to the stable closed forms; for degree ≥ 5 the
/// companion matrix is already upper Hessenberg and its eigenvalues are found
/// by shifted QR with deflation; 2×2 blocks are solved by the quadratic
/// formula, complex pairs contribute no real roots. Roots are Newton-polished.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// O(n³) на QR-итерацию, итеративно, без рекурсии; лимит итераций на корень.
/// При степени > 4 список корней выходит за inline-ёмкость `Roots` (аллокация).
/// O(n³) per QR iteration, iterative, non-recursive; a per-root iteration cap.
/// For degree > 4 the root list exceeds the inline capacity of `Roots`.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой список, неконечные коэффициенты или нулевой полином;
/// `Numerical` — QR не сошёлся за отведённый лимит итераций.
/// `InvalidModel` — an empty list, non-finite coefficients or the zero
/// polynomial; `Numerical` — QR failed to converge within the iteration cap.
pub fn companion_roots(coeffs: &[f64]) -> Result<Roots> {
    if coeffs.is_empty() {
        return Err(Error::InvalidModel("companion: empty coefficient list"));
    }
    for &c in coeffs {
        if !c.is_finite() {
            return Err(Error::InvalidModel("companion: non-finite coefficient"));
        }
    }

    // Обрезка нулевых хвостовых коэффициентов: корень 0.
    // Trim trailing zeros: a root at 0.
    let mut end = coeffs.len();
    let mut zero_root = false;
    while end > 0 {
        let c = coeffs.get(end.saturating_sub(1)).copied().unwrap_or(0.0);
        if c != 0.0 {
            break;
        }
        end = end.saturating_sub(1);
        zero_root = true;
    }
    // Обрезка нулевых старших коэффициентов. / Trim leading zeros.
    let mut start = 0usize;
    while start < end {
        let c = coeffs.get(start).copied().unwrap_or(0.0);
        if c != 0.0 {
            break;
        }
        start = start.saturating_add(1);
    }
    if start >= end {
        return Err(Error::InvalidModel("companion: zero polynomial"));
    }
    let Some(cs) = coeffs.get(start..end) else {
        return Err(Error::InvalidModel("companion: invalid coefficient range"));
    };
    let lead = cs.first().copied().unwrap_or(1.0);
    let degree = cs.len().saturating_sub(1);

    let mut roots = Roots::default();
    match degree {
        0 => {}
        1 => {
            let c1 = cs.get(1).copied().unwrap_or(0.0);
            if lead.abs() > EPS_GUARD {
                push_finite(&mut roots, -c1 / lead);
            }
        }
        2 => {
            roots = quadratic(
                lead,
                cs.get(1).copied().unwrap_or(0.0),
                cs.get(2).copied().unwrap_or(0.0),
            );
        }
        3 => {
            roots = cubic(
                lead,
                cs.get(1).copied().unwrap_or(0.0),
                cs.get(2).copied().unwrap_or(0.0),
                cs.get(3).copied().unwrap_or(0.0),
            );
        }
        4 => {
            roots = quartic(
                lead,
                cs.get(1).copied().unwrap_or(0.0),
                cs.get(2).copied().unwrap_or(0.0),
                cs.get(3).copied().unwrap_or(0.0),
                cs.get(4).copied().unwrap_or(0.0),
            );
        }
        _ => {
            let mut monic = Vec::with_capacity(cs.len());
            for &c in cs {
                monic.push(c / lead);
            }
            let mut h = companion(&monic);
            let n = h.rows();
            let mut hi = n;
            let mut iters: u32 = 0;
            while hi > 1 {
                // Поиск начала активного блока по пренебрежимой поддиагонали.
                // Find the active block start at a negligible subdiagonal.
                let mut lo = hi.saturating_sub(1);
                while lo > 0 {
                    let sub = h.get(lo, lo.saturating_sub(1)).abs();
                    let s = h.get(lo.saturating_sub(1), lo.saturating_sub(1)).abs()
                        + h.get(lo, lo).abs();
                    if sub <= DEFLATE_REL * s {
                        h.set(lo, lo.saturating_sub(1), 0.0);
                        break;
                    }
                    lo = lo.saturating_sub(1);
                }
                let size = hi.saturating_sub(lo);
                if size == 1 {
                    let x = h.get(hi.saturating_sub(1), hi.saturating_sub(1));
                    push_finite(&mut roots, polish(&monic, x));
                    hi = hi.saturating_sub(1);
                    iters = 0;
                    continue;
                }
                if size == 2 {
                    let a11 = h.get(lo, lo);
                    let a12 = h.get(lo, lo.saturating_add(1));
                    let a21 = h.get(lo.saturating_add(1), lo);
                    let a22 = h.get(lo.saturating_add(1), lo.saturating_add(1));
                    let q = quadratic(1.0, -(a11 + a22), a11 * a22 - a12 * a21);
                    for &x in q.real.iter() {
                        push_finite(&mut roots, polish(&monic, x));
                    }
                    hi = lo;
                    iters = 0;
                    continue;
                }
                if iters >= COMPANION_MAX_ITERS {
                    return Err(Error::Numerical {
                        block: 0,
                        reason: "companion: QR did not converge",
                    });
                }
                qr_step(&mut h, lo, hi, iters);
                iters = iters.saturating_add(1);
            }
            if hi == 1 {
                push_finite(&mut roots, polish(&monic, h.get(0, 0)));
            }
        }
    }

    if zero_root {
        push_finite(&mut roots, 0.0);
    }
    sort_ascending(&mut roots);
    dedup_close(&mut roots);
    Ok(roots)
}

#[cfg(test)]
mod tests {
    use super::companion_roots;
    use ogcs_core::{Error, TAU_RESIDUAL};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RESIDUAL * (1.0 + b.abs())
    }

    fn resid(coeffs: &[f64], x: f64) -> f64 {
        let mut acc = 0.0;
        for &c in coeffs {
            acc = acc * x + c;
        }
        acc
    }

    #[test]
    fn companion_roots_empty_coeffs_returns_invalid_model() {
        assert!(matches!(companion_roots(&[]), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn companion_roots_zero_polynomial_returns_invalid_model() {
        assert!(matches!(
            companion_roots(&[0.0, 0.0, 0.0]),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn companion_roots_non_finite_returns_invalid_model() {
        assert!(matches!(
            companion_roots(&[1.0, f64::NAN]),
            Err(Error::InvalidModel(_))
        ));
        assert!(matches!(
            companion_roots(&[f64::INFINITY, 1.0]),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn companion_roots_constant_has_no_roots() {
        let r = companion_roots(&[5.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert!(r.real.is_empty());
        }
    }

    #[test]
    fn companion_roots_linear_returns_single_root() {
        let r = companion_roots(&[2.0, -4.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 1);
            assert!(close(r.real[0], 2.0));
        }
    }

    #[test]
    fn companion_roots_quadratic_delegates_to_closed_form() {
        let r = companion_roots(&[1.0, -3.0, 2.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 2);
            assert!(close(r.real[0], 1.0));
            assert!(close(r.real[1], 2.0));
        }
    }

    #[test]
    fn companion_roots_cubic_delegates_to_closed_form() {
        let r = companion_roots(&[1.0, -6.0, 11.0, -6.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 3);
            assert!(close(r.real[0], 1.0));
            assert!(close(r.real[2], 3.0));
        }
    }

    #[test]
    fn companion_roots_quartic_delegates_to_closed_form() {
        let r = companion_roots(&[1.0, -10.0, 35.0, -50.0, 24.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 4);
            assert!(close(r.real[0], 1.0));
            assert!(close(r.real[3], 4.0));
        }
    }

    #[test]
    fn companion_roots_degree_five_recovers_known_roots() {
        // (x−1)(x−2)(x−3)(x−4)(x−5)
        let coeffs = [1.0, -15.0, 85.0, -225.0, 274.0, -120.0];
        let r = companion_roots(&coeffs);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 5);
            for (k, want) in [1.0, 2.0, 3.0, 4.0, 5.0].iter().enumerate() {
                assert!(close(r.real[k], *want));
            }
        }
    }

    #[test]
    fn companion_roots_degree_five_with_complex_pair_keeps_real_root() {
        // x⁵ − 1: единственный действительный корень 1.
        // x⁵ − 1: the only real root is 1.
        let coeffs = [1.0, 0.0, 0.0, 0.0, 0.0, -1.0];
        let r = companion_roots(&coeffs);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 1);
            assert!(close(r.real[0], 1.0));
            assert!(resid(&coeffs, r.real[0]).abs() <= TAU_RESIDUAL);
        }
    }

    #[test]
    fn companion_roots_degree_five_with_two_complex_pairs_keeps_real_root() {
        // (x−2)(x²+1)(x²+4) = x⁵ − 2x⁴ + 5x³ − 10x² + 4x − 8.
        let coeffs = [1.0, -2.0, 5.0, -10.0, 4.0, -8.0];
        let r = companion_roots(&coeffs);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 1);
            assert!(close(r.real[0], 2.0));
            assert!(resid(&coeffs, r.real[0]).abs() <= TAU_RESIDUAL);
        }
    }

    #[test]
    fn companion_roots_leading_zeros_are_trimmed() {
        let r = companion_roots(&[0.0, 0.0, 1.0, -3.0, 2.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 2);
            assert!(close(r.real[0], 1.0));
            assert!(close(r.real[1], 2.0));
        }
    }

    #[test]
    fn companion_roots_trailing_zero_gives_zero_root() {
        // x(x² − 3x + 2)
        let r = companion_roots(&[1.0, -3.0, 2.0, 0.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            assert_eq!(r.real.len(), 3);
            assert!(close(r.real[0], 0.0));
            assert!(close(r.real[1], 1.0));
            assert!(close(r.real[2], 2.0));
        }
    }

    #[test]
    fn companion_roots_are_sorted_ascending() {
        let r = companion_roots(&[1.0, -15.0, 85.0, -225.0, 274.0, -120.0]);
        assert!(r.is_ok());
        if let Ok(r) = r {
            for w in r.real.windows(2) {
                assert!(w[0] <= w[1]);
            }
        }
    }
}
