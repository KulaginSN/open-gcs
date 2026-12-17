// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/decomposition/eigen_sym.rs
// Назначение: симметричная задача на собственные значения циклическим методом Якоби.
// Purpose   : the symmetric eigenproblem by the cyclic Jacobi method.
//
// Математика: MATH.md §9 (симметричные собственные: циклический Якоби, порог на
//             внедиагональ), §15 (Horn: N 4×4), §8 (суммирование), §20 (TAU_RELATIVE)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc, libm.

use crate::matrix::dense::DenseMat;
use crate::robust::summation::NeumaierSum;
use alloc::vec::Vec;
use core::cmp::Ordering;
use ogcs_core::{Error, Result, TAU_RELATIVE};

/// Максимум развёрток циклического Якоби: гарантированное завершение.
/// Maximum cyclic Jacobi sweeps: guaranteed termination.
const JACOBI_MAX_SWEEPS: usize = 60;

/// Относительный порог внедиагонали (машинная точность), не абсолютный допуск.
/// Relative off-diagonal threshold (machine precision), not an absolute tolerance.
const JACOBI_OFF_REL: f64 = f64::EPSILON;

/// Симметричная задача на собственные значения: `A = V·diag(λ)·Vᵀ`.
/// Symmetric eigenproblem: `A = V·diag(λ)·Vᵀ`.
///
/// Возвращает собственные значения **по убыванию** и матрицу собственных
/// векторов **по столбцам** в том же порядке.
/// Returns eigenvalues **in descending order** and the eigenvector matrix
/// **by columns** in the same order.
///
/// # Математика / Math
/// `MATH.md` §9: циклический метод Якоби с порогом на внедиагональ;
/// `MATH.md` §15 (Horn): наибольшему собственному значению матрицы `N` 4×4
/// соответствует кватернион оптимального поворота.
/// `MATH.md` §9: the cyclic Jacobi method with an off-diagonal threshold;
/// `MATH.md` §15 (Horn): the largest eigenvalue of the 4×4 `N` corresponds to
/// the optimal rotation quaternion.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// O(n³·sweeps), итеративно, без рекурсии; для малых плотных блоков.
/// O(n³·sweeps), iterative, non-recursive; for small dense blocks.
///
/// # Ошибки / Errors
/// `InvalidModel` — неквадратная или несимметричная матрица (сверх `TAU_RELATIVE`).
/// `InvalidModel` — a non-square or non-symmetric matrix (beyond `TAU_RELATIVE`).
pub fn jacobi_eigen(a: &DenseMat) -> Result<(Vec<f64>, DenseMat)> {
    let n = a.rows();
    if n != a.cols() {
        return Err(Error::InvalidModel("eigen: matrix must be square"));
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let x = a.get(i, j);
            let y = a.get(j, i);
            let scale = x.abs().max(y.abs());
            if !((x - y).abs() <= TAU_RELATIVE * (1.0 + scale)) {
                return Err(Error::InvalidModel("eigen: matrix is not symmetric"));
            }
        }
    }
    if n == 0 {
        return Ok((Vec::new(), DenseMat::new(0, 0)));
    }

    let mut d = DenseMat::from_data(n, n, a.data().to_vec());
    let mut v = DenseMat::identity(n);

    for _ in 0..JACOBI_MAX_SWEEPS {
        let mut off = NeumaierSum::new();
        let mut dgn = NeumaierSum::new();
        for i in 0..n {
            let dii = d.get(i, i);
            dgn.add(dii * dii);
            for j in (i + 1)..n {
                let x = d.get(i, j);
                off.add(x * x);
            }
        }
        let offn = libm::sqrt(off.total());
        let dn = libm::sqrt(dgn.total());
        if !(offn > JACOBI_OFF_REL * dn) {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = d.get(p, q);
                let app = d.get(p, p);
                let aqq = d.get(q, q);
                let thr = JACOBI_OFF_REL * libm::sqrt(app.abs() * aqq.abs());
                if !(apq.abs() > thr) {
                    continue;
                }
                // Делитель 2·apq ≠ 0 по условию ветки.
                // The divisor 2·apq is non-zero by the branch condition.
                let theta = (aqq - app) / (2.0 * apq);
                let sign = if theta >= 0.0 { 1.0 } else { -1.0 };
                let t = sign / (theta.abs() + libm::hypot(1.0, theta));
                if t == 0.0 {
                    continue;
                }
                let c = 1.0 / libm::hypot(1.0, t);
                let s = c * t;
                let h = t * apq;
                d.set(p, p, app - h);
                d.set(q, q, aqq + h);
                d.set(p, q, 0.0);
                d.set(q, p, 0.0);
                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let akp = d.get(k, p);
                    let akq = d.get(k, q);
                    let np = c * akp - s * akq;
                    let nq = s * akp + c * akq;
                    d.set(k, p, np);
                    d.set(p, k, np);
                    d.set(k, q, nq);
                    d.set(q, k, nq);
                }
                for k in 0..n {
                    let vkp = v.get(k, p);
                    let vkq = v.get(k, q);
                    v.set(k, p, c * vkp - s * vkq);
                    v.set(k, q, s * vkp + c * vkq);
                }
            }
        }
    }

    let mut values = Vec::with_capacity(n);
    for i in 0..n {
        values.push(d.get(i, i));
    }
    let mut order = Vec::with_capacity(n);
    for i in 0..n {
        order.push(i);
    }
    // Сортировка вставками по убыванию, при равенстве — по индексу (детерминизм).
    // Insertion sort descending, ties by index (determinism).
    for i in 1..n {
        let key = match order.get(i) {
            Some(&k) => k,
            None => continue,
        };
        let ks = values.get(key).copied().unwrap_or(0.0);
        let mut j = i;
        while j > 0 {
            let prev = match order.get(j - 1) {
                Some(&p) => p,
                None => break,
            };
            let ps = values.get(prev).copied().unwrap_or(0.0);
            let after = match ps.total_cmp(&ks) {
                Ordering::Less => true,
                Ordering::Greater => false,
                Ordering::Equal => prev > key,
            };
            if !after {
                break;
            }
            if let Some(slot) = order.get_mut(j) {
                *slot = prev;
            }
            j -= 1;
        }
        if let Some(slot) = order.get_mut(j) {
            *slot = key;
        }
    }

    let mut sorted = Vec::with_capacity(n);
    let mut vecs = DenseMat::new(n, n);
    for (j, &orig) in order.iter().enumerate().take(n) {
        sorted.push(values.get(orig).copied().unwrap_or(0.0));
        for i in 0..n {
            vecs.set(i, j, v.get(i, orig));
        }
    }
    Ok((sorted, vecs))
}

#[cfg(test)]
mod tests {
    use super::jacobi_eigen;
    use crate::matrix::dense::DenseMat;
    use ogcs_core::{Error, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn from_rows(rows: usize, cols: usize, vals: &[f64]) -> DenseMat {
        let mut a = DenseMat::new(rows, cols);
        for (k, v) in vals.iter().enumerate() {
            a.set(k / cols, k % cols, *v);
        }
        a
    }

    fn mat_mul(a: &DenseMat, b: &DenseMat) -> DenseMat {
        let m = a.rows();
        let k = a.cols();
        let n = b.cols();
        let mut out = DenseMat::new(m, n);
        for i in 0..m {
            for j in 0..n {
                let mut s = 0.0;
                for t in 0..k {
                    s += a.get(i, t) * b.get(t, j);
                }
                out.set(i, j, s);
            }
        }
        out
    }

    #[test]
    fn jacobi_eigen_non_square_returns_invalid_model() {
        let a = DenseMat::new(2, 3);
        assert!(matches!(jacobi_eigen(&a), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn jacobi_eigen_non_symmetric_returns_invalid_model() {
        let a = from_rows(2, 2, &[1.0, 2.0, 0.0, 1.0]);
        assert!(matches!(jacobi_eigen(&a), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn jacobi_eigen_two_by_two_has_known_spectrum() {
        let a = from_rows(2, 2, &[2.0, 1.0, 1.0, 2.0]);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((vals, vecs)) = r {
            assert!(close(vals[0], 3.0));
            assert!(close(vals[1], 1.0));
            let mut n0 = 0.0;
            for i in 0..2 {
                n0 += vecs.get(i, 0) * vecs.get(i, 0);
            }
            assert!(close(n0, 1.0));
        }
    }

    #[test]
    fn jacobi_eigen_diagonal_returns_sorted_diagonal() {
        let a = from_rows(3, 3, &[1.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 3.0]);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((vals, _)) = r {
            assert!(close(vals[0], 5.0));
            assert!(close(vals[1], 3.0));
            assert!(close(vals[2], 1.0));
        }
    }

    #[test]
    fn jacobi_eigen_reconstructs_a() {
        let a = from_rows(3, 3, &[4.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 4.0]);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((vals, vecs)) = r {
            let n = a.rows();
            let mut vl = DenseMat::new(n, n);
            for i in 0..n {
                for j in 0..n {
                    vl.set(i, j, vecs.get(i, j) * vals[j]);
                }
            }
            let mut vt = DenseMat::new(n, n);
            for i in 0..n {
                for j in 0..n {
                    vt.set(i, j, vecs.get(j, i));
                }
            }
            let back = mat_mul(&vl, &vt);
            for i in 0..n {
                for j in 0..n {
                    assert!(close(back.get(i, j), a.get(i, j)));
                }
            }
        }
    }

    #[test]
    fn jacobi_eigen_vectors_are_orthonormal() {
        let a = from_rows(3, 3, &[4.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 4.0]);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((_, vecs)) = r {
            for i in 0..3 {
                for j in 0..3 {
                    let mut s = 0.0;
                    for t in 0..3 {
                        s += vecs.get(t, i) * vecs.get(t, j);
                    }
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!(close(s, want));
                }
            }
        }
    }

    #[test]
    fn jacobi_eigen_identity_returns_ones() {
        let a = DenseMat::identity(4);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((vals, _)) = r {
            for v in vals {
                assert!(close(v, 1.0));
            }
        }
    }

    #[test]
    fn jacobi_eigen_empty_matrix_is_ok() {
        let a = DenseMat::new(0, 0);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((vals, vecs)) = r {
            assert!(vals.is_empty());
            assert_eq!(vecs.rows(), 0);
        }
    }

    #[test]
    fn jacobi_eigen_single_element_returns_itself() {
        let a = from_rows(1, 1, &[-2.5]);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((vals, vecs)) = r {
            assert!(close(vals[0], -2.5));
            assert!(close(vecs.get(0, 0), 1.0));
        }
    }

    #[test]
    fn jacobi_eigen_ill_conditioned_matrix_reconstructs() {
        let a = from_rows(3, 3, &[1.0e8, 1.0, 0.0, 1.0, 1.0, 1.0e-8, 0.0, 1.0e-8, 1.0]);
        let r = jacobi_eigen(&a);
        assert!(r.is_ok());
        if let Ok((vals, vecs)) = r {
            let n = 3;
            let mut vl = DenseMat::new(n, n);
            for i in 0..n {
                for j in 0..n {
                    vl.set(i, j, vecs.get(i, j) * vals[j]);
                }
            }
            let mut vt = DenseMat::new(n, n);
            for i in 0..n {
                for j in 0..n {
                    vt.set(i, j, vecs.get(j, i));
                }
            }
            let back = mat_mul(&vl, &vt);
            for i in 0..n {
                for j in 0..n {
                    let want = a.get(i, j);
                    assert!((back.get(i, j) - want).abs() <= TAU_RELATIVE * (1.0 + want.abs()));
                }
            }
        }
    }
}
