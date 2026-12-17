// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/decomposition/lu.rs
// Назначение: LU-разложение с частичным выбором ведущего, решение и определитель.
// Purpose   : LU factorisation with partial pivoting, solve and determinant.
//
// Математика: MATH.md §9 (LU: PA = LU, частичный выбор ведущего), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc.

use crate::matrix::dense::DenseMat;
use alloc::vec::Vec;
use ogcs_core::{Error, Result, EPS_GUARD};

/// LU-разложение квадратной матрицы: `PA = LU`.
/// LU factorisation of a square matrix: `PA = LU`.
///
/// `lu` хранит `L` (единичная диагональ, не хранится) под диагональю и `U`
/// на диагонали и выше; `piv[k]` — строка, с которой менялась строка `k`
/// на шаге `k` (соглашение LAPACK `ipiv`).
/// `lu` stores `L` (unit diagonal, not stored) below the diagonal and `U` on
/// and above it; `piv[k]` is the row swapped with row `k` at step `k`
/// (the LAPACK `ipiv` convention).
///
/// # Математика / Math
/// `MATH.md` §9: частичный выбор ведущего, прямая и обратная подстановка.
/// Ранг этим методом не определяется — для ранга RRQR/SVD (`MATH.md` §9–§10).
/// `MATH.md` §9: partial pivoting, forward and back substitution. Rank is never
/// determined here — use RRQR/SVD (`MATH.md` §9–§10).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// `factor` — O(n³), `solve` — O(n²), `det` — O(n); итеративно, без рекурсии.
/// Аллокации — один раз на факторизацию (сигнатура возвращает владеющий результат).
/// `factor` — O(n³), `solve` — O(n²), `det` — O(n); iterative, non-recursive.
/// Allocations happen once per factorisation (the signature returns an owned value).
///
/// # Ошибки / Errors
/// `InvalidModel` — неквадратная матрица или несовпадение размеров;
/// `Numerical` — ведущий элемент не превышает `EPS_GUARD`.
/// `InvalidModel` — non-square matrix or size mismatch;
/// `Numerical` — a pivot does not exceed `EPS_GUARD`.
pub struct Lu {
    /// Совмещённые множители L и U. / The combined L and U factors.
    lu: DenseMat,
    /// Перестановки строк (LAPACK ipiv). / Row swaps (LAPACK ipiv).
    piv: Vec<usize>,
}

impl Lu {
    /// Разлагает квадратную матрицу с частичным выбором ведущего.
    /// Factorises a square matrix with partial pivoting.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `rows != cols`; `Numerical` — вырожденный ведущий элемент.
    /// `InvalidModel` — `rows != cols`; `Numerical` — a degenerate pivot.
    pub fn factor(a: &DenseMat) -> Result<Self> {
        let n = a.rows();
        if n != a.cols() {
            return Err(Error::InvalidModel("LU requires a square matrix"));
        }
        let mut lu = DenseMat::from_data(n, n, a.data().to_vec());
        let mut piv = Vec::with_capacity(n);
        for k in 0..n {
            piv.push(k);
        }
        for k in 0..n {
            // Выбор ведущего по модулю в столбце k.
            // Pivot selection by magnitude in column k.
            let mut pr = k;
            let mut best = -1.0;
            for r in k..n {
                let v = lu.get(r, k).abs();
                if v > best {
                    best = v;
                    pr = r;
                }
            }
            if !(best > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "LU: singular pivot",
                });
            }
            if pr != k {
                for c in 0..n {
                    let x = lu.get(k, c);
                    let y = lu.get(pr, c);
                    lu.set(k, c, y);
                    lu.set(pr, c, x);
                }
            }
            if let Some(slot) = piv.get_mut(k) {
                *slot = pr;
            }
            let pivot = lu.get(k, k);
            for r in (k + 1)..n {
                let f = lu.get(r, k) / pivot;
                lu.set(r, k, f);
                for c in (k + 1)..n {
                    let v = lu.get(r, c) - f * lu.get(k, c);
                    lu.set(r, c, v);
                }
            }
        }
        Ok(Self { lu, piv })
    }

    /// Решает `A·x = b` на месте: перестановки, прямой ход `L`, обратный ход `U`.
    /// Solves `A·x = b` in place: swaps, forward `L` substitution, back `U` substitution.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `b.len() != n`; `Numerical` — нулевой диагональный элемент `U`.
    /// `InvalidModel` — `b.len() != n`; `Numerical` — a zero diagonal entry of `U`.
    pub fn solve(&self, b: &mut [f64]) -> Result<()> {
        let n = self.lu.rows();
        if b.len() != n {
            return Err(Error::InvalidModel("LU solve: dimension mismatch"));
        }
        // Перестановки строк в порядке шагов.
        // Row swaps in step order.
        for k in 0..n {
            let p = self.piv.get(k).copied().unwrap_or(k);
            if p != k && p < n {
                b.swap(k, p);
            }
        }
        // Прямой ход: L с единичной диагональю.
        // Forward substitution: L has a unit diagonal.
        for i in 0..n {
            let mut s = b[i];
            for j in 0..i {
                s -= self.lu.get(i, j) * b[j];
            }
            b[i] = s;
        }
        // Обратный ход: U.
        // Back substitution: U.
        for i in (0..n).rev() {
            let d = self.lu.get(i, i);
            if !(d.abs() > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "LU: zero diagonal",
                });
            }
            let mut s = b[i];
            for j in (i + 1)..n {
                s -= self.lu.get(i, j) * b[j];
            }
            b[i] = s / d;
        }
        Ok(())
    }

    /// Определитель: знак перестановок на произведение диагонали `U`.
    /// Determinant: the permutation sign times the product of the `U` diagonal.
    pub fn det(&self) -> f64 {
        let n = self.lu.rows();
        let mut d = 1.0;
        for i in 0..n {
            d *= self.lu.get(i, i);
        }
        let mut sign = 1.0;
        for (k, &p) in self.piv.iter().enumerate() {
            if p != k {
                sign = -sign;
            }
        }
        sign * d
    }
}

#[cfg(test)]
mod tests {
    use super::Lu;
    use crate::matrix::dense::DenseMat;
    use ogcs_core::{Error, TAU_RELATIVE, TAU_RESIDUAL};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> DenseMat {
        // A = [[2, 1, 0], [1, 3, 1], [0, 1, 4]]
        let mut a = DenseMat::new(3, 3);
        let vals = [2.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 4.0];
        for (k, v) in vals.iter().enumerate() {
            a.set(k / 3, k % 3, *v);
        }
        a
    }

    fn hilbert(n: usize) -> DenseMat {
        let mut a = DenseMat::new(n, n);
        for i in 0..n {
            for j in 0..n {
                let d = (i + j + 1) as f64;
                a.set(i, j, 1.0 / d);
            }
        }
        a
    }

    #[test]
    fn lu_factor_non_square_returns_invalid_model() {
        let a = DenseMat::new(2, 3);
        assert!(matches!(Lu::factor(&a), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn lu_factor_empty_matrix_is_ok() {
        let a = DenseMat::new(0, 0);
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(close(f.det(), 1.0));
            let mut b: [f64; 0] = [];
            assert!(f.solve(&mut b).is_ok());
        }
    }

    #[test]
    fn lu_solve_reconstructs_right_hand_side() {
        let a = sample();
        let x_true = [1.0, -2.0, 0.5];
        let mut b = [0.0; 3];
        a.mul_vec(&x_true, &mut b);
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            for k in 0..3 {
                assert!(close(b[k], x_true[k]));
            }
        }
    }

    #[test]
    fn lu_solve_with_zero_first_pivot_swaps_rows() {
        let mut a = DenseMat::new(2, 2);
        a.set(0, 0, 0.0);
        a.set(0, 1, 2.0);
        a.set(1, 0, 1.0);
        a.set(1, 1, 1.0);
        let mut b = [4.0, 3.0];
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            assert!(close(b[0], 1.0));
            assert!(close(b[1], 2.0));
        }
    }

    #[test]
    fn lu_factor_singular_returns_numerical() {
        let mut a = DenseMat::new(2, 2);
        a.set(0, 0, 1.0);
        a.set(0, 1, 2.0);
        a.set(1, 0, 2.0);
        a.set(1, 1, 4.0);
        assert!(matches!(Lu::factor(&a), Err(Error::Numerical { .. })));
    }

    #[test]
    fn lu_solve_dimension_mismatch_returns_invalid_model() {
        let a = sample();
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut b = [0.0; 2];
            assert!(matches!(f.solve(&mut b), Err(Error::InvalidModel(_))));
        }
    }

    #[test]
    fn lu_det_matches_known_value() {
        let a = sample();
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            // det = 2*(3*4−1) − 1*(1*4−0) = 22 − 4 = 18
            assert!(close(f.det(), 18.0));
        }
    }

    #[test]
    fn lu_det_of_row_swap_changes_sign() {
        let mut a = DenseMat::identity(3);
        let row0 = a.row(0).to_vec();
        let row1 = a.row(1).to_vec();
        for c in 0..3 {
            a.set(0, c, row1[c]);
            a.set(1, c, row0[c]);
        }
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(close(f.det(), -1.0));
        }
    }

    #[test]
    fn lu_solve_identity_returns_rhs() {
        let a = DenseMat::identity(4);
        let mut b = [1.0, -2.0, 3.0, 4.0];
        let expected = b;
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            assert_eq!(b, expected);
        }
    }

    #[test]
    fn lu_solve_ill_conditioned_hilbert_keeps_small_residual() {
        // Плохо обусловленная матрица: проверяем невязку, не точные компоненты.
        // Ill-conditioned matrix: check the residual, not the exact components.
        let n = 4;
        let a = hilbert(n);
        let x_true = [1.0, 1.0, 1.0, 1.0];
        let mut b = [0.0; 4];
        a.mul_vec(&x_true, &mut b);
        let rhs = b;
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            let mut back = [0.0; 4];
            a.mul_vec(&b, &mut back);
            for k in 0..n {
                let resid = back[k] - rhs[k];
                assert!(resid.abs() <= TAU_RESIDUAL * (1.0 + rhs[k].abs()));
            }
        }
    }

    #[test]
    fn lu_solve_scaled_diagonal_stays_finite() {
        let mut a = DenseMat::new(2, 2);
        a.set(0, 0, 1.0e-12);
        a.set(1, 1, 1.0e12);
        let mut b = [1.0e-12, 1.0e12];
        let f = Lu::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            assert!(close(b[0], 1.0));
            assert!(close(b[1], 1.0));
        }
    }
}
