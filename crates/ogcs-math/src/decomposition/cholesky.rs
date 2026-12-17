// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/decomposition/cholesky.rs
// Назначение: разложение Холецкого для SPD и LDLᵀ для симметричных полу-/неопределённых.
// Purpose   : Cholesky factorisation for SPD and LDLᵀ for symmetric semi-/indefinite matrices.
//
// Математика: MATH.md §9 (A = LLᵀ для SPD; при полуопределённости — LDLᵀ),
//             §8 (компенсированное суммирование), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc, libm.

use crate::matrix::dense::DenseMat;
use crate::robust::summation::NeumaierSum;
use alloc::vec::Vec;
use ogcs_core::{Error, Result, EPS_GUARD};

/// Разложение Холецкого `A = L·Lᵀ` для симметричной положительно определённой матрицы.
/// Cholesky factorisation `A = L·Lᵀ` for a symmetric positive definite matrix.
///
/// Используется нижний треугольник входа; верхний игнорируется (матрица
/// предполагается симметричной — это обязанность вызывающего, обычно `JᵀJ`).
/// The lower triangle of the input is used; the upper one is ignored (symmetry
/// is the caller's responsibility, typically `JᵀJ`).
///
/// # Математика / Math
/// `MATH.md` §9: `A = LLᵀ` для SPD; при полуопределённости — `LDLᵀ` (тип `Ldl`)
/// или модификация `A + λD` (последнее — уровень numeric, не здесь).
/// `MATH.md` §9: `A = LLᵀ` for SPD; for semidefinite matrices use `LDLᵀ` (the
/// `Ldl` type) or the `A + λD` modification (the latter lives in numeric).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// `factor` — O(n³), `solve` — O(n²); итеративно, без рекурсии.
/// Аллокации — один раз на факторизацию.
/// `factor` — O(n³), `solve` — O(n²); iterative, non-recursive.
/// Allocations happen once per factorisation.
///
/// # Ошибки / Errors
/// `InvalidModel` — неквадратная матрица или несовпадение размеров;
/// `Numerical` — матрица не положительно определена (диагональ `≤ EPS_GUARD`).
/// `InvalidModel` — non-square matrix or size mismatch;
/// `Numerical` — the matrix is not positive definite (a diagonal `≤ EPS_GUARD`).
pub struct Cholesky {
    /// Нижний треугольный множитель. / The lower triangular factor.
    l: DenseMat,
}

impl Cholesky {
    /// Разлагает SPD-матрицу. / Factorises an SPD matrix.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `rows != cols`; `Numerical` — неположительный ведущий элемент.
    /// `InvalidModel` — `rows != cols`; `Numerical` — a non-positive pivot.
    pub fn factor(a: &DenseMat) -> Result<Self> {
        let n = a.rows();
        if n != a.cols() {
            return Err(Error::InvalidModel("Cholesky requires a square matrix"));
        }
        let mut l = DenseMat::new(n, n);
        for j in 0..n {
            let mut acc = NeumaierSum::new();
            for k in 0..j {
                let v = l.get(j, k);
                acc.add(v * v);
            }
            let diag = a.get(j, j) - acc.total();
            if !(diag > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "Cholesky: not positive definite",
                });
            }
            let ljj = libm::sqrt(diag);
            l.set(j, j, ljj);
            for i in (j + 1)..n {
                let mut acc = NeumaierSum::new();
                for k in 0..j {
                    acc.add(l.get(i, k) * l.get(j, k));
                }
                let v = (a.get(i, j) - acc.total()) / ljj;
                l.set(i, j, v);
            }
        }
        Ok(Self { l })
    }

    /// Решает `A·x = b` на месте: прямой ход `L`, обратный ход `Lᵀ`.
    /// Solves `A·x = b` in place: forward `L` substitution, back `Lᵀ` substitution.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `b.len() != n`; `Numerical` — нулевой диагональный элемент.
    /// `InvalidModel` — `b.len() != n`; `Numerical` — a zero diagonal entry.
    pub fn solve(&self, b: &mut [f64]) -> Result<()> {
        let n = self.l.rows();
        if b.len() != n {
            return Err(Error::InvalidModel("Cholesky solve: dimension mismatch"));
        }
        // Прямой ход: L·y = b. / Forward: L·y = b.
        for i in 0..n {
            let d = self.l.get(i, i);
            if !(d.abs() > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "Cholesky: zero diagonal",
                });
            }
            let mut s = b[i];
            for j in 0..i {
                s -= self.l.get(i, j) * b[j];
            }
            b[i] = s / d;
        }
        // Обратный ход: Lᵀ·x = y. / Back: Lᵀ·x = y.
        for i in (0..n).rev() {
            let d = self.l.get(i, i);
            let mut s = b[i];
            for j in (i + 1)..n {
                s -= self.l.get(j, i) * b[j];
            }
            b[i] = s / d;
        }
        Ok(())
    }
}

/// Разложение `A = L·D·Lᵀ` для симметричных матриц, включая неопределённые.
/// `A = L·D·Lᵀ` factorisation for symmetric matrices, including indefinite ones.
///
/// Состав полей контрактом не задан (`/* ... */`) и принят минимально
/// работоспособным по D-018: единичный нижний треугольный `L` и диагональ `D`.
/// The field layout is not fixed by the contract (`/* ... */`) and is taken
/// minimal-workable per D-018: a unit lower triangular `L` and a diagonal `D`.
///
/// # Математика / Math
/// `MATH.md` §9: альтернатива Холецкому при полуопределённости; знак `D`
/// сохраняется, поэтому неопределённость не приводит к отказу.
/// `MATH.md` §9: the alternative to Cholesky for semidefinite matrices; the sign
/// of `D` is preserved, so indefiniteness does not cause a failure.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// `factor` — O(n³), `solve` — O(n²); итеративно, без рекурсии.
/// `factor` — O(n³), `solve` — O(n²); iterative, non-recursive.
///
/// # Ошибки / Errors
/// `InvalidModel` — неквадратная матрица или несовпадение размеров;
/// `Numerical` — нулевой ведущий элемент `D` (без выбора ведущего).
/// `InvalidModel` — non-square matrix or size mismatch;
/// `Numerical` — a zero pivot in `D` (no pivoting is performed).
pub struct Ldl {
    /// Единичный нижний треугольный множитель. / The unit lower triangular factor.
    l: DenseMat,
    /// Диагональ D. / The diagonal D.
    d: Vec<f64>,
}

impl Ldl {
    /// Разлагает симметричную матрицу без выбора ведущего.
    /// Factorises a symmetric matrix without pivoting.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `rows != cols`; `Numerical` — `|D_j| ≤ EPS_GUARD`.
    /// `InvalidModel` — `rows != cols`; `Numerical` — `|D_j| ≤ EPS_GUARD`.
    pub fn factor(a: &DenseMat) -> Result<Self> {
        let n = a.rows();
        if n != a.cols() {
            return Err(Error::InvalidModel("LDL requires a square matrix"));
        }
        let mut l = DenseMat::new(n, n);
        let mut d = Vec::with_capacity(n);
        for j in 0..n {
            let mut acc = NeumaierSum::new();
            for k in 0..j {
                let ljk = l.get(j, k);
                let dk = d.get(k).copied().unwrap_or(0.0);
                acc.add(ljk * ljk * dk);
            }
            let dj = a.get(j, j) - acc.total();
            if !(dj.abs() > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "LDL: zero pivot",
                });
            }
            d.push(dj);
            l.set(j, j, 1.0);
            for i in (j + 1)..n {
                let mut acc = NeumaierSum::new();
                for k in 0..j {
                    let dk = d.get(k).copied().unwrap_or(0.0);
                    acc.add(l.get(i, k) * dk * l.get(j, k));
                }
                let v = (a.get(i, j) - acc.total()) / dj;
                l.set(i, j, v);
            }
        }
        Ok(Self { l, d })
    }

    /// Решает `A·x = b` на месте: `L·y = b`, `y ← y/D`, `Lᵀ·x = y`.
    /// Solves `A·x = b` in place: `L·y = b`, `y ← y/D`, `Lᵀ·x = y`.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `b.len() != n`; `Numerical` — нулевой элемент `D`.
    /// `InvalidModel` — `b.len() != n`; `Numerical` — a zero entry of `D`.
    pub fn solve(&self, b: &mut [f64]) -> Result<()> {
        let n = self.l.rows();
        if b.len() != n {
            return Err(Error::InvalidModel("LDL solve: dimension mismatch"));
        }
        for i in 0..n {
            let mut s = b[i];
            for j in 0..i {
                s -= self.l.get(i, j) * b[j];
            }
            b[i] = s;
        }
        for (i, slot) in b.iter_mut().enumerate().take(n) {
            let d = self.d.get(i).copied().unwrap_or(0.0);
            if !(d.abs() > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "LDL: zero diagonal",
                });
            }
            *slot /= d;
        }
        for i in (0..n).rev() {
            let mut s = b[i];
            for j in (i + 1)..n {
                s -= self.l.get(j, i) * b[j];
            }
            b[i] = s;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{Cholesky, Ldl};
    use crate::matrix::dense::DenseMat;
    use ogcs_core::{Error, TAU_RELATIVE, TAU_RESIDUAL};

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

    fn spd() -> DenseMat {
        from_rows(3, 3, &[4.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 4.0])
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
    fn cholesky_factor_non_square_returns_invalid_model() {
        let a = DenseMat::new(2, 3);
        assert!(matches!(Cholesky::factor(&a), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn cholesky_solve_reconstructs_right_hand_side() {
        let a = spd();
        let x_true = [1.0, -2.0, 0.5];
        let mut b = [0.0; 3];
        a.mul_vec(&x_true, &mut b);
        let f = Cholesky::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            for k in 0..3 {
                assert!(close(b[k], x_true[k]));
            }
        }
    }

    #[test]
    fn cholesky_l_reconstructs_a() {
        let a = spd();
        let f = Cholesky::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            for i in 0..3 {
                for j in 0..3 {
                    let mut s = 0.0;
                    for k in 0..3 {
                        s += f.l.get(i, k) * f.l.get(j, k);
                    }
                    assert!(close(s, a.get(i, j)));
                }
            }
        }
    }

    #[test]
    fn cholesky_factor_indefinite_returns_numerical() {
        let a = from_rows(2, 2, &[1.0, 2.0, 2.0, 1.0]);
        assert!(matches!(Cholesky::factor(&a), Err(Error::Numerical { .. })));
    }

    #[test]
    fn cholesky_factor_zero_matrix_returns_numerical() {
        let a = DenseMat::new(2, 2);
        assert!(matches!(Cholesky::factor(&a), Err(Error::Numerical { .. })));
    }

    #[test]
    fn cholesky_solve_dimension_mismatch_returns_invalid_model() {
        let f = Cholesky::factor(&spd());
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut b = [0.0; 2];
            assert!(matches!(f.solve(&mut b), Err(Error::InvalidModel(_))));
        }
    }

    #[test]
    fn cholesky_empty_matrix_is_ok() {
        let a = DenseMat::new(0, 0);
        let f = Cholesky::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut b: [f64; 0] = [];
            assert!(f.solve(&mut b).is_ok());
        }
    }

    #[test]
    fn cholesky_scaled_diagonal_stays_finite() {
        let mut a = DenseMat::new(2, 2);
        a.set(0, 0, 1.0e-12);
        a.set(1, 1, 1.0e12);
        let mut b = [1.0e-12, 1.0e12];
        let f = Cholesky::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            assert!(close(b[0], 1.0));
            assert!(close(b[1], 1.0));
        }
    }

    #[test]
    fn cholesky_ill_conditioned_hilbert_keeps_small_residual() {
        let n = 4;
        let a = hilbert(n);
        let x_true = [1.0, 1.0, 1.0, 1.0];
        let mut b = [0.0; 4];
        a.mul_vec(&x_true, &mut b);
        let rhs = b;
        let f = Cholesky::factor(&a);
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
    fn ldl_factor_reconstructs_a() {
        let a = spd();
        let f = Ldl::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            for i in 0..3 {
                for j in 0..3 {
                    let mut s = 0.0;
                    for k in 0..3 {
                        let dk = f.d[k];
                        s += f.l.get(i, k) * dk * f.l.get(j, k);
                    }
                    assert!(close(s, a.get(i, j)));
                }
            }
        }
    }

    #[test]
    fn ldl_solve_reconstructs_right_hand_side() {
        let a = spd();
        let x_true = [0.5, 1.5, -2.0];
        let mut b = [0.0; 3];
        a.mul_vec(&x_true, &mut b);
        let f = Ldl::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.solve(&mut b).is_ok());
            for k in 0..3 {
                assert!(close(b[k], x_true[k]));
            }
        }
    }

    #[test]
    fn ldl_factor_indefinite_is_allowed() {
        let a = from_rows(2, 2, &[1.0, 2.0, 2.0, 1.0]);
        let f = Ldl::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.d[0] > 0.0);
            assert!(f.d[1] < 0.0);
            let mut b = [5.0, 7.0];
            let expected = [5.0, 7.0];
            assert!(f.solve(&mut b).is_ok());
            let mut back = [0.0; 2];
            a.mul_vec(&b, &mut back);
            for k in 0..2 {
                assert!(close(back[k], expected[k]));
            }
        }
    }

    #[test]
    fn ldl_zero_pivot_returns_numerical() {
        let a = from_rows(2, 2, &[0.0, 1.0, 1.0, 1.0]);
        assert!(matches!(Ldl::factor(&a), Err(Error::Numerical { .. })));
    }

    #[test]
    fn ldl_factor_non_square_returns_invalid_model() {
        let a = DenseMat::new(3, 2);
        assert!(matches!(Ldl::factor(&a), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn ldl_solve_dimension_mismatch_returns_invalid_model() {
        let f = Ldl::factor(&spd());
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut b = [0.0; 4];
            assert!(matches!(f.solve(&mut b), Err(Error::InvalidModel(_))));
        }
    }
}
