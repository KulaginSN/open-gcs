// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/nullspace.rs
// Назначение: базис свободных движений — нуль-пространство якобиана.
// Purpose   : the basis of free motions — the nullspace of the Jacobian.
//
// Математика: MATH.md §9 (N = V[:, rank:]), §10 (нуль-пространство через разреженный
//             QR), §12.6 (недоопределённые системы), §20 (TAU_RANK)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::Csr;
use crate::factor::sparse_qr::SparseQr;
use crate::iterative::cg::{dot, norm};
use crate::pattern::Pattern;
use ogcs_core::Result;
use ogcs_math::DenseMat;

/// Порог численной зависимости при ортонормировке, ≈ √ε_machine (`MATH.md` §11).
/// Numerical-dependence threshold during orthonormalization, ≈ √ε_machine (`MATH.md` §11).
const NULLSPACE_DEP_REL: f64 = 1.49e-8;

/// Число проходов реортогонализации (модифицированный Грам–Шмидт).
/// Number of re-orthogonalization passes (modified Gram–Schmidt).
const REORTH_PASSES: usize = 2;

/// Строит базис нуль-пространства якобиана: `out` размера `n × k`, `J·N ≈ 0`.
/// Builds the nullspace basis of the Jacobian: `out` of size `n × k`, `J·N ≈ 0`.
///
/// Возвращает число столбцов `k` (размерность пространства свободных движений).
/// Returns the number of columns `k` (the dimension of the free-motion space).
///
/// # Математика / Math
/// `MATH.md` §9: `N = V[:, rank:]`; `MATH.md` §10: нуль-пространство через
/// разреженный QR с выбором столбцов. Столбцы ортонормируются модифицированным
/// Грамом–Шмидтом с двукратной реортогонализацией; численно зависимые
/// направления отбрасываются, поэтому `k ≤ n − rank`.
/// `MATH.md` §9: `N = V[:, rank:]`; `MATH.md` §10: the nullspace via sparse QR
/// with column pivoting. Columns are orthonormalized by modified Gram–Schmidt
/// with two re-orthogonalization passes; numerically dependent directions are
/// dropped, hence `k ≤ n − rank`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины; столбцы единичной длины.
/// Dimensionless internal quantities; columns have unit length.
///
/// # Сложность / Complexity
/// O(k·nnz) на факторизацию плюс O(k²·n) на ортонормировку; итеративно,
/// без рекурсии. Аллокации — вне горячего цикла (анализ структуры).
/// O(k·nnz) for the factorization plus O(k²·n) for orthonormalization; iterative,
/// non-recursive. Allocations are outside the hot loop (structure analysis).
///
/// # Ошибки / Errors
/// `InvalidModel` — неконечные значения якобиана; `Numerical` — отказ
/// факторизации propagated из `SparseQr`.
/// `InvalidModel` — non-finite Jacobian values; `Numerical` — a factorization
/// failure propagated from `SparseQr`.
///
/// # Вырождения / Degeneracies
/// Полный столбцовый ранг → `k = 0` и пустая матрица; нулевой якобиан →
/// всё пространство (`k = n`).
/// Full column rank yields `k = 0` and an empty matrix; a zero Jacobian yields
/// the whole space (`k = n`).
pub fn nullspace_basis(j: &Csr, tol: f64, out: &mut DenseMat) -> Result<usize> {
    let n = j.cols();
    let mut qr = SparseQr::symbolic(&Pattern::of(j))?;
    qr.factor(j)?;
    let raw = qr.nullspace_columns(tol);

    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(raw.len());
    for v in raw {
        let mut w = v;
        for _ in 0..REORTH_PASSES {
            for b in &basis {
                let d = dot(b, &w);
                for (i, slot) in w.iter_mut().enumerate() {
                    *slot -= d * b.get(i).copied().unwrap_or(0.0);
                }
            }
        }
        let nrm = norm(&w);
        if nrm > NULLSPACE_DEP_REL {
            for slot in w.iter_mut() {
                *slot /= nrm;
            }
            basis.push(w);
        }
    }

    let k = basis.len();
    *out = DenseMat::new(n, k);
    for (c, v) in basis.iter().enumerate() {
        for (r, &value) in v.iter().enumerate().take(n) {
            out.set(r, c, value);
        }
    }
    Ok(k)
}

#[cfg(test)]
mod tests {
    use super::nullspace_basis;
    use crate::triplet::Coo;
    use ogcs_core::{Error, TAU_RANK, TAU_RELATIVE};
    use ogcs_math::DenseMat;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn wide() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (0, 2, 3.0),
            (1, 0, 4.0),
            (1, 1, 5.0),
            (1, 2, 6.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    fn tall() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (1, 0, 3.0),
            (1, 1, 4.0),
            (2, 0, 5.0),
            (2, 1, 6.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    fn deficient() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (0, 2, 3.0),
            (1, 0, 2.0),
            (1, 1, 1.0),
            (1, 2, 3.0),
            (2, 0, 3.0),
            (2, 1, 0.0),
            (2, 2, 3.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    fn zero_square() -> crate::csr::Csr {
        let mut coo = Coo::default();
        coo.push(0, 0, 0.0);
        coo.push(1, 1, 0.0);
        coo.to_csr()
    }

    #[test]
    fn nullspace_basis_of_wide_matrix_is_annihilated() {
        let a = wide();
        let mut out = DenseMat::default();
        let k = nullspace_basis(&a, TAU_RANK, &mut out).unwrap();
        assert_eq!(k, 1);
        assert_eq!(out.rows(), 3);
        assert_eq!(out.cols(), 1);
        let mut n = [0.0; 3];
        for r in 0..3 {
            n[r] = out.get(r, 0);
        }
        let mut y = [0.0; 2];
        a.spmv(&n, &mut y);
        for t in 0..2 {
            assert!(close(y[t], 0.0));
        }
    }

    #[test]
    fn nullspace_basis_columns_have_unit_norm() {
        let a = wide();
        let mut out = DenseMat::default();
        let k = nullspace_basis(&a, TAU_RANK, &mut out).unwrap();
        for c in 0..k {
            let mut s = 0.0;
            for r in 0..out.rows() {
                let v = out.get(r, c);
                s += v * v;
            }
            assert!(close(s, 1.0));
        }
    }

    #[test]
    fn nullspace_basis_of_deficient_matrix_is_annihilated() {
        let a = deficient();
        let mut out = DenseMat::default();
        let k = nullspace_basis(&a, TAU_RANK, &mut out).unwrap();
        assert_eq!(k, 1);
        let mut n = [0.0; 3];
        for r in 0..3 {
            n[r] = out.get(r, 0);
        }
        let mut y = [0.0; 3];
        a.spmv(&n, &mut y);
        for t in 0..3 {
            assert!(close(y[t], 0.0));
        }
    }

    #[test]
    fn nullspace_basis_of_full_column_rank_is_empty() {
        let a = tall();
        let mut out = DenseMat::default();
        let k = nullspace_basis(&a, TAU_RANK, &mut out).unwrap();
        assert_eq!(k, 0);
        assert_eq!(out.cols(), 0);
        assert_eq!(out.rows(), 2);
    }

    #[test]
    fn nullspace_basis_of_zero_jacobian_is_whole_space() {
        let a = zero_square();
        let mut out = DenseMat::default();
        let k = nullspace_basis(&a, TAU_RANK, &mut out).unwrap();
        assert_eq!(k, 2);
        let mut gram = 0.0;
        for r in 0..2 {
            gram += out.get(r, 0) * out.get(r, 1);
        }
        assert!(close(gram, 0.0));
    }

    #[test]
    fn nullspace_basis_of_empty_matrix_is_empty() {
        let a = crate::csr::Csr::default();
        let mut out = DenseMat::default();
        let k = nullspace_basis(&a, TAU_RANK, &mut out).unwrap();
        assert_eq!(k, 0);
        assert_eq!(out.rows(), 0);
    }

    #[test]
    fn nullspace_basis_rejects_non_finite_jacobian() {
        let mut coo = Coo::default();
        coo.push(0, 0, f64::NAN);
        let a = coo.to_csr();
        let mut out = DenseMat::default();
        assert!(matches!(
            nullspace_basis(&a, TAU_RANK, &mut out),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn nullspace_basis_is_deterministic() {
        let a = wide();
        let mut o1 = DenseMat::default();
        let mut o2 = DenseMat::default();
        let k1 = nullspace_basis(&a, TAU_RANK, &mut o1).unwrap();
        let k2 = nullspace_basis(&a, TAU_RANK, &mut o2).unwrap();
        assert_eq!(k1, k2);
        for r in 0..o1.rows() {
            for c in 0..k1 {
                assert_eq!(o1.get(r, c).to_bits(), o2.get(r, c).to_bits());
            }
        }
    }
}
