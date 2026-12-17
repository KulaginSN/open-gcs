// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/rank.rs
// Назначение: численный ранг и оценка обусловленности по разреженному QR.
// Purpose   : numerical rank and condition estimate from the sparse QR.
//
// Математика: MATH.md §9 (ранг = #{σᵢ > τ_rank·σ₁}; κ = σ₁/σₙ; оценка через
//             |R₁₁|/|Rₙₙ| для QR), §10 (численный ранг — через разреженный QR),
//             §20 (TAU_RANK, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::factor::sparse_qr::SparseQr;
use ogcs_core::{EPS_GUARD, TAU_RANK};

/// Численный ранг по разреженному QR: `#{|R_kk| > tol·|R₁₁|}`.
/// Numerical rank from the sparse QR: `#{|R_kk| > tol·|R₁₁|}`.
///
/// # Математика / Math
/// `MATH.md` §9–§10: ранг определяется только RRQR/SVD, никогда по LU.
/// Порог относителен ведущему элементу; некорректный `tol` заменяется
/// на `TAU_RANK` внутри `SparseQr::rank`.
/// `MATH.md` §9–§10: rank is determined by RRQR/SVD only, never by LU. The
/// threshold is relative to the leading entry; an invalid `tol` is replaced by
/// `TAU_RANK` inside `SparseQr::rank`.
///
/// # Единицы / Units
/// `tol` безразмерный относительный; результат — счётчик.
/// `tol` is dimensionless relative; the result is a counter.
///
/// # Сложность / Complexity
/// O(числа диагональных элементов), без аллокаций.
/// O(number of diagonal entries), allocation-free.
///
/// # Вырождения / Degeneracies
/// Нулевая матрица или отсутствие факторизации → 0.
/// A zero matrix or a missing factorization yields 0.
pub fn numerical_rank(qr: &SparseQr, tol: f64) -> usize {
    qr.rank(tol)
}

/// Оценка обусловленности `κ ≈ |R₁₁|/|Rₙₙ|`.
/// Condition estimate `κ ≈ |R₁₁|/|Rₙₙ|`.
///
/// # Математика / Math
/// `MATH.md` §9: `κ = σ₁/σₙ`, оценка через `|R₁₁|/|Rₙₙ|` для QR.
/// Вырожденный хвост диагонали даёт бесконечность.
/// `MATH.md` §9: `κ = σ₁/σₙ`, estimated by `|R₁₁|/|Rₙₙ|` for QR. A degenerate
/// tail of the diagonal yields infinity.
///
/// # Единицы / Units
/// Безразмерная величина. / A dimensionless quantity.
///
/// # Сложность / Complexity
/// O(1), без аллокаций. / O(1), allocation-free.
///
/// # Вырождения / Degeneracies
/// Пустая задача (нет столбцов) → `1.0`; нулевая матрица или вырожденный
/// хвост → `f64::INFINITY`.
/// An empty problem (no columns) yields `1.0`; a zero matrix or a degenerate
/// tail yields `f64::INFINITY`.
pub fn condition_estimate(qr: &SparseQr) -> f64 {
    let d = qr.diag_values();
    if d.is_empty() {
        return if qr.ncols() == 0 { 1.0 } else { f64::INFINITY };
    }
    let r11 = d.first().copied().unwrap_or(0.0).abs();
    let rnn = d.last().copied().unwrap_or(0.0).abs();
    if !r11.is_finite() || !(r11 > EPS_GUARD) {
        return f64::INFINITY;
    }
    // Хвост диагонали ниже порога ранга трактуется как вырожденный.
    // A diagonal tail below the rank threshold is treated as degenerate.
    if !rnn.is_finite() || !(rnn > TAU_RANK * r11) {
        return f64::INFINITY;
    }
    r11 / rnn
}

#[cfg(test)]
mod tests {
    use super::{condition_estimate, numerical_rank};
    use crate::factor::sparse_qr::SparseQr;
    use crate::pattern::Pattern;
    use crate::triplet::Coo;
    use ogcs_core::{TAU_RANK, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn diag(a: f64, b: f64) -> crate::csr::Csr {
        let mut coo = Coo::default();
        coo.push(0, 0, a);
        coo.push(1, 1, b);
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

    fn factored(a: &crate::csr::Csr) -> SparseQr {
        let mut q = SparseQr::symbolic(&Pattern::of(a)).unwrap();
        q.factor(a).unwrap();
        q
    }

    #[test]
    fn numerical_rank_of_full_rank_matrix_is_column_count() {
        let q = factored(&tall());
        assert_eq!(numerical_rank(&q, TAU_RANK), 2);
    }

    #[test]
    fn numerical_rank_of_degenerate_matrix_is_deficient() {
        let q = factored(&deficient());
        assert_eq!(numerical_rank(&q, TAU_RANK), 2);
    }

    #[test]
    fn numerical_rank_of_zero_matrix_is_zero() {
        let q = factored(&diag(0.0, 0.0));
        assert_eq!(numerical_rank(&q, TAU_RANK), 0);
    }

    #[test]
    fn numerical_rank_with_invalid_tol_falls_back_to_default() {
        let q = factored(&tall());
        assert_eq!(numerical_rank(&q, 0.0), numerical_rank(&q, TAU_RANK));
        assert_eq!(numerical_rank(&q, f64::NAN), numerical_rank(&q, TAU_RANK));
    }

    #[test]
    fn numerical_rank_is_monotone_in_tol() {
        let q = factored(&diag(1.0, 1.0e-8));
        let loose = numerical_rank(&q, 1.0e-4);
        let tight = numerical_rank(&q, TAU_RANK);
        assert!(loose <= tight);
    }

    #[test]
    fn condition_estimate_of_diagonal_matches_ratio() {
        let q = factored(&diag(1.0, 1.0e-8));
        let k = condition_estimate(&q);
        assert!(close(k, 1.0e8));
    }

    #[test]
    fn condition_estimate_of_identity_is_one() {
        let q = factored(&diag(1.0, 1.0));
        assert!(close(condition_estimate(&q), 1.0));
    }

    #[test]
    fn condition_estimate_of_zero_matrix_is_infinite() {
        let q = factored(&diag(0.0, 0.0));
        assert!(condition_estimate(&q).is_infinite());
    }

    #[test]
    fn condition_estimate_of_deficient_matrix_is_infinite() {
        let q = factored(&deficient());
        assert!(condition_estimate(&q).is_infinite());
    }

    #[test]
    fn condition_estimate_treats_tail_below_rank_threshold_as_infinite() {
        let q = factored(&diag(1.0, TAU_RANK));
        assert!(condition_estimate(&q).is_infinite());
    }

    #[test]
    fn condition_estimate_of_empty_problem_is_one() {
        let q = factored(&crate::csr::Csr::default());
        assert!(close(condition_estimate(&q), 1.0));
    }

    #[test]
    fn rank_without_factorization_is_zero() {
        let q = SparseQr::symbolic(&Pattern::of(&tall())).unwrap();
        assert_eq!(numerical_rank(&q, TAU_RANK), 0);
    }
}
