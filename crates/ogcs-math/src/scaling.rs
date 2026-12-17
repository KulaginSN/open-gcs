// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/scaling.rs
// Назначение: эквилибрация плотных матриц множителями — степенями двойки.
// Purpose   : equilibration of dense matrices by power-of-two factors.
//
// Математика: MATH.md §9 (D_r A D_c, нормы строк/столбцов, множители — степени двойки),
//             §12.11 (D_c = 1/‖J[:,j]‖, D_r = 1/‖J[i,:]‖), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc, libm.
//
// Примечание (D-007): разреженная эквилибрация — Csr::scale_rows/scale_cols в ogcs-sparse.
// Note (D-007): sparse equilibration lives in Csr::scale_rows/scale_cols in ogcs-sparse.

use crate::matrix::dense::DenseMat;
use crate::robust::summation::NeumaierSum;
use alloc::vec::Vec;
use ogcs_core::EPS_GUARD;

/// Максимальная экспонента binary64: ограничивает множитель, чтобы не получить ∞.
/// Maximum binary64 exponent: bounds the factor so it never becomes ∞.
const MAX_BIN_EXP: i32 = 1023;

/// Обратная норма, округлённая к степени двойки (умножение точно, без округления).
/// The reciprocal norm rounded to a power of two (multiplication is exact).
///
/// # Математика / Math
/// `MATH.md` §9: «множители — степени двойки (без округления)»; берётся
/// `2^(−ilogb(norm))`, что даёт норму в `[1, 2)` и точное масштабирование.
/// `MATH.md` §9: "factors are powers of two (no rounding)"; `2^(−ilogb(norm))`
/// puts the norm into `[1, 2)` and scales exactly.
fn pow2_scale(norm: f64) -> f64 {
    if !norm.is_finite() || !(norm > EPS_GUARD) {
        return 1.0;
    }
    let e = libm::ilogb(norm).clamp(-MAX_BIN_EXP, MAX_BIN_EXP);
    libm::scalbn(1.0, -e)
}

/// Евклидова норма среза с масштабированием (без переполнения).
/// Scaled Euclidean norm of a slice (overflow-free).
fn scaled_norm(xs: &[f64]) -> f64 {
    let mut scale = 0.0f64;
    for &x in xs {
        let a = x.abs();
        if a > scale {
            scale = a;
        }
    }
    if !(scale > EPS_GUARD) {
        return 0.0;
    }
    let mut acc = NeumaierSum::new();
    for &x in xs {
        let t = x / scale;
        acc.add(t * t);
    }
    scale * libm::sqrt(acc.total())
}

/// Норма столбца `c` с учётом множителей строк `dr` (пустой срез = без масштаба).
/// Norm of column `c` under the row factors `dr` (an empty slice means no scaling).
fn col_norm_scaled(j: &DenseMat, c: usize, dr: &[f64]) -> f64 {
    let rows = j.rows();
    let mut scale = 0.0f64;
    for i in 0..rows {
        let f = dr.get(i).copied().unwrap_or(1.0);
        let v = (f * j.get(i, c)).abs();
        if v > scale {
            scale = v;
        }
    }
    if !(scale > EPS_GUARD) {
        return 0.0;
    }
    let mut acc = NeumaierSum::new();
    for i in 0..rows {
        let f = dr.get(i).copied().unwrap_or(1.0);
        let t = f * j.get(i, c) / scale;
        acc.add(t * t);
    }
    scale * libm::sqrt(acc.total())
}

/// Евклидовы нормы столбцов матрицы. / Euclidean norms of the matrix columns.
///
/// # Математика / Math
/// `MATH.md` §12.11: `D_c = 1/‖J[:,j]‖`; здесь возвращаются сами нормы,
/// обратные множители строит вызывающий (или `equilibrate`).
/// `MATH.md` §12.11: `D_c = 1/‖J[:,j]‖`; the norms themselves are returned, the
/// reciprocal factors are built by the caller (or by `equilibrate`).
///
/// # Единицы / Units
/// Безразмерные внутренние (масштабированные) величины.
/// Dimensionless internal (scaled) quantities.
///
/// # Сложность / Complexity
/// O(rows·cols), без аллокаций кроме результирующего вектора.
/// O(rows·cols), allocation-free apart from the result vector.
///
/// # Вырождения / Degeneracies
/// Нулевой столбец даёт норму `0.0`. / A zero column yields norm `0.0`.
pub fn column_norms(j: &DenseMat) -> Vec<f64> {
    let mut out = Vec::with_capacity(j.cols());
    for c in 0..j.cols() {
        out.push(col_norm_scaled(j, c, &[]));
    }
    out
}

/// Эквилибрация `D_r·A·D_c`: один проход «нормы строк → нормы столбцов».
/// Equilibration `D_r·A·D_c`: a single "row norms → column norms" pass.
///
/// Возвращает `(Dr, Dc)` — множители, а не обратные нормы: они являются
/// степенями двойки, поэтому умножение на них не вносит ошибки округления.
/// Returns `(Dr, Dc)` — the factors, not the reciprocal norms: they are powers
/// of two, so multiplying by them introduces no rounding error.
///
/// # Математика / Math
/// `MATH.md` §9: `D_r A D_c` по нормам строк и столбцов; `MATH.md` §12.11:
/// проверка сходимости выполняется в исходных величинах, не в масштабированных.
/// `MATH.md` §9: `D_r A D_c` from row and column norms; `MATH.md` §12.11:
/// convergence is checked in the original units, not the scaled ones.
///
/// # Единицы / Units
/// Множители безразмерные. / The factors are dimensionless.
///
/// # Сложность / Complexity
/// O(rows·cols), два прохода, итеративно; аллокации — только векторы результата.
/// O(rows·cols), two passes, iterative; allocations are the result vectors only.
///
/// # Вырождения / Degeneracies
/// Нулевая строка или столбец → множитель `1.0` (деление не выполняется).
/// A zero row or column → factor `1.0` (no division is performed).
pub fn equilibrate(j: &DenseMat) -> (Vec<f64>, Vec<f64>) {
    let rows = j.rows();
    let cols = j.cols();
    let mut dr = Vec::with_capacity(rows);
    for i in 0..rows {
        dr.push(pow2_scale(scaled_norm(j.row(i))));
    }
    let mut dc = Vec::with_capacity(cols);
    for c in 0..cols {
        dc.push(pow2_scale(col_norm_scaled(j, c, &dr)));
    }
    (dr, dc)
}

#[cfg(test)]
mod tests {
    use super::{column_norms, equilibrate};
    use crate::matrix::dense::DenseMat;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn diag(a: f64, b: f64) -> DenseMat {
        let mut m = DenseMat::new(2, 2);
        m.set(0, 0, a);
        m.set(1, 1, b);
        m
    }

    fn scaled_row_norm(j: &DenseMat, i: usize, dr: &[f64], dc: &[f64]) -> f64 {
        let mut acc = 0.0;
        for c in 0..j.cols() {
            let v = dr[i] * j.get(i, c) * dc[c];
            acc += v * v;
        }
        libm::sqrt(acc)
    }

    #[test]
    fn column_norms_match_manual_values() {
        let mut m = DenseMat::new(2, 2);
        m.set(0, 0, 3.0);
        m.set(1, 0, 4.0);
        m.set(0, 1, 0.0);
        m.set(1, 1, 2.0);
        let n = column_norms(&m);
        assert_eq!(n.len(), 2);
        assert!(close(n[0], 5.0));
        assert!(close(n[1], 2.0));
    }

    #[test]
    fn column_norms_of_zero_column_is_zero() {
        let m = DenseMat::new(3, 2);
        let n = column_norms(&m);
        assert!(close(n[0], 0.0));
        assert!(close(n[1], 0.0));
    }

    #[test]
    fn column_norms_avoid_overflow() {
        let mut m = DenseMat::new(2, 1);
        m.set(0, 0, 1.0e200);
        m.set(1, 0, 1.0e200);
        let n = column_norms(&m);
        assert!(n[0].is_finite());
    }

    #[test]
    fn equilibrate_dims_match_matrix() {
        let m = DenseMat::new(3, 2);
        let (dr, dc) = equilibrate(&m);
        assert_eq!(dr.len(), 3);
        assert_eq!(dc.len(), 2);
    }

    #[test]
    fn equilibrate_factors_are_powers_of_two() {
        let m = diag(1.0e8, 1.0e-8);
        let (dr, dc) = equilibrate(&m);
        for f in dr.iter().chain(dc.iter()) {
            let e = libm::ilogb(*f);
            let expect = libm::scalbn(1.0, e);
            assert!(close(*f, expect));
        }
    }

    #[test]
    fn equilibrate_of_zero_matrix_gives_unit_factors() {
        let m = DenseMat::new(2, 2);
        let (dr, dc) = equilibrate(&m);
        for f in dr.iter().chain(dc.iter()) {
            assert!(close(*f, 1.0));
        }
    }

    #[test]
    fn equilibrate_reduces_row_norm_spread() {
        let m = diag(1.0e8, 1.0e-8);
        let (dr, dc) = equilibrate(&m);
        let n0 = scaled_row_norm(&m, 0, &dr, &dc);
        let n1 = scaled_row_norm(&m, 1, &dr, &dc);
        let spread = if n0 > n1 { n0 / n1 } else { n1 / n0 };
        assert!(spread < 4.0);
        assert!(n0.is_finite());
        assert!(n1.is_finite());
    }

    #[test]
    fn equilibrate_keeps_well_scaled_matrix_near_unit_norms() {
        let m = diag(1.0, 1.0);
        let (dr, dc) = equilibrate(&m);
        let n0 = scaled_row_norm(&m, 0, &dr, &dc);
        let n1 = scaled_row_norm(&m, 1, &dr, &dc);
        assert!(close(n0, 1.0));
        assert!(close(n1, 1.0));
    }

    #[test]
    fn equilibrate_handles_empty_matrix() {
        let m = DenseMat::new(0, 0);
        let (dr, dc) = equilibrate(&m);
        assert!(dr.is_empty());
        assert!(dc.is_empty());
    }
}
