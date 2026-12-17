// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/scaling.rs
// Назначение: эквилибрация якобиана и невязок, обратное масштабирование шага.
// Purpose   : Jacobian/residual equilibration and step unscaling.
//
// Математика: MATH.md §12.11 (D_r, D_c, J̃ = D_r J D_c, δ̃ = D_c⁻¹δ),
//             §9 (множители — степени двойки), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: Csr::scale_rows/scale_cols предоставлены ogcs-sparse (DECISIONS.md D-007).
// Assumption: Csr::scale_rows/scale_cols are provided by ogcs-sparse (DECISIONS.md D-007).

use ogcs_sparse::Csr;

use crate::problem::{norm_inf, Problem, EPS_GUARD};
use crate::workspace::{assemble, col_norms, row_norms, Workspace};

/// Диагональные масштабные множители строк и столбцов.
/// Diagonal row and column scaling factors.
///
/// # Математика / Math
/// `MATH.md` §12.11: `D_c = 1/‖J[:,j]‖`, `D_r = 1/‖J[i,:]‖`; множители — степени двойки.
/// `MATH.md` §12.11: `D_c = 1/‖J[:,j]‖`, `D_r = 1/‖J[i,:]‖`; the factors are powers of two.
///
/// # Единицы / Units
/// Безразмерные множители. / Dimensionless factors.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scaling {
    /// Множители строк (невязок). / Row (residual) factors.
    pub dr: Vec<f64>,
    /// Множители столбцов (переменных). / Column (variable) factors.
    pub dc: Vec<f64>,
}

/// Округление множителя к степени двойки — без ошибки округления (`MATH.md` §9).
/// Rounding a factor to a power of two — no rounding error (`MATH.md` §9).
fn pow2_factor(norm: f64) -> f64 {
    if !norm.is_finite() || norm <= EPS_GUARD {
        return 1.0;
    }
    let e = -(norm.log2().round());
    if !e.is_finite() || e.abs() > 900.0 {
        return 1.0;
    }
    e.exp2()
}

/// Вычисление масштабирования по якобиану в точке `x`.
/// Computing the scaling from the Jacobian at the point `x`.
///
/// # Математика / Math
/// `MATH.md` §12.11. Проверка сходимости остаётся в исходных величинах.
/// `MATH.md` §12.11. The convergence check stays in unscaled quantities.
///
/// # Единицы / Units
/// Множители безразмерны. / The factors are dimensionless.
///
/// # Ошибки / Errors
/// Ошибок нет: при отказе сборки якобиана возвращается единичное масштабирование.
/// No errors: if the Jacobian assembly fails, the identity scaling is returned.
///
/// # Сложность / Complexity
/// O(nnz) плюс одна сборка якобиана; вызывается вне горячего цикла.
/// O(nnz) plus one Jacobian assembly; called outside the hot loop.
pub fn compute_scaling(p: &dyn Problem, x: &[f64]) -> Scaling {
    let n = p.n_vars();
    let m = p.n_residuals();
    let mut s = Scaling {
        dr: vec![1.0; m],
        dc: vec![1.0; n],
    };
    if x.len() != n || norm_inf(x).is_infinite() {
        return s;
    }
    let mut ws = Workspace::with_capacity(n, m, 0);
    let mut order: Vec<usize> = Vec::new();
    if assemble(p, x, &mut ws, &mut order).is_err() {
        return s;
    }
    let mut rn = vec![0.0; m];
    let mut cn = vec![0.0; n];
    row_norms(&ws.csr, &mut rn);
    col_norms(&ws.csr, &mut cn);
    for (slot, &v) in s.dr.iter_mut().zip(rn.iter()) {
        *slot = pow2_factor(v);
    }
    for (slot, &v) in s.dc.iter_mut().zip(cn.iter()) {
        *slot = pow2_factor(v);
    }
    s
}

impl Scaling {
    /// Масштабирование невязок: `r ← D_r·r`. / Residual scaling: `r ← D_r·r`.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: лишние элементы не изменяются. / No errors: extra elements are untouched.
    pub fn scale_residual(&self, r: &mut [f64]) {
        for (i, v) in r.iter_mut().enumerate() {
            if let Some(&d) = self.dr.get(i) {
                *v *= d;
            }
        }
    }

    /// Масштабирование якобиана: `J ← D_r·J·D_c`. / Jacobian scaling: `J ← D_r·J·D_c`.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: используются операции `ogcs-sparse`. / No errors: ogcs-sparse operations are used.
    pub fn scale_jacobian(&self, j: &mut Csr) {
        j.scale_rows(&self.dr);
        j.scale_cols(&self.dc);
    }

    /// Обратное масштабирование шага: `δ = D_c·δ̃`. / Step unscaling: `δ = D_c·δ̃`.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.11: `δ̃ = D_c⁻¹δ`. / `MATH.md` §12.11: `δ̃ = D_c⁻¹δ`.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn unscale_step(&self, dx: &mut [f64]) {
        for (i, v) in dx.iter_mut().enumerate() {
            if let Some(&d) = self.dc.get(i) {
                *v *= d;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::Fixture;
    use crate::workspace::spmv;

    #[test]
    fn scaling_uses_powers_of_two() {
        let p = Fixture::square();
        let s = compute_scaling(&p, &p.start(1.0));
        assert_eq!(s.dr, vec![0.5, 0.25]);
        assert_eq!(s.dc, vec![0.5, 0.25]);
        for v in s.dr.iter().chain(s.dc.iter()) {
            let e = v.log2();
            assert!((e - e.round()).abs() <= 1.0e-12);
        }
    }

    #[test]
    fn zero_rows_and_columns_get_unit_factors() {
        let p = Fixture::new(2, 2, vec![0.0, 0.0, 0.0, 1.0], vec![0.0, 0.0]);
        let s = compute_scaling(&p, &p.start(0.0));
        assert_eq!(s.dr[0], 1.0);
        assert_eq!(s.dc[0], 1.0);
        assert_eq!(s.dc[1], 1.0);
    }

    #[test]
    fn scale_residual_and_unscale_step_are_inverse() {
        let s = Scaling {
            dr: vec![2.0, 4.0],
            dc: vec![0.5, 0.25],
        };
        let mut r = vec![1.0, 1.0];
        s.scale_residual(&mut r);
        assert_eq!(r, vec![2.0, 4.0]);
        let mut dx = vec![2.0, 4.0];
        s.unscale_step(&mut dx);
        assert_eq!(dx, vec![1.0, 1.0]);
    }

    #[test]
    fn scaled_jacobian_matches_manual_product() {
        let p = Fixture::square();
        let mut ws = p.ws();
        let mut order = Vec::new();
        assemble(&p, &p.start(1.0), &mut ws, &mut order).unwrap();
        let s = compute_scaling(&p, &p.start(1.0));
        s.scale_jacobian(&mut ws.csr);
        let mut y = vec![0.0; 2];
        spmv(&ws.csr, &[1.0, 1.0], &mut y);
        assert!((y[0] - 0.5).abs() <= 1.0e-12);
        assert!((y[1] - 0.1875).abs() <= 1.0e-12);
    }

    #[test]
    fn bad_start_yields_identity_scaling() {
        let p = Fixture::square();
        let s = compute_scaling(&p, &[0.0]);
        assert_eq!(s.dr, vec![1.0, 1.0]);
        assert_eq!(s.dc, vec![1.0, 1.0]);
    }
}
