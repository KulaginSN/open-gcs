// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-autodiff (уровень 1)
// Файл   : src/fd_check.rs
// Назначение: сверка аналитического якобиана центральными конечными разностями.
// Purpose   : verification of an analytic Jacobian by central finite differences.
//
// Математика: MATH.md §11 (центральная разность h = ∛ε·max(1,|xᵢ|);
//             |J_fd − J_an| ≤ τ_fd·(1 + |J_an|)), §20 (FD_H_REL, FD_TOL_REL, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-sparse.

use ogcs_core::{Result, EPS_GUARD};
use ogcs_sparse::Csr;

/// Относительный шаг центральной разности (`MATH.md` §20: FD_H_REL = ∛ε).
/// Relative step of the central difference (`MATH.md` §20: FD_H_REL = ∛ε).
const FD_H_REL: f64 = 6.06e-6;

/// Допуск сверки якобиана (`MATH.md` §20: FD_TOL_REL).
/// Jacobian verification tolerance (`MATH.md` §20: FD_TOL_REL).
const FD_TOL_REL: f64 = 1.0e-5;

/// Модель невязок для сверки производных.
/// Residual model for derivative verification.
///
/// Реализуется верхними уровнями (`Problem` → `ResidualModel`).
/// Implemented by upper levels (`Problem` → `ResidualModel`).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Реализация возвращает типизированную ошибку при некорректном входе.
/// An implementation returns a typed error on invalid input.
pub trait ResidualModel {
    /// Число переменных. / Number of variables.
    fn n_vars(&self) -> usize;
    /// Число невязок. / Number of residuals.
    fn n_residuals(&self) -> usize;
    /// Вычисляет невязки. / Evaluates the residuals.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — некорректный вход; `Numerical` — отказ вычисления.
    /// `InvalidModel` — invalid input; `Numerical` — evaluation failure.
    fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()>;
}

/// Отчёт сверки якобиана. / Jacobian verification report.
///
/// # Математика / Math
/// `MATH.md` §11: `max_rel_err = max |J_fd − J_an| / (1 + |J_an|)`,
/// `ok = max_rel_err ≤ τ_fd`.
/// `MATH.md` §11: the same formulas in English notation.
///
/// # Единицы / Units
/// Ошибки безразмерные; `worst` — индексы (строка, столбец).
/// Errors are dimensionless; `worst` holds (row, column) indices.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JacobianReport {
    /// Максимальная абсолютная ошибка. / Maximum absolute error.
    pub max_abs_err: f64,
    /// Максимальная относительная ошибка. / Maximum relative error.
    pub max_rel_err: f64,
    /// Худшая позиция `(строка, столбец)`. / Worst position `(row, column)`.
    pub worst: (usize, usize),
    /// Сверка пройдена. / The check passed.
    pub ok: bool,
}

/// Отказ сверки: бесконечные ошибки. / A failed check: infinite errors.
fn failed(worst: (usize, usize)) -> JacobianReport {
    JacobianReport {
        max_abs_err: f64::INFINITY,
        max_rel_err: f64::INFINITY,
        worst,
        ok: false,
    }
}

/// Значение `J[r][c]` бинарным поиском по строке CSR.
/// Value `J[r][c]` by binary search in the CSR row.
fn csr_value(j: &Csr, r: usize, c: usize) -> f64 {
    let s = j.row_ptr.get(r).copied().unwrap_or(0) as usize;
    let e = j.row_ptr.get(r.saturating_add(1)).copied().unwrap_or(0) as usize;
    let e = e.min(j.col_idx.len());
    let Some(cols) = j.col_idx.get(s..e) else {
        return 0.0;
    };
    let key = u32::try_from(c).unwrap_or(u32::MAX);
    match cols.binary_search(&key) {
        Ok(k) => j.vals.get(s.saturating_add(k)).copied().unwrap_or(0.0),
        Err(_) => 0.0,
    }
}

/// Сверяет аналитический якобиан центральными конечными разностями.
/// Verifies an analytic Jacobian by central finite differences.
///
/// # Математика / Math
/// `MATH.md` §11: `h = FD_H_REL·max(1, |xᵢ|)`,
/// `J[:,i] ≈ (F(x+h eᵢ) − F(x−h eᵢ))/(2h)`, ошибка `O(h²)`;
/// критерий `|J_fd − J_an| ≤ τ_fd·(1 + |J_an|)`.
/// `MATH.md` §11: the same formulas; the criterion uses `τ_fd = FD_TOL_REL`.
///
/// # Сложность / Complexity
/// O(n_vars) пар оцениваний модели по O(n_residuals) каждая; итеративно,
/// буферы выделяются до цикла.
/// O(n_vars) pairs of model evaluations, each O(n_residuals); iterative, buffers
/// are allocated before the loop.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// `h ≤ 0` или неконечный → шаг `FD_H_REL`; несовпадение размеров, ошибка модели
/// или неконечные значения → `ok = false` с бесконечными ошибками.
/// A non-positive or non-finite `h` falls back to `FD_H_REL`; a size mismatch, a
/// model error or non-finite values yield `ok = false` with infinite errors.
pub fn check_jacobian(m: &dyn ResidualModel, x: &[f64], j: &Csr, h: f64) -> JacobianReport {
    let n = m.n_vars();
    let nr = m.n_residuals();
    if x.len() != n || j.rows() != nr {
        return failed((0, 0));
    }
    let step = if h.is_finite() && h > 0.0 {
        h
    } else {
        FD_H_REL
    };

    let mut xp = vec![0.0f64; n];
    let mut xm = vec![0.0f64; n];
    let mut rp = vec![0.0f64; nr];
    let mut rm = vec![0.0f64; nr];
    let mut report = JacobianReport {
        max_abs_err: 0.0,
        max_rel_err: 0.0,
        worst: (0, 0),
        ok: true,
    };

    for i in 0..n {
        let xi = x.get(i).copied().unwrap_or(0.0).abs();
        let scale = if xi > 1.0 { xi } else { 1.0 };
        let hi = step * scale;
        if !(hi > EPS_GUARD) {
            continue;
        }
        xp.copy_from_slice(x);
        xm.copy_from_slice(x);
        if let Some(slot) = xp.get_mut(i) {
            *slot += hi;
        }
        if let Some(slot) = xm.get_mut(i) {
            *slot -= hi;
        }
        if m.residuals(&xp, &mut rp).is_err() {
            return failed((0, i));
        }
        if m.residuals(&xm, &mut rm).is_err() {
            return failed((0, i));
        }
        for r in 0..nr {
            let a = rp.get(r).copied().unwrap_or(0.0);
            let b = rm.get(r).copied().unwrap_or(0.0);
            let fd = (a - b) / (2.0 * hi);
            let an = csr_value(j, r, i);
            if !fd.is_finite() || !an.is_finite() {
                return failed((r, i));
            }
            let abs = (fd - an).abs();
            let rel = abs / (1.0 + an.abs());
            if abs > report.max_abs_err {
                report.max_abs_err = abs;
            }
            if rel > report.max_rel_err {
                report.max_rel_err = rel;
                report.worst = (r, i);
            }
        }
    }
    report.ok = report.max_rel_err <= FD_TOL_REL;
    report
}

#[cfg(test)]
mod tests {
    use super::{check_jacobian, JacobianReport, ResidualModel};
    use ogcs_core::{Error, Result};
    use ogcs_sparse::Coo;

    struct QuadModel {
        fail: bool,
    }

    impl ResidualModel for QuadModel {
        fn n_vars(&self) -> usize {
            2
        }

        fn n_residuals(&self) -> usize {
            2
        }

        fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()> {
            if self.fail {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "model failure",
                });
            }
            let a = x.first().copied().unwrap_or(0.0);
            let b = x.get(1).copied().unwrap_or(0.0);
            if let Some(slot) = r.get_mut(0) {
                *slot = a * a;
            }
            if let Some(slot) = r.get_mut(1) {
                *slot = a * b;
            }
            Ok(())
        }
    }

    fn correct_jacobian(x: &[f64]) -> ogcs_sparse::Csr {
        // J = [[2x₀, 0], [x₁, x₀]]
        let mut coo = Coo::default();
        coo.push(0, 0, 2.0 * x[0]);
        coo.push(1, 0, x[1]);
        coo.push(1, 1, x[0]);
        coo.to_csr()
    }

    #[test]
    fn check_jacobian_accepts_correct_derivatives() {
        let m = QuadModel { fail: false };
        let x = [3.0, 4.0];
        let j = correct_jacobian(&x);
        let rep = check_jacobian(&m, &x, &j, 0.0);
        assert!(rep.ok);
        assert!(rep.max_rel_err <= 1.0e-5);
    }

    #[test]
    fn check_jacobian_detects_corrupted_derivative() {
        let m = QuadModel { fail: false };
        let x = [3.0, 4.0];
        let mut coo = Coo::default();
        coo.push(0, 0, 3.0 * x[0]);
        coo.push(1, 0, x[1]);
        coo.push(1, 1, x[0]);
        let j = coo.to_csr();
        let rep = check_jacobian(&m, &x, &j, 0.0);
        assert!(!rep.ok);
        assert_eq!(rep.worst, (0, 0));
    }

    #[test]
    fn check_jacobian_detects_missing_entry() {
        let m = QuadModel { fail: false };
        let x = [3.0, 4.0];
        let mut coo = Coo::default();
        coo.push(0, 0, 2.0 * x[0]);
        coo.push(1, 0, x[1]);
        let j = coo.to_csr();
        let rep = check_jacobian(&m, &x, &j, 0.0);
        assert!(!rep.ok);
        assert_eq!(rep.worst, (1, 1));
    }

    #[test]
    fn check_jacobian_detects_spurious_entry() {
        let m = QuadModel { fail: false };
        let x = [3.0, 4.0];
        let mut coo = Coo::default();
        coo.push(0, 0, 2.0 * x[0]);
        coo.push(0, 1, 5.0);
        coo.push(1, 0, x[1]);
        coo.push(1, 1, x[0]);
        let j = coo.to_csr();
        let rep = check_jacobian(&m, &x, &j, 0.0);
        assert!(!rep.ok);
    }

    #[test]
    fn check_jacobian_uses_custom_step() {
        let m = QuadModel { fail: false };
        let x = [3.0, 4.0];
        let j = correct_jacobian(&x);
        let rep = check_jacobian(&m, &x, &j, 1.0e-5);
        assert!(rep.ok);
    }

    #[test]
    fn check_jacobian_rejects_dimension_mismatch() {
        let m = QuadModel { fail: false };
        let x = [3.0];
        let j = correct_jacobian(&[3.0, 4.0]);
        let rep = check_jacobian(&m, &x, &j, 0.0);
        assert!(!rep.ok);
        assert!(rep.max_rel_err.is_infinite());
    }

    #[test]
    fn check_jacobian_reports_model_error() {
        let m = QuadModel { fail: true };
        let x = [3.0, 4.0];
        let j = correct_jacobian(&x);
        let rep = check_jacobian(&m, &x, &j, 0.0);
        assert!(!rep.ok);
    }

    #[test]
    fn check_jacobian_at_zero_uses_absolute_scale() {
        let m = QuadModel { fail: false };
        let x = [0.0, 0.0];
        let j = correct_jacobian(&x);
        let rep = check_jacobian(&m, &x, &j, 0.0);
        assert!(rep.ok);
    }

    #[test]
    fn jacobian_report_fields_are_assignable() {
        let mut rep = JacobianReport {
            max_abs_err: 0.0,
            max_rel_err: 0.0,
            worst: (0, 0),
            ok: true,
        };
        rep.worst = (1, 2);
        rep.ok = false;
        assert_eq!(rep.worst, (1, 2));
        assert!(!rep.ok);
    }

    #[test]
    fn residual_model_reports_dimensions() {
        let m = QuadModel { fail: false };
        assert_eq!(ResidualModel::n_vars(&m), 2);
        assert_eq!(ResidualModel::n_residuals(&m), 2);
    }
}
