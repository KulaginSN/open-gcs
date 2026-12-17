// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/redundancy.rs
// Назначение: избыточные, но совместные ограничения по зависимым строкам якобиана.
// Purpose   : redundant but consistent constraints from dependent Jacobian rows.
//
// Математика: MATH.md §9 (ранг и зависимые строки), §13 (структурный анализ не видит
//             численных совпадений), §3 (масштаб невязок)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение:contract не передаёт кратности невязок, поэтому строки якобиана
// отображаются на `sub.eqs` равномерно (1:1 либо равными блоками). При неделимом
// отношении возвращается типизированная ошибка вместо угадывания.
// Assumption: the contract does not provide residual multiplicities, so Jacobian
// rows are mapped onto `sub.eqs` uniformly (1:1 or equal blocks). A non-divisible
// ratio yields a typed error instead of guessing.

use ogcs_core::{ConstraintId, Error, Result};
use ogcs_decompose::Subsystem;
use ogcs_sparse::Csr;

use crate::rank::{block_rank, csr_view};

/// Найти избыточные ограничения блока. / Find redundant constraints of a block.
///
/// # Математика / Math
/// `MATH.md` §9: строки с `|R_kk| ≤ τ_rank·|R₁₁|` линейно зависимы; ограничение
/// избыточно, если все его строки зависимы (удаление не снижает ранг).
/// `MATH.md` §9: rows with `|R_kk| ≤ τ_rank·|R₁₁|` are linearly dependent; a
/// constraint is redundant if all its rows are dependent (removal keeps the rank).
///
/// # Единицы / Units
/// `tol` — относительный порог ранга. / `tol` is the relative rank threshold.
///
/// # Ошибки / Errors
/// `InvalidModel` — некорректный якобиан или неизвестное соответствие строк.
/// `InvalidModel` — malformed Jacobian or unknown row mapping.
pub fn find_redundant(sub: &Subsystem, j: &Csr, tol: f64) -> Result<Vec<ConstraintId>> {
    if sub.eqs.is_empty() {
        return Ok(Vec::new());
    }
    let view = csr_view(j)?;
    let per = rows_per_eq(view.n_rows, sub.eqs.len())?;
    let info = block_rank(j, None, tol)?;
    let mut dependent = vec![false; view.n_rows];
    for &r in &info.dependent_rows {
        if let Some(slot) = dependent.get_mut(r as usize) {
            *slot = true;
        }
    }
    let mut out: Vec<ConstraintId> = Vec::new();
    for (i, &cid) in sub.eqs.iter().enumerate() {
        let start = i.saturating_mul(per);
        let end = start.saturating_add(per);
        if end > dependent.len() {
            return Err(Error::InvalidModel("analysis: row span exceeds Jacobian"));
        }
        let mut all = true;
        for &d in dependent.iter().take(end).skip(start) {
            if !d {
                all = false;
                break;
            }
        }
        if all {
            out.push(cid);
        }
    }
    Ok(out)
}

/// Число строк на ограничение. / Number of rows per constraint.
///
/// # Ошибки / Errors
/// `InvalidModel` — отношение строк к ограничениям не целое.
/// `InvalidModel` — the rows-to-constraints ratio is not integral.
fn rows_per_eq(n_rows: usize, n_eqs: usize) -> Result<usize> {
    if n_eqs == 0 {
        return Err(Error::InvalidModel("analysis: empty constraint list"));
    }
    if n_rows == 0 {
        return Err(Error::InvalidModel("analysis: empty Jacobian"));
    }
    if n_rows % n_eqs != 0 {
        return Err(Error::InvalidModel(
            "analysis: residual multiplicities are required for row mapping",
        ));
    }
    Ok(n_rows / n_eqs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_mapping_accepts_equal_blocks() {
        assert_eq!(rows_per_eq(6, 3).unwrap(), 2);
        assert_eq!(rows_per_eq(3, 3).unwrap(), 1);
    }

    #[test]
    fn non_divisible_mapping_is_rejected() {
        assert!(rows_per_eq(5, 2).is_err());
        assert!(rows_per_eq(0, 2).is_err());
        assert!(rows_per_eq(2, 0).is_err());
    }
}
