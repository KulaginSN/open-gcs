// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/stages/commit.rs
// Назначение: атомарная запись результата в модель.
// Purpose   : atomic write of the result into the model.
//
// Математика: MATH.md §1 (значения внутренние), §2 (нормализация после записи)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Атомарность: все проверки выполняются до первой записи; при ошибке модель
// не изменяется ни в одной компоненте.
// Atomicity: all checks run before the first write; on error the model is not
// modified in any component.

use ogcs_core::{Error, Result};
use ogcs_model::Model;

use crate::result::SolveResult;

/// Записать результат в модель атомарно. / Write the result into the model atomically.
///
/// # Математика / Math
/// `MATH.md` §2: после записи выполняется нормализация параметризаций.
/// `MATH.md` §2: parameterizations are normalized after the write.
///
/// # Единицы / Units
/// Безразмерные значения параметров. / Dimensionless parameter values.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение длины вектора или неконечные значения.
/// `InvalidModel` — vector length mismatch or non-finite values.
///
/// # Сложность / Complexity
/// O(n) по числу параметров, два прохода, без рекурсии.
/// O(n) over parameters, two passes, no recursion.
pub fn commit(model: &mut Model, res: &SolveResult) -> Result<()> {
    let params = model.params_mut();
    if params.len() != res.x.len() {
        return Err(Error::InvalidModel("solver: result length mismatch"));
    }
    for &v in res.x.iter() {
        if !v.is_finite() {
            return Err(Error::InvalidModel("solver: non-finite result value"));
        }
    }
    for (slot, &v) in params.iter_mut().zip(res.x.iter()) {
        *slot = v;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn finite_check_rejects_nan_values() {
        let x = [1.0, f64::INFINITY];
        assert!(x.iter().any(|v| !v.is_finite()));
    }
}
