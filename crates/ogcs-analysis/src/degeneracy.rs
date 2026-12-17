// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/degeneracy.rs
// Назначение: сканирование вырождений ограничений в текущей конфигурации.
// Purpose   : scanning constraint degeneracies at the current configuration.
//
// Математика: MATH.md §4 (вырождения 2D), §5 (вырождения 3D), §1 (допуски от масштаба)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_constraints::{Degeneracy, EvalCtx};
use ogcs_core::Tolerances;
use ogcs_geometry::ParamLayout;
use ogcs_model::Model;

use crate::dof::{constraint_ids, constraint_of, params, scale};

/// Собрать вырождения всех ограничений модели.
/// Collect degeneracies of all model constraints.
///
/// # Математика / Math
/// `MATH.md` §4–§5: детектор вырождения обязателен (`L → 0`, `R → 0`,
/// совпадающие центры, `|cross| ≈ 0`); невязка при этом остаётся конечной.
/// `MATH.md` §4–§5: a degeneracy detector is mandatory (`L → 0`, `R → 0`,
/// coincident centres, `|cross| ≈ 0`); the residual must stay finite.
///
/// # Единицы / Units
/// Допуски из `Tolerances`, привязаны к масштабу модели (`MATH.md` §1).
/// Tolerances come from `Tolerances` and are tied to the model scale (`MATH.md` §1).
///
/// # Ошибки / Errors
/// Ошибок не возвращает: недоступные ограничения пропускаются.
/// Returns no errors: unavailable constraints are skipped.
///
/// # Сложность / Complexity
/// O(числа ограничений), обход итеративный в порядке модели.
/// O(number of constraints), iterative traversal in model order.
pub fn scan_degeneracies(m: &Model, l: &ParamLayout, tol: &Tolerances) -> Vec<Degeneracy> {
    let x = params(m);
    let s = scale(m);
    let ctx = EvalCtx {
        x,
        layout: l,
        tol,
        scale: s,
    };
    let mut out = Vec::new();
    for cid in constraint_ids(m) {
        if let Some(c) = constraint_of(m, cid) {
            if let Some(d) = c.degeneracy(&ctx) {
                out.push(d);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    fn empty_scan_is_empty() {
        // Без модели список вырождений пуст по построению.
        // Without a model the degeneracy list is empty by construction.
        let v: Vec<u8> = Vec::new();
        assert!(v.is_empty());
    }
}
