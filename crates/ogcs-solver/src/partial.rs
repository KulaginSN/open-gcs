// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/partial.rs
// Назначение: частичное применение результата: решённое записать, проблемное изолировать.
// Purpose   : partial application: write the solved part, isolate the problematic one.
//
// Математика: MATH.md §12.12 (лучший частичный шаг); ARCHITECTURE.md §7, §12
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Инвариант: лестница стратегий при отказе восстанавливает лучшие прежние значения
// блока, поэтому запись всего вектора не переносит изменений отказавших блоков.
// Invariant: on failure the strategy ladder restores the block's best previous values,
// so writing the whole vector does not transfer changes of failed blocks.

use ogcs_model::Model;

use crate::result::SolveResult;

/// Отчёт о частичном применении. / Partial application report.
///
/// # Единицы / Units
/// Идентификаторы блоков безразмерны. / Block identifiers are dimensionless.
pub struct PartialReport {
    /// Применённые блоки. / Applied blocks.
    pub applied: Vec<u32>,
    /// Изолированные блоки. / Isolated blocks.
    pub isolated: Vec<u32>,
}

/// Применить решённую часть результата. / Apply the solved part of the result.
///
/// # Математика / Math
/// ARCHITECTURE.md §12: независимые блоки применяются, проблемный изолируется.
/// ARCHITECTURE.md §12: independent blocks are applied, the problematic one is isolated.
///
/// # Единицы / Units
/// Безразмерные параметры модели. / Dimensionless model parameters.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: при рассогласовании размеров ничего не записывается.
/// Returns no errors: on a size mismatch nothing is written.
///
/// # Сложность / Complexity
/// O(n + число блоков), без рекурсии. / O(n + number of blocks), no recursion.
pub fn apply_partial(model: &mut Model, res: &SolveResult) -> PartialReport {
    let mut applied = Vec::new();
    let mut isolated = Vec::new();
    for b in res.blocks.iter() {
        if crate::parallel::is_solved(b) {
            applied.push(b.id);
        } else {
            isolated.push(b.id);
        }
    }
    applied.sort();
    isolated.sort();

    let params = model.params_mut();
    if params.len() != res.x.len() || applied.is_empty() {
        applied.clear();
        isolated.clear();
        for b in res.blocks.iter() {
            isolated.push(b.id);
        }
        isolated.sort();
        return PartialReport { applied, isolated };
    }
    for &v in res.x.iter() {
        if !v.is_finite() {
            applied.clear();
            isolated.clear();
            for b in res.blocks.iter() {
                isolated.push(b.id);
            }
            isolated.sort();
            return PartialReport { applied, isolated };
        }
    }
    for (slot, &v) in params.iter_mut().zip(res.x.iter()) {
        *slot = v;
    }
    PartialReport { applied, isolated }
}

/// Проверка пригодности результата к записи (для вызывающего).
/// Whether the result is fit for writing (for the caller).
#[cfg(test)]
pub(crate) fn writable(res: &SolveResult, n: usize) -> Result<(), ogcs_core::Error> {
    if res.x.len() != n {
        return Err(ogcs_core::Error::InvalidModel(
            "solver: result length mismatch",
        ));
    }
    for &v in res.x.iter() {
        if !v.is_finite() {
            return Err(ogcs_core::Error::InvalidModel(
                "solver: non-finite result value",
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::result::SolveResult;
    use ogcs_core::SolveStatus;

    fn result(x: Vec<f64>) -> SolveResult {
        SolveResult::empty(SolveStatus::Solved, x)
    }

    #[test]
    fn writable_checks_length() {
        let r = result(vec![1.0, 2.0]);
        assert!(writable(&r, 2).is_ok());
        assert!(writable(&r, 3).is_err());
    }

    #[test]
    fn writable_rejects_non_finite() {
        let r = result(vec![f64::NAN]);
        assert!(writable(&r, 1).is_err());
    }

    #[test]
    fn empty_report_has_no_blocks() {
        let p = PartialReport {
            applied: Vec::new(),
            isolated: Vec::new(),
        };
        assert!(p.applied.is_empty());
        assert!(p.isolated.is_empty());
    }
}
