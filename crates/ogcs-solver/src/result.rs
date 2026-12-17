// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/result.rs
// Назначение: результаты по блокам и сводный результат решения.
// Purpose   : per-block results and the aggregated solution result.
//
// Математика: MATH.md §12.12 (статусы сходимости), §16 (подпись ветви)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// D-005: `SolveStats` не содержит метода — метод пишет `BlockResult::method`.
// D-005: `SolveStats` carries no method — the method is written by `BlockResult::method`.

use ogcs_analysis::{Analysis, ConflictReport, DofReport, Explanation};
use ogcs_branch::BranchSignature;
use ogcs_core::{ConstraintId, SolveStatus};
use ogcs_diagnostics::Metrics;
use ogcs_numeric::SolveStats;
use ogcs_planner::Method;

/// Результат решения одного блока. / Result of solving a single block.
///
/// # Математика / Math
/// `MATH.md` §12.12: статус отражает сходимость в немасштабированных величинах.
/// `MATH.md` §12.12: the status reflects convergence in unscaled quantities.
///
/// # Единицы / Units
/// Статистика в единицах решателя; невязки немасштабированные.
/// Statistics in solver units; residuals are unscaled.
pub struct BlockResult {
    /// Идентификатор блока (ключ детерминированного слияния).
    /// Block identifier (the deterministic merge key).
    pub id: u32,
    /// Статус блока. / Block status.
    pub status: SolveStatus,
    /// Статистика численного метода. / Numerical method statistics.
    pub stats: SolveStats,
    /// Применённый метод. / The applied method.
    pub method: Method,
    /// Неудовлетворённые ограничения блока. / Unsatisfied constraints of the block.
    pub failed: Vec<ConstraintId>,
}

/// Сводный результат решения. / Aggregated solution result.
///
/// # Математика / Math
/// `MATH.md` §16: подпись фиксирует ветвь; `MATH.md` §12.12: статус — общий итог.
/// `MATH.md` §16: the signature pins the branch; `MATH.md` §12.12: the status is the summary.
///
/// # Единицы / Units
/// `x` — безразмерный вектор параметров модели.
/// `x` is the dimensionless model parameter vector.
pub struct SolveResult {
    /// Общий статус. / Overall status.
    pub status: SolveStatus,
    /// Итоговые значения параметров. / Final parameter values.
    pub x: Vec<f64>,
    /// Результаты блоков в порядке возрастания идентификаторов.
    /// Block results in ascending identifier order.
    pub blocks: Vec<BlockResult>,
    /// Анализ определённости. / Definiteness analysis.
    pub analysis: Analysis,
    /// Подпись конфигурации после решения. / Configuration signature after solving.
    pub signature: BranchSignature,
    /// Метрики и диагностика. / Metrics and diagnostics.
    pub metrics: Metrics,
    /// Отчёт о степенях свободы. / The degrees-of-freedom report.
    pub dof: DofReport,
    /// Конфликты (минимальные несовместные наборы). / Conflicts (minimal unsatisfiable subsets).
    pub conflicts: Vec<ConflictReport>,
    /// Объяснение результата. / The explanation of the outcome.
    pub explanation: Explanation,
}

impl SolveResult {
    /// Пустой результат с заданным статусом (для пустой модели).
    /// An empty result with the given status (for an empty model).
    pub fn empty(status: SolveStatus, x: Vec<f64>) -> Self {
        let analysis = crate::analyze_stage::empty_analysis();
        let dof = analysis.dof.clone();
        let explanation = ogcs_analysis::explain(status, &analysis, "ru");
        Self {
            status,
            x,
            blocks: Vec::new(),
            analysis,
            signature: crate::verify_stage::empty_signature(),
            metrics: Metrics::default(),
            dof,
            conflicts: Vec::new(),
            explanation,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_result_keeps_state_vector() {
        let analysis = crate::analyze_stage::empty_analysis();
        let dof = analysis.dof.clone();
        let explanation = ogcs_analysis::explain(SolveStatus::Solved, &analysis, "ru");
        let r = SolveResult {
            status: SolveStatus::Solved,
            x: vec![1.0, 2.0],
            blocks: Vec::new(),
            analysis,
            signature: crate::verify_stage::empty_signature(),
            metrics: Metrics::default(),
            dof,
            conflicts: Vec::new(),
            explanation,
        };
        assert_eq!(r.x.len(), 2);
        assert!(r.blocks.is_empty());
    }
}
