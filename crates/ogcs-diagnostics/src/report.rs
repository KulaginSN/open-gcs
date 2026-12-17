// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-diagnostics (сквозной, базовый уровень 0)
// Файл   : src/report.rs
// Назначение: сводный отчёт по блокам, предупреждениям и метрикам.
// Purpose   : summary report over blocks, warnings and metrics.
//
// Математика: MATH.md §12.12 (статусы сходимости), §19 (бюджеты) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::metrics::Metrics;
use ogcs_core::{stable_sort_by, SolveStatus};
use std::string::String;
use std::vec::Vec;

/// Сводка одного блока. / Summary of one block.
///
/// # Единицы / Units
/// `residual` — безразмерная внутренняя мера невязки.
/// `residual` is a dimensionless internal residual measure.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BlockSummary {
    /// Идентификатор блока. / Block identifier.
    pub id: u32,
    /// Статус решения. / Solve status.
    pub status: SolveStatus,
    /// Число итераций. / Number of iterations.
    pub iters: u32,
    /// Итоговая невязка. / Final residual.
    pub residual: f64,
}

/// Сводный отчёт. / Summary report.
///
/// # Детерминизм / Determinism
/// Блоки стабильно сортируются по `id`; предупреждения сохраняют порядок входа.
/// Blocks are stably sorted by `id`; warnings preserve input order.
///
/// # Единицы / Units
/// См. `BlockSummary` и `Metrics`. / See `BlockSummary` and `Metrics`.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// Человекочитаемая сводка. / Human-readable summary.
    pub summary: String,
    /// Блоки, отсортированные по id. / Blocks sorted by id.
    pub blocks: Vec<BlockSummary>,
    /// Предупреждения в порядке входа. / Warnings in input order.
    pub warnings: Vec<String>,
    /// Метрики. / Metrics.
    pub metrics: Metrics,
}

impl Default for Report {
    /// Пустой отчёт (для инициализации). / An empty report (for initialisation).
    fn default() -> Self {
        Self {
            summary: String::new(),
            blocks: Vec::new(),
            warnings: Vec::new(),
            metrics: Metrics::default(),
        }
    }
}

/// Строит детерминированный отчёт. / Builds a deterministic report.
///
/// # Сложность / Complexity
/// O(n log n) сортировка блоков + O(n) сводка.
/// O(n log n) block sort + O(n) summary.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
pub fn build_report(blocks: &[BlockSummary], warnings: Vec<String>, metrics: &Metrics) -> Report {
    let mut ordered = blocks.to_vec();
    stable_sort_by(&mut ordered, |b| u64::from(b.id));
    let summary = summarize(&ordered, &warnings, metrics);
    Report {
        summary,
        blocks: ordered,
        warnings,
        metrics: metrics.clone(),
    }
}

/// Формирует текстовую сводку. / Builds the textual summary.
fn summarize(blocks: &[BlockSummary], warnings: &[String], metrics: &Metrics) -> String {
    let mut total_iters = 0u64;
    let mut max_residual = 0.0f64;
    for b in blocks {
        total_iters = total_iters.saturating_add(u64::from(b.iters));
        if b.residual > max_residual {
            max_residual = b.residual;
        }
    }
    let mut out = String::new();
    out.push_str("OGCS report\n");
    out.push_str(&format!("blocks: {}\n", blocks.len()));
    for status in [
        SolveStatus::Solved,
        SolveStatus::PartiallySolved,
        SolveStatus::Underconstrained,
        SolveStatus::Overconstrained,
        SolveStatus::Conflicting,
        SolveStatus::Diverged,
        SolveStatus::Timeout,
        SolveStatus::Cancelled,
        SolveStatus::Invalid,
    ] {
        let count = blocks.iter().filter(|b| b.status == status).count();
        out.push_str(&format!("{}: {}\n", status_name(status), count));
    }
    out.push_str(&format!("iterations: {}\n", total_iters));
    out.push_str(&format!("max_residual: {}\n", max_residual));
    out.push_str(&format!("cache_hits: {}\n", metrics.cache_hits));
    out.push_str(&format!("cache_misses: {}\n", metrics.cache_misses));
    out.push_str(&format!("rollbacks: {}\n", metrics.rollbacks));
    out.push_str(&format!("warnings: {}\n", warnings.len()));
    out
}

/// Имя статуса для сводки. / Status name for the summary.
fn status_name(status: SolveStatus) -> &'static str {
    match status {
        SolveStatus::Solved => "solved",
        SolveStatus::PartiallySolved => "partially_solved",
        SolveStatus::Underconstrained => "underconstrained",
        SolveStatus::Overconstrained => "overconstrained",
        SolveStatus::Conflicting => "conflicting",
        SolveStatus::Diverged => "diverged",
        SolveStatus::Timeout => "timeout",
        SolveStatus::Cancelled => "cancelled",
        SolveStatus::Invalid => "invalid",
    }
}

#[cfg(test)]
mod tests {
    use super::{build_report, BlockSummary, Report};
    use crate::metrics::Metrics;
    use ogcs_core::SolveStatus;

    fn block(id: u32, status: SolveStatus) -> BlockSummary {
        BlockSummary {
            id,
            status,
            iters: 2,
            residual: 0.5,
        }
    }

    #[test]
    fn build_report_sorts_blocks_by_id() {
        let blocks = [
            block(3, SolveStatus::Solved),
            block(1, SolveStatus::Timeout),
            block(2, SolveStatus::Solved),
        ];
        let r = build_report(&blocks, Vec::new(), &Metrics::default());
        assert_eq!(r.blocks[0].id, 1);
        assert_eq!(r.blocks[1].id, 2);
        assert_eq!(r.blocks[2].id, 3);
    }

    #[test]
    fn build_report_summary_contains_counts() {
        let blocks = [
            block(1, SolveStatus::Solved),
            block(2, SolveStatus::Timeout),
        ];
        let r = build_report(&blocks, Vec::new(), &Metrics::default());
        assert!(r.summary.contains("blocks: 2"));
        assert!(r.summary.contains("solved: 1"));
        assert!(r.summary.contains("timeout: 1"));
        assert!(r.summary.contains("iterations: 4"));
    }

    #[test]
    fn build_report_preserves_warning_order() {
        let warnings = vec!["z".to_string(), "a".to_string()];
        let r = build_report(&[], warnings.clone(), &Metrics::default());
        assert_eq!(r.warnings, warnings);
        assert!(r.summary.contains("warnings: 2"));
    }

    #[test]
    fn build_report_clones_metrics() {
        let m = Metrics {
            cache_hits: 7,
            ..Metrics::default()
        };
        let r = build_report(&[], Vec::new(), &m);
        assert_eq!(r.metrics.cache_hits, 7);
    }

    #[test]
    fn build_report_empty_blocks_is_valid() {
        let r = build_report(&[], Vec::new(), &Metrics::default());
        assert!(r.blocks.is_empty());
        assert!(r.summary.contains("blocks: 0"));
    }

    #[test]
    fn report_fields_are_assignable() {
        let mut r = Report {
            summary: String::new(),
            blocks: Vec::new(),
            warnings: Vec::new(),
            metrics: Metrics::default(),
        };
        r.summary.push('x');
        r.blocks.push(block(1, SolveStatus::Solved));
        assert_eq!(r.summary, "x");
        assert_eq!(r.blocks.len(), 1);
    }
}
