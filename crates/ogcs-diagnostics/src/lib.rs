// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-diagnostics (сквозной, базовый уровень 0)
// Файл   : src/lib.rs
// Назначение: корень крейта — модули наблюдаемости и реэкспорты публичного контракта.
// Purpose   : crate root — observability modules and public-contract re-exports.
//
// Математика: MATH.md §19 (бюджеты), §20 (константы) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

//! Наблюдаемость OGCS: трассировка, метрики, профиль, дампы, история итераций, отчёт.
//! OGCS observability: tracing, metrics, profiling, dumps, iteration history, report.
//!
//! Крейт не знает типов модели и решателя: принимает байты, сводки и `ogcs_core::Error`.
//! The crate does not know model or solver types: it accepts bytes, summaries and `ogcs_core::Error`.
//!
//! # Математика / Math
//! `MATH.md` §19–§20: бюджеты и константы используются потребителями; формул невязок здесь нет.
//! `MATH.md` §19–§20: budgets and constants are used by consumers; no residual formulas live here.
//!
//! # Детерминизм / Determinism
//! `DetMap`, стабильные порядки, фиксированные форматы дампов; время только через `Clock`.
//! `DetMap`, stable orders, fixed dump formats; time only via `Clock`.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod dump;
mod iteration_log;
mod metrics;
mod profiler;
mod report;
mod tracing;

pub use dump::{decode_dump, dump_on_failure, DumpInput, FailureDump};
pub use iteration_log::{IterEntry, IterationLog};
pub use metrics::Metrics;
pub use profiler::Profiler;
pub use report::{build_report, BlockSummary, Report};
pub use tracing::{block_span, stage_span};
