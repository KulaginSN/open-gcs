// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/lib.rs
// Назначение: точка входа крейта анализа; только объявления модулей и реэкспорты.
// Purpose   : entry point of the analysis crate; module declarations and re-exports only.
//
// Математика: MATH.md §9 (ранг), §13 (структурный DOF), §12 (невязки), §17 (подвижность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

#![forbid(unsafe_code)]
#![doc = "Анализ определённости и диагностика OGCS."]
#![doc = "OGCS definiteness analysis and diagnostics."]

mod conflict;
mod degeneracy;
mod dof;
mod explanation;
mod free_motions;
mod rank;
mod redundancy;
mod status_map;
mod suggestions;

pub use crate::conflict::{minimal_conflict_set, ConflictReport};
pub use crate::degeneracy::scan_degeneracies;
pub use crate::dof::{numerical_dof, structural_dof, DofReport};
pub use crate::explanation::{
    explain, Analysis, Explanation, ExplanationItem, Severity,
};
pub use crate::free_motions::{free_motions, FreeMotion, MotionKind};
pub use crate::rank::{block_rank, RankInfo};
pub use crate::redundancy::find_redundant;
pub use crate::status_map::entity_statuses;
pub use crate::suggestions::{suggest, Suggestion};
