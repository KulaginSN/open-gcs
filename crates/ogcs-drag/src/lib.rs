// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/lib.rs
// Назначение: точка входа крейта перетаскивания; только модули и реэкспорты.
// Purpose   : entry point of the dragging crate; modules and re-exports only.
//
// Математика: MATH.md §1 (профиль Interactive), §12.6 (минимальное изменение),
//             §19 (бюджет кадра), §20 (константы)
// Зависимости: только нижележащие уровни плюс ребро `drag → solver`
//              (белый список ARCHITECTURE.md §3).

#![forbid(unsafe_code)]
#![doc = "Интерактивное перетаскивание OGCS: редуцированная система, веса, кадр."]
#![doc = "OGCS interactive dragging: reduced system, weights, frame budget."]

mod frame_budget;
mod prediction;
mod reduced;
mod rubber_band;
mod session;
mod target;
mod weighting;

pub use crate::frame_budget::FrameBudget;
pub use crate::prediction::Predictor;
pub use crate::reduced::{affected_subsystem, ReducedSystem};
pub use crate::rubber_band::nearest_feasible;
pub use crate::session::{DragFrame, DragSession};
pub use crate::target::{screen_plane_constraint, DragTarget};
pub use crate::weighting::drag_weights;
