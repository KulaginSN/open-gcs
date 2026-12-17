// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/lib.rs
// Назначение: объявления модулей и реэкспорты публичного контракта планировщика.
// Purpose   : module declarations and re-exports of the planner public contract.
//
// Математика: MATH.md §12 (лестница методов), §19 (сложность), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Планировщик решения: превращает декомпозицию в исполняемый DAG шагов.
//! Solve planner: turns a decomposition into an executable step DAG.
//!
//! Состав: типы шагов и методов (`step`), DAG и структурный хеш (`plan`),
//! выбор метода по размеру/обусловленности/истории (`strategy`), оценка стоимости
//! (`cost_model`), разбиение на параллельные волны (`scheduler`), кэш плана
//! (`plan_cache`), частичное перепланирование (`replan`).
//! Contents: step and method types (`step`), DAG and structural hash (`plan`),
//! method choice by size/conditioning/history (`strategy`), cost estimation
//! (`cost_model`), splitting into parallel waves (`scheduler`), plan cache
//! (`plan_cache`), partial replanning (`replan`).
//!
//! Инварианты: детерминизм (стабильные сортировки, обход по возрастанию индексов),
//! отсутствие паник, итеративные обходы графа, насыщающая арифметика.
//! Invariants: determinism (stable sorts, ascending-index traversal), no panics,
//! iterative graph traversals, saturating arithmetic.
//!
//! # Математика / Math
//! `MATH.md` §12 — лестница методов блока; §19 — сложности; §20 — константы.
//! `MATH.md` §12 — the block method ladder; §19 — complexities; §20 — constants.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod cost_model;
mod plan;
mod plan_cache;
mod replan;
mod scheduler;
mod step;
mod strategy;

pub use cost_model::{estimate_cost, Cost};
pub use plan::{build_plan, Plan};
pub use plan_cache::PlanCache;
pub use replan::replan_partial;
pub use scheduler::{schedule, waves, Schedule};
pub use step::{Method, Scope, Step};
pub use strategy::{choose_method, BlockInfo, SolveHistory};
