// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей и реэкспорты общего словаря.
// Purpose   : crate root — module declarations and re-exports of the shared vocabulary.
//
// Математика: MATH.md §1 (единицы и допуски), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — вне графа.

//! Ядро OGCS: типизированные ID, арены, допуски, единицы, ошибки, статусы,
//! бюджеты и детерминированные контейнеры — общий язык всех крейтов.
//! OGCS core: typed IDs, arenas, tolerances, units, errors, statuses, budgets
//! and deterministic containers — the common language of every crate.
//!
//! Крейт `no_std` + `alloc`: время только через `Clock`, паник нет, ошибки
//! типизированы (`Error`), допуски относительны масштабу модели (`Tolerances`).
//! The crate is `no_std` + `alloc`: time only via `Clock`, no panics, typed
//! errors (`Error`), tolerances relative to the model scale (`Tolerances`).
//!
//! # Математика / Math
//! `MATH.md` §1: `ε_lin = τ_lin·s`, `ε_res = τ_res·s`; `MATH.md` §20: константы.
//! `MATH.md` §1: `ε_lin = τ_lin·s`, `ε_res = τ_res·s`; `MATH.md` §20: constants.

#![no_std]
#![forbid(unsafe_code)]
#![warn(missing_docs)]

extern crate alloc;

// Тестовая обвязка требует std; библиотечная сборка std не подключает.
// The test harness requires std; the library build never links std.
#[cfg(test)]
extern crate std;

mod arena;
mod bitset;
mod budget;
mod config;
mod determinism;
mod error;
mod id;
mod scalar;
mod small;
mod status;
mod tolerance;
mod units;

pub use arena::Arena;
pub use id::{SketchId, SketchTag};
pub use bitset::BitSet;
pub use budget::{Budget, CancellationToken, Clock, BUDGET_CHECK_EVERY, INTERACTIVE_BUDGET_US};
pub use config::{CheckLevel, Config};
pub use determinism::{hash_bytes, stable_sort_by, DetMap, FIXED_SEED};
pub use error::{Error, ErrorCode, Result};
pub use id::{
    BodyId, BodyTag, ConstraintId, ConstraintTag, EntityId, EntityTag, Id, ParamId, ParamTag,
    VarId, VarTag,
};
pub use scalar::Scalar;
pub use small::{Ids, SmallVec};
pub use status::{EntityStatus, SolveStatus};
pub use tolerance::{
    Tolerances, EPS_GUARD, LOOSE_FACTOR, TAU_ANGULAR, TAU_LINEAR, TAU_RANK, TAU_RELATIVE,
    TAU_RESIDUAL,
};
pub use units::{Angle, AngleUnit, Length, LengthUnit};
