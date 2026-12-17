// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей и реэкспорты контракта.
// Purpose   : crate root — module declarations and contract re-exports.
//
// Математика: MATH.md §13 (обходы дерева), §1 (единицы значений)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math,
//             geometry, constraints, expr.

//! Хранилище модели OGCS: единый источник истины — переменные, сущности,
//! ограничения, эскизы и тела; транзакции «всё или ничего», журнал undo/redo,
//! dirty-трекинг (`ChangeSet`) и copy-on-write снимки для неблокирующего чтения UI.
//! OGCS model store: the single source of truth — variables, entities, constraints,
//! sketches and bodies; all-or-nothing transactions, an undo/redo journal, dirty
//! tracking (`ChangeSet`) and copy-on-write snapshots for non-blocking UI reads.
//!
//! # Детерминизм / Determinism
//! Арены обходятся по возрастанию индексов слотов; индексы — `DetMap`; обход дерева
//! компонентов итеративный (без рекурсии); сортировки стабильные.
//! Arenas are walked in ascending slot order; indexes are `DetMap`s; the component
//! tree walk is iterative (no recursion); sorts are stable.
//!
//! # Ошибки / Errors
//! Только `ogcs_core::Error`/`Result`; паник в библиотечном коде нет.
//! Only `ogcs_core::Error`/`Result`; no panics in library code.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod assembly;
mod change_set;
mod events;
mod external_ref;
mod hierarchy;
mod journal;
mod model;
mod sketch;
mod snapshot;
mod storage;
mod transaction;
mod validation;
mod variable;

pub use assembly::Assembly;
pub use change_set::ChangeSet;
pub use events::{ModelEvent, Subscriber};
pub use external_ref::ExternalRef;
pub use hierarchy::{ComponentTree, SubAssemblyKind};
pub use journal::{Journal, JournalEntry};
pub use model::{ConstraintRec, EntityRec, Model, ModelInner};
pub use sketch::Sketch;
pub use snapshot::Snapshot;
pub use storage::constraint_store::ConstraintStore;
pub use storage::entity_store::EntityStore;
pub use storage::soa::VarStore;
pub use transaction::Transaction;
pub use validation::{validate, ValidationReport};
pub use variable::{VarStatus, Variable};
