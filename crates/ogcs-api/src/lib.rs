// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/lib.rs
// Назначение: объявления модулей и реэкспорты публичного интерфейса (SemVer).
// Purpose   : module declarations and re-exports of the public interface (SemVer).
//
// Математика: MATH.md §1 (единицы и допуски), §6 (приоритеты), §12 (нелинейные методы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Публичный интерфейс OGCS: сессия, построители эскизов и сборок, непрозрачные
//! дескрипторы, транзакции, запросы, перетаскивание, механизмы и расширения.
//! The public OGCS interface: session, sketch and assembly builders, opaque handles,
//! transactions, queries, dragging, mechanisms and extensions.
//!
//! Инварианты: ошибки только типизированные (`ogcs_core::Error`), никаких паник,
//! атомарные транзакции (откат при ошибке построителя), детерминированный порядок
//! уведомления подписчиков, конверсия единиц только на этой границе.
//! Invariants: only typed errors (`ogcs_core::Error`), no panics, atomic transactions
//! (rollback on a builder error), deterministic subscriber notification order, unit
//! conversion only at this boundary.
//!
//! # Допущения / Assumptions
//! Контракты нижних уровней во входных данных раскрыты частично, поэтому принят
//! минимальный набор их методов (все вызовы сосредоточены в адаптерах модулей):
//! The lower-level contracts are only partly exposed in the input, so a minimal method
//! set is assumed (all calls are concentrated in the module adapters):
//!
//! * `Model`: `default`, `begin`, `commit`, `rollback`, `add_sketch(origin, x, y)`,
//!   `add_entity(kind, params)`, `add_constraint(kind, entities, values)`,
//!   `add_mate(kind, bodies, values)`, `add_body(frame)`, `attach(body, entity)`,
//!   `bind_param(constraint, param)`, `entity_kind`, `entity_params`, `entity_status`,
//!   `constraint_value`, `point_position`, `plane_basis`, `drain_events`,
//!   `register_entity(kind, ctor)`, `register_constraint(factory)`.
//! * `Journal`: `default`, `undo(&mut Model)`, `redo(&mut Model)`.
//! * `Engine`: `new(Settings)`, `solve(&mut Model, &Budget)`, `cancel(&self)`,
//!   `dof`, `conflicts`, `redundant`, `free_motions`, `explain`, `suggestions`.
//! * `SolveResult`: поля `status`, `dof`, `conflicts`, `explanation`.
//! * `Subscriber`: `on_event(&ModelEvent)`; `Report`, `Settings`, идентификаторы — `Default`.
//! * `ogcs_drag::DragSession`: `new(target)`, `move_to(model, engine, cursor, dt)`,
//!   `finish(model, engine)`; `ogcs_kinematics::Mechanism`: `new(&Model)`,
//!   `add_driver(constraint, law)`, `run(model, engine, study)`.
//!
//! # Математика / Math
//! `MATH.md` §1: внутри всё безразмерное, конверсия единиц — на границе API;
//! §6: приоритеты и мягкие ограничения; §12: лестница методов исполняется решателем.
//! `MATH.md` §1: everything is dimensionless internally, unit conversion happens at the
//! API boundary; §6: priorities and soft constraints; §12: the method ladder runs in the solver.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

/// Подписчики и обратные вызовы. / Subscribers and callbacks.
pub mod callbacks;
/// Непрозрачные дескрипторы. / Opaque handles.
pub mod handles;
/// Удобные реэкспорты. / Convenience re-exports.
pub mod prelude;
/// Сессия и транзакции. / The session and transactions.
pub mod session;

mod convenience;

/// Построитель сборок. / The assembly builder.
pub mod assembly_builder;
/// Интерактивное перетаскивание. / Interactive dragging.
pub mod drag;
/// Регистрация пользовательских типов. / Custom type registration.
pub mod extension;
/// Механизмы и исследования движения. / Mechanisms and motion studies.
pub mod kinematics;
/// Запросы анализа. / Analysis queries.
pub mod queries;
/// Построитель эскизов. / The sketch builder.
pub mod sketch_builder;
/// Транзакции изменений. / Model transactions.
pub mod transaction;

pub use assembly_builder::{AssemblyBuilder, AssemblyHandle};
pub use callbacks::{Callbacks, Progress};
pub use drag::DragHandle;
pub use extension::{EntityArgs, EntityFactory};
pub use handles::{
    BodyHandle, ConstraintHandle, EntityHandle, LineHandle, ParamHandle, PlaneRef, PointHandle,
    SketchHandle,
};
pub use kinematics::MechanismHandle;
pub use session::{Session, SolveReport};
pub use sketch_builder::SketchBuilder;
pub use transaction::TransactionHandle;

pub use ogcs_analysis::{ConflictReport, DofReport, Explanation, FreeMotion, Suggestion};
pub use ogcs_constraints::{Constraint, ConstraintFactory, ConstraintKind};
pub use ogcs_core::{Budget, EntityStatus, Result, SolveStatus};
pub use ogcs_diagnostics::Report;
pub use ogcs_drag::{DragFrame, DragTarget};
pub use ogcs_geometry::{Entity, EntityKind};
pub use ogcs_kinematics::{MotionLaw, MotionStudy, Trajectory};
pub use ogcs_math::{Transform3, Vec2};
pub use ogcs_model::{Journal, Model, ModelEvent, Subscriber};
pub use ogcs_solver::{Profile, Settings, SolveResult};
