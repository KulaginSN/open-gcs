// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/prelude.rs
// Назначение: удобный набор импортов для встраивающей САПР.
// Purpose   : a convenient import set for an embedding CAD application.
//
// Математика: MATH.md — (реэкспорты, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Прелюдия: одним `use ogcs_api::prelude::*;` подключаются сессия, построители,
//! дескрипторы, отчёты и типы границ.
//! The prelude: a single `use ogcs_api::prelude::*;` brings in the session, builders,
//! handles, reports and boundary types.
//!
//! # Математика / Math
//! `MATH.md` §1: конверсия единиц выполняется на этой границе.
//! `MATH.md` §1: unit conversion is performed at this boundary.

pub use crate::{
    AssemblyBuilder, AssemblyHandle, BodyHandle, Callbacks, ConstraintHandle, DragHandle,
    EntityArgs, EntityFactory, EntityHandle, LineHandle, MechanismHandle, ParamHandle, PlaneRef,
    PointHandle, Progress, Session, SketchBuilder, SketchHandle, SolveReport, TransactionHandle,
};

pub use crate::{
    Budget, ConflictReport, Constraint, ConstraintFactory, ConstraintKind, DofReport, DragFrame,
    DragTarget, Entity, EntityKind, EntityStatus, Explanation, FreeMotion, Journal, Model,
    ModelEvent, MotionLaw, MotionStudy, Report, Result, Settings, SolveResult, SolveStatus,
    Subscriber, Suggestion, Trajectory, Transform3, Vec2,
};
