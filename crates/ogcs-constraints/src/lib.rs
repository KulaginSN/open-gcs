// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/lib.rs
// Назначение: каталог ограничений — невязки, якобианы, DOF, вырождения, реестр.
// Purpose   : constraint catalog — residuals, Jacobians, DOF, degeneracies, registry.
//
// Математика: MATH.md §3–§6 — правила невязок, каталоги 2D/3D, приоритеты.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

#![forbid(unsafe_code)]

pub mod constraint;
pub mod degeneracy;
pub mod formulation;
pub mod registry;

pub mod d2 {
    pub mod angle;
    pub mod coincident;
    pub mod concentric;
    pub mod distance;
    pub mod equal;
    pub mod fix;
    pub mod length;
    pub mod midpoint;
    pub mod orientation;
    pub mod pattern;
    pub mod radius;
    pub mod spline;
    pub mod symmetric;
    pub mod tangent;
}

pub mod d3 {
    pub mod angle;
    pub mod coaxial;
    pub mod coincident;
    pub mod concentric;
    pub mod coplanar;
    pub mod distance;
    pub mod lock;
    pub mod mates;
    pub mod mechanical;
    pub mod parallel;
    pub mod perpendicular;
    pub mod symmetric;
    pub mod tangent;
}

pub mod equation;
pub mod inequality;
pub mod reference;
pub mod soft;
#[cfg(test)]
pub(crate) mod testutil;

pub use constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
pub use degeneracy::{detect, Degeneracy};
pub use equation::EquationConstraint;
pub use reference::DrivenDimension;
pub use registry::{ConstraintArgs, ConstraintFactory, Registry};
pub use soft::Soft;

pub use d2::distance::Value;
pub use d2::fix::{Fix2, FixMode};
pub use d2::pattern::{CircularPattern, LinearPattern};
pub use d2::spline::{Continuity, ControlPointFix, SplineJoin};
pub use d2::tangent::TangentSide;

pub use d3::angle::Angle3;
pub use d3::coaxial::Coaxial;
pub use d3::coincident::Coincident3;
pub use d3::concentric::Concentric3;
pub use d3::coplanar::Coplanar;
pub use d3::distance::Distance3;
pub use d3::lock::LockMate;
pub use d3::mates::{InsertMate, RevoluteMate, SliderMate, WidthMate};
pub use d3::mechanical::{CamMate, GearMate, PathMate, RackPinion, ScrewMate, UniversalJoint};
pub use d3::parallel::Parallel3;
pub use d3::perpendicular::Perpendicular3;
pub use d3::symmetric::Symmetric3;
pub use d3::tangent::Tangent3;
