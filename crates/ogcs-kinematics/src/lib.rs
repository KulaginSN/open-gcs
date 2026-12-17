// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/lib.rs
// Назначение: точка входа крейта кинематики; только модули и реэкспорты.
// Purpose   : entry point of the kinematics crate; modules and re-exports only.
//
// Математика: MATH.md §17 (подвижность, скорости, ускорения, особые положения)
// Зависимости: только нижележащие уровни плюс ребро `kinematics → solver`
//              (белый список ARCHITECTURE.md §3).

#![forbid(unsafe_code)]
#![doc = "Кинематика OGCS: механизмы, приводы, движение и особые положения."]
#![doc = "OGCS kinematics: mechanisms, drivers, motion and singularities."]

#[cfg(feature = "kinematics")]
mod drivers;
#[cfg(feature = "kinematics")]
mod interference;
#[cfg(feature = "kinematics")]
mod limits;
#[cfg(feature = "kinematics")]
mod mechanism;
#[cfg(feature = "kinematics")]
mod motion_study;
#[cfg(feature = "kinematics")]
mod singularity;
#[cfg(feature = "kinematics")]
mod trace;
#[cfg(feature = "kinematics")]
mod velocity;

#[cfg(feature = "kinematics")]
pub use crate::drivers::{Driver, MotionLaw};
#[cfg(feature = "kinematics")]
pub use crate::interference::InterferenceDetector;
#[cfg(feature = "kinematics")]
pub use crate::limits::{check_limits, MotionEvent};
#[cfg(feature = "kinematics")]
pub use crate::mechanism::Mechanism;
#[cfg(feature = "kinematics")]
pub use crate::motion_study::{MotionStudy, Trajectory};
#[cfg(feature = "kinematics")]
pub use crate::singularity::{detect_singularity, Singularity};
#[cfg(feature = "kinematics")]
pub use crate::trace::trace_point;
#[cfg(feature = "kinematics")]
pub use crate::velocity::{accelerations, velocities};
