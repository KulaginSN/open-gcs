// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/lib.rs
// Назначение: точка входа крейта замкнутых форм; только модули и реэкспорты.
// Purpose   : entry point of the closed-form crate; modules and re-exports only.
//
// Математика: MATH.md §15 (аналитические решения), §16 (ветви), §8 (устойчивая арифметика)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3, D-003)
//
// Примечание: в дереве модуля нет `d2/mod.rs` и `d3/mod.rs`, поэтому файлы каталогов
// подключаются атрибутами `#[path]` отсюда — лишних файлов не создаётся.
// Note: the module tree has no `d2/mod.rs` / `d3/mod.rs`, so directory files are
// attached via `#[path]` from here — no extra files are created.

#![forbid(unsafe_code)]
#![doc = "Замкнутые формы OGCS: все ветви типовых подзадач."]
#![doc = "OGCS closed forms: all branches of typical subproblems."]

#[path = "d2/circle_tangent_three.rs"]
mod circle_tangent_three;
#[path = "d2/fillet.rs"]
mod fillet;
#[path = "d2/line_tangent_circles.rs"]
mod line_tangent_circles;
#[path = "d2/point_distance_angle.rs"]
mod point_distance_angle;
#[path = "d2/point_on_line_distance.rs"]
mod point_on_line_distance;
#[path = "d2/point_two_distances.rs"]
mod point_two_distances;
#[path = "d2/triangle.rs"]
mod triangle;
#[path = "d3/axis_align.rs"]
mod axis_align;
#[path = "d3/body_placement.rs"]
mod body_placement;
#[path = "d3/frame_from_points.rs"]
mod frame_from_points;
#[path = "d3/plane_align.rs"]
mod plane_align;
#[path = "d3/rigid_fit.rs"]
mod rigid_fit;
mod matcher;
mod propagation;
mod roots;

pub use crate::axis_align::{align_axes, AxisData};
pub use crate::body_placement::{place_body, MateSpec};
pub use crate::circle_tangent_three::apollonius;
pub use crate::fillet::{fillet, FilletHint, FilletSolution};
pub use crate::frame_from_points::frame_from_three_points;
pub use crate::line_tangent_circles::{common_tangents, CircleData, TangentLine};
pub use crate::matcher::{match_subsystem, AnalyticInvocation};
pub use crate::plane_align::{align_planes, PlaneData};
pub use crate::point_distance_angle::solve_distance_angle;
pub use crate::point_on_line_distance::solve_point_on_line_distance;
pub use crate::point_two_distances::{solve_two_distances, TwoDistanceInput};
pub use crate::propagation::{propagate, PropagateResult};
pub use crate::rigid_fit::{horn_quaternion, kabsch};
pub use crate::roots::{apply_branch, enumerate_branches, BranchSet};
pub use crate::triangle::{solve_triangle, TriangleSolution, TriangleSpec};
