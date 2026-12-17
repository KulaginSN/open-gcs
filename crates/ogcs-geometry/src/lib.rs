// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей дерева и реэкспорты контракта.
// Purpose   : crate root — module tree declarations and contract re-exports.
//
// Математика: MATH.md §2 (параметризации), §7 (повороты), §15 (пересечения)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

//! Геометрия OGCS: сущности 2D/3D, их параметризации, степени свободы и запросы.
//! OGCS geometry: 2D/3D entities, their parameterizations, degrees of freedom and queries.
//!
//! Крейт не знает `Model`: раскладка параметров, ренормализация и масштаб модели
//! принимают сущности и габариты напрямую (D-008).
//! The crate does not know `Model`: parameter layout, renormalization and model
//! scale take entities and bounding boxes directly (D-008).
//!
//! # Математика / Math
//! `MATH.md` §2: таблицы параметров и DOF; §7: повороты через `exp_so3`/`log_so3`;
//! §8: нормализация углов; §15: аналитические пересечения; §16: ориентации.
//! `MATH.md` §2: parameter and DOF tables; §7: rotations via `exp_so3`/`log_so3`;
//! §8: angle normalization; §15: analytic intersections; §16: orientations.
//!
//! # Детерминизм / Determinism
//! Обход сущностей и корней — по возрастанию индексов, сортировки стабильны.
//! Entities and roots are traversed in ascending index order, sorts are stable.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod bbox;
mod derived;
mod entity;
mod normalize;
mod param_layout;
mod workplane;

/// Плоские сущности эскиза. / Planar sketch entities.
pub mod d2 {
    /// Дуга окружности. / A circular arc.
    #[path = "arc.rs"]
    pub mod arc;
    /// Кривая Безье. / A Bézier curve.
    #[path = "bezier.rs"]
    pub mod bezier;
    /// B-сплайн. / A B-spline.
    #[path = "bspline.rs"]
    pub mod bspline;
    /// Окружность. / A circle.
    #[path = "circle.rs"]
    pub mod circle;
    /// Парабола и гипербола. / Parabola and hyperbola.
    #[path = "conic.rs"]
    pub mod conic;
    /// Эллипс. / An ellipse.
    #[path = "ellipse.rs"]
    pub mod ellipse;
    /// Эллиптическая дуга. / An elliptic arc.
    #[path = "elliptic_arc.rs"]
    pub mod elliptic_arc;
    /// Прямая, луч, отрезок. / Line, ray, segment.
    #[path = "line.rs"]
    pub mod line;
    /// NURBS-кривая (feature `nurbs`). / A NURBS curve (feature `nurbs`).
    #[path = "nurbs.rs"]
    pub mod nurbs;
    /// Эквидистанта. / An offset curve.
    #[path = "offset.rs"]
    pub mod offset;
    /// Точка на плоскости. / A plane point.
    #[path = "point.rs"]
    pub mod point;
}

/// Пространственные сущности. / Spatial entities.
pub mod d3 {
    /// Дуга в плоскости. / An arc in a plane.
    #[path = "arc.rs"]
    pub mod arc;
    /// Жёсткое тело. / A rigid body.
    #[path = "body.rs"]
    pub mod body;
    /// Окружность в плоскости. / A circle in a plane.
    #[path = "circle.rs"]
    pub mod circle;
    /// Конус. / A cone.
    #[path = "cone.rs"]
    pub mod cone;
    /// Составная пространственная кривая. / A composite space curve.
    #[path = "curve.rs"]
    pub mod curve;
    /// Цилиндр. / A cylinder.
    #[path = "cylinder.rs"]
    pub mod cylinder;
    /// Направление на сфере. / A direction on the sphere.
    #[path = "direction.rs"]
    pub mod direction;
    /// Эллипс в плоскости. / An ellipse in a plane.
    #[path = "ellipse.rs"]
    pub mod ellipse;
    /// Локальная система координат. / A local coordinate frame.
    #[path = "frame.rs"]
    pub mod frame;
    /// Ось (прямая в пространстве). / An axis (a space line).
    #[path = "line.rs"]
    pub mod line;
    /// Плоскость. / A plane.
    #[path = "plane.rs"]
    pub mod plane;
    /// Точка в пространстве. / A space point.
    #[path = "point.rs"]
    pub mod point;
    /// Сфера. / A sphere.
    #[path = "sphere.rs"]
    pub mod sphere;
    /// NURBS-поверхность. / A NURBS surface.
    #[path = "surface.rs"]
    pub mod surface;
    /// Тор. / A torus.
    #[path = "torus.rs"]
    pub mod torus;
}

/// Геометрические запросы. / Geometric queries.
pub mod queries {
    /// Ближайшая точка. / Closest point.
    #[path = "closest.rs"]
    pub mod closest;
    /// Трейты вычисления кривых и поверхностей. / Curve and surface evaluation traits.
    #[path = "eval.rs"]
    pub mod eval;
    /// Пересечения. / Intersections.
    #[path = "intersect.rs"]
    pub mod intersect;
    /// Ориентации и обход. / Orientations and winding.
    #[path = "orientation.rs"]
    pub mod orientation;
}

pub use bbox::{model_scale, BBox};
pub use d2::{
    arc::Arc2,
    bezier::Bezier2,
    bspline::BSpline2,
    circle::Circle2,
    conic::{Conic2, ConicKind},
    ellipse::Ellipse2,
    elliptic_arc::EllipticArc2,
    line::{Line2, LineKind},
    nurbs::Nurbs2,
    offset::Offset2,
    point::Point2,
};
pub use d3::{
    arc::Arc3,
    body::Body,
    circle::Circle3,
    cone::Cone,
    curve::{Curve3, Curve3Kind},
    cylinder::Cylinder,
    direction::Direction3,
    ellipse::Ellipse3,
    frame::Frame3,
    line::Axis3,
    plane::Plane3,
    point::Point3,
    sphere::Sphere,
    surface::NurbsSurface,
    torus::Torus,
};
pub use derived::Derived;
pub use entity::{Entity, EntityKind};
pub use normalize::renormalize_all;
pub use param_layout::ParamLayout;
pub use queries::{
    closest::{closest_on_curve, closest_on_surface, ClosestResult},
    eval::{CurveEval, SurfaceEval},
    intersect::{circle_circle, curve_curve, line_circle, Intersection},
    orientation::{side_of_line, winding},
};
pub use workplane::{SketchId, SketchTag, WorkPlane};
