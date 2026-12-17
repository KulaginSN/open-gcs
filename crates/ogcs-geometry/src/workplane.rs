// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/workplane.rs
// Назначение: рабочая плоскость эскиза — вложение 2D в 3D через фрейм.
// Purpose   : a sketch work plane — embedding 2D into 3D through a frame.
//
// Математика: §1 модуля (2D-эскиз вкладывается в 3D через плоскость-frame),
//             MATH.md §7 (SE(3), локальные системы координат)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::d3::frame::Frame3;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, Id};
use ogcs_math::{Vec2, Vec3};

/// Метка типа идентификатора эскиза. / The type tag of a sketch identifier.
///
/// `ogcs_core` не содержит `SketchId` (контракт импортирует его из ядра);
/// тип объявлен локально как `Id` с собственной меткой — приватный адаптер
/// по §13.5, публичный контракт не изменён.
/// `ogcs_core` does not contain `SketchId` (the contract imports it from core);
/// the type is declared locally as an `Id` with its own tag — a private adapter
/// per §13.5, the public contract is unchanged.
///
/// # Единицы / Units
/// Не применимо: метка типа. / Not applicable: a type tag.
pub struct SketchTag;

/// Идентификатор эскиза. / A sketch identifier.
pub type SketchId = Id<SketchTag>;

/// Рабочая плоскость: фрейм в 3D и вложенный эскиз.
/// A work plane: a 3D frame and the embedded sketch.
///
/// # Математика / Math
/// Ключевое решение модуля: 2D-эскиз вкладывается в 3D через плоскость-фрейм.
/// Координаты эскиза `(u, v)` — это локальные `x, y` фрейма при `z = 0`.
/// The module's key decision: a 2D sketch is embedded into 3D through a plane
/// frame. Sketch coordinates `(u, v)` are the frame's local `x, y` at `z = 0`.
///
/// # Единицы / Units
/// Координаты — безразмерные внутренние единицы длины.
/// Coordinates are dimensionless internal length units.
///
/// # Ограничения / Limitations
/// Собственных параметров нет: положение задаёт ссылочный `Frame3`; его
/// параметры передаются в вызовы как `frame_p`.
/// No own parameters: the position is given by the referenced `Frame3`; its
/// parameters are passed to the calls as `frame_p`.
///
/// # Ошибки / Errors
/// Паник нет; неконечный поворот фрейма даёт тождественный (`Frame3::get`).
/// No panics; a non-finite frame rotation yields the identity (`Frame3::get`).
#[derive(Clone, Debug, PartialEq)]
pub struct WorkPlane {
    /// Фрейм плоскости (ссылка на `Frame3`). / The plane frame (a `Frame3` reference).
    pub frame: EntityId,
    /// Вложенный эскиз. / The embedded sketch.
    pub sketch: SketchId,
}

impl WorkPlane {
    /// 2D-точка эскиза → мировые 3D-координаты.
    /// A 2D sketch point → world 3D coordinates.
    ///
    /// # Математика / Math
    /// `p_world = frame(frame_p).apply_point((u, v, 0))` — прямое вложение.
    /// `p_world = frame(frame_p).apply_point((u, v, 0))` — the direct embedding.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn to_3d(&self, p2: Vec2, frame_p: &[f64]) -> Vec3 {
        Frame3::get(frame_p).apply_point(Vec3 {
            x: p2.x,
            y: p2.y,
            z: 0.0,
        })
    }

    /// Мировая 3D-точка → 2D-координаты эскиза (ортогональная проекция).
    /// A world 3D point → 2D sketch coordinates (orthogonal projection).
    ///
    /// # Математика / Math
    /// `p_local = frame⁻¹(p_world)`; возвращаются `(x, y)`, а `z` — знаковое
    /// расстояние от плоскости — отбрасывается.
    /// `p_local = frame⁻¹(p_world)`; `(x, y)` are returned while `z`, the signed
    /// distance from the plane, is discarded.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn to_2d(&self, p3: Vec3, frame_p: &[f64]) -> Vec2 {
        let t = Frame3::get(frame_p);
        let l = t.inverse().apply_point(p3);
        Vec2 { x: l.x, y: l.y }
    }
}

impl Entity for WorkPlane {
    fn kind(&self) -> EntityKind {
        EntityKind::WorkPlane
    }

    /// Собственных параметров нет: их несёт ссылочный фрейм.
    /// No own parameters: the referenced frame carries them.
    fn param_count(&self) -> usize {
        0
    }

    fn dof(&self) -> usize {
        0
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Рабочая плоскость не требует ренормализации собственных параметров.
    /// A work plane needs no renormalization of own parameters.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Пустой бокс: фрейм неизвестен без `Model`.
    /// An empty box: the frame is unknown without `Model`.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::{SketchTag, WorkPlane};
    use crate::entity::{Entity, EntityKind};
    use core::f64::consts::FRAC_PI_2;
    use ogcs_core::{Arena, EntityTag, TAU_RELATIVE};
    use ogcs_math::{Vec2, Vec3};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn close3(a: Vec3, b: Vec3) -> bool {
        close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z)
    }

    fn make_plane() -> WorkPlane {
        let mut ea = Arena::<EntityTag>::new();
        let mut sa = Arena::<SketchTag>::new();
        WorkPlane {
            frame: ea.insert(EntityTag),
            sketch: sa.insert(SketchTag),
        }
    }

    #[test]
    fn workplane_to_3d_of_identity_frame_is_embedding() {
        let w = make_plane();
        let v = w.to_3d(Vec2 { x: 1.0, y: 2.0 }, &[0.0; 6]);
        assert!(close3(
            v,
            Vec3 {
                x: 1.0,
                y: 2.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn workplane_to_3d_applies_frame_translation() {
        let w = make_plane();
        let v = w.to_3d(Vec2 { x: 1.0, y: 1.0 }, &[5.0, 6.0, 7.0, 0.0, 0.0, 0.0]);
        assert!(close3(
            v,
            Vec3 {
                x: 6.0,
                y: 7.0,
                z: 7.0
            }
        ));
    }

    #[test]
    fn workplane_to_3d_applies_frame_rotation() {
        let w = make_plane();
        let frame_p = [0.0, 0.0, 0.0, 0.0, 0.0, FRAC_PI_2];
        let v = w.to_3d(Vec2 { x: 1.0, y: 0.0 }, &frame_p);
        assert!(close3(
            v,
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn workplane_to_2d_is_projection_onto_plane() {
        let w = make_plane();
        let v = w.to_2d(
            Vec3 {
                x: 1.0,
                y: 2.0,
                z: 9.0,
            },
            &[0.0; 6],
        );
        assert!(close(v.x, 1.0));
        assert!(close(v.y, 2.0));
    }

    #[test]
    fn workplane_roundtrip_preserves_sketch_point() {
        let w = make_plane();
        let frame_p = [1.0, -2.0, 3.0, 0.3, -0.4, 0.5];
        let p2 = Vec2 { x: 4.0, y: -1.5 };
        let back = w.to_2d(w.to_3d(p2, &frame_p), &frame_p);
        assert!(close(back.x, p2.x));
        assert!(close(back.y, p2.y));
    }

    #[test]
    fn workplane_roundtrip_with_translation() {
        let w = make_plane();
        let frame_p = [10.0, 20.0, 30.0, 0.0, 0.0, FRAC_PI_2];
        let p2 = Vec2 { x: 2.0, y: 3.0 };
        let back = w.to_2d(w.to_3d(p2, &frame_p), &frame_p);
        assert!(close(back.x, p2.x));
        assert!(close(back.y, p2.y));
    }

    #[test]
    fn workplane_param_count_and_dof_are_zero() {
        let w = make_plane();
        assert_eq!(w.param_count(), 0);
        assert_eq!(w.dof(), 0);
        assert_eq!(w.kind(), EntityKind::WorkPlane);
    }

    #[test]
    fn workplane_has_no_internal_residuals() {
        let w = make_plane();
        let mut r = [3.0; 1];
        assert_eq!(w.internal_residuals(&[], &mut r), 0);
        assert!(close(r[0], 3.0));
    }

    #[test]
    fn workplane_normalize_is_idempotent() {
        let w = make_plane();
        let mut p: [f64; 0] = [];
        w.normalize(&mut p);
        assert_eq!(p.len(), 0);
    }

    #[test]
    fn workplane_bbox_is_empty_by_design() {
        let w = make_plane();
        let b = w.bbox(&[]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn workplane_sketch_id_is_usable() {
        let mut ea = Arena::<EntityTag>::new();
        let mut sa = Arena::<SketchTag>::new();
        let sketch = sa.insert(SketchTag);
        let w = WorkPlane {
            frame: ea.insert(EntityTag),
            sketch,
        };
        assert!(sa.contains(w.sketch));
        let other = sa.insert(SketchTag);
        assert_ne!(w.sketch, other);
    }

    #[test]
    fn workplane_as_any_downcasts() {
        let w = make_plane();
        let e: &dyn Entity = &w;
        assert!(e.as_any().downcast_ref::<WorkPlane>().is_some());
    }
}
