// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/body.rs
// Назначение: жёсткое тело — фрейм и привязанная геометрия, собственных DOF нет.
// Purpose   : a rigid body — a frame and attached geometry, with no own DOF.
//
// Математика: MATH.md §2 (Body: ссылка на frame, 0 собственных DOF),
//             §7 (повороты), §14 (3D тело = 6 DOF через фрейм)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::d3::frame::Frame3;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::EntityId;
use ogcs_math::Vec3;

/// Жёсткое тело: фрейм и привязанная геометрия.
/// A rigid body: a frame and attached geometry.
///
/// # Математика / Math
/// `MATH.md` §2: `Body | ссылка на frame | 0 собственных`. Все шесть степеней
/// свободы тела живут в его фрейме (`Frame3`); привязанная геометрия движется
/// вместе с ним.
/// `MATH.md` §2: `Body | reference to frame | 0 own`. All six body DOF live in
/// its frame (`Frame3`); the attached geometry moves with it.
///
/// # Единицы / Units
/// Ссылки безразмерные; локальные координаты — внутренние единицы длины.
/// References are dimensionless; local coordinates are internal length units.
///
/// # Ограничения / Limitations
/// Габариты привязанной геометрии неизвестны без `Model` (D-008); `bbox` пуст.
/// The attached geometry bounds are unknown without `Model` (D-008); `bbox` is empty.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Body {
    /// Фрейм тела (ссылка на `Frame3`). / The body frame (a `Frame3` reference).
    pub frame: EntityId,
    /// Привязанная геометрия. / The attached geometry.
    pub attached: Vec<EntityId>,
}

impl Body {
    /// Мировые координаты локальной точки тела при параметрах фрейма `p`.
    /// World coordinates of a body-local point at frame parameters `p`.
    ///
    /// # Математика / Math
    /// `MATH.md` §7: `p_world = frame(p).apply_point(local)`.
    /// `MATH.md` §7: `p_world = frame(p).apply_point(local)`.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    ///
    /// # Вырождения / Degeneracies
    /// Неконечный поворот фрейма даёт тождественный поворот (`Frame3::get`).
    /// A non-finite frame rotation yields the identity rotation (`Frame3::get`).
    pub fn world_point(&self, local: Vec3, p: &[f64]) -> Vec3 {
        Frame3::get(p).apply_point(local)
    }
}

impl Entity for Body {
    fn kind(&self) -> EntityKind {
        EntityKind::Body
    }

    /// Собственных параметров нет: они у фрейма.
    /// No own parameters: they belong to the frame.
    fn param_count(&self) -> usize {
        0
    }

    /// Собственных степеней свободы нет (все — у фрейма).
    /// No own degrees of freedom (they all live in the frame).
    fn dof(&self) -> usize {
        0
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Тело не требует ренормализации собственных параметров.
    /// A body needs no renormalization of own parameters.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Пустой бокс: габариты привязанной геометрии неизвестны без `Model`.
    /// An empty box: attached geometry bounds are unknown without `Model`.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Body;
    use crate::d3::frame::Frame3;
    use crate::entity::{Entity, EntityKind};
    use core::f64::consts::FRAC_PI_2;
    use ogcs_core::{Arena, EntityTag, TAU_RELATIVE};
    use ogcs_math::Vec3;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn close_vec(a: Vec3, b: Vec3) -> bool {
        close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z)
    }

    fn make_body() -> Body {
        let mut arena = Arena::<EntityTag>::new();
        Body {
            frame: arena.insert(EntityTag),
            attached: vec![arena.insert(EntityTag)],
        }
    }

    #[test]
    fn body_param_count_and_dof_are_zero() {
        let b = make_body();
        assert_eq!(b.param_count(), 0);
        assert_eq!(b.dof(), 0);
        assert_eq!(b.kind(), EntityKind::Body);
    }

    #[test]
    fn body_world_point_of_identity_frame_is_local() {
        let b = make_body();
        let local = Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        };
        let w = b.world_point(local, &[0.0; 6]);
        assert!(close_vec(w, local));
    }

    #[test]
    fn body_world_point_applies_frame_translation() {
        let b = make_body();
        let w = b.world_point(Vec3::default(), &[5.0, -1.0, 2.0, 0.0, 0.0, 0.0]);
        assert!(close_vec(
            w,
            Vec3 {
                x: 5.0,
                y: -1.0,
                z: 2.0
            }
        ));
    }

    #[test]
    fn body_world_point_applies_frame_rotation() {
        let b = make_body();
        let p = [0.0, 0.0, 0.0, 0.0, 0.0, FRAC_PI_2];
        let w = b.world_point(
            Vec3 {
                x: 1.0,
                y: 0.0,
                z: 0.0,
            },
            &p,
        );
        assert!(close_vec(
            w,
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn body_world_point_matches_frame_get() {
        let b = make_body();
        let p = [1.0, 2.0, 3.0, 0.1, -0.2, 0.3];
        let local = Vec3 {
            x: -1.0,
            y: 0.5,
            z: 2.0,
        };
        let want = Frame3::get(&p).apply_point(local);
        assert!(close_vec(b.world_point(local, &p), want));
    }

    #[test]
    fn body_has_no_internal_residuals() {
        let b = make_body();
        let mut r = [3.0; 1];
        assert_eq!(b.internal_residuals(&[], &mut r), 0);
        assert!(close(r[0], 3.0));
    }

    #[test]
    fn body_normalize_is_idempotent() {
        let b = make_body();
        let mut p: [f64; 0] = [];
        b.normalize(&mut p);
        assert_eq!(p.len(), 0);
    }

    #[test]
    fn body_bbox_is_empty_by_design() {
        let b = make_body();
        let bb = b.bbox(&[]);
        assert!(close(bb.diagonal(), 0.0));
    }

    #[test]
    fn body_fields_are_accessible() {
        let b = make_body();
        let _ = b.frame;
        assert_eq!(b.attached.len(), 1);
    }

    #[test]
    fn body_as_any_downcasts() {
        let b = make_body();
        let e: &dyn Entity = &b;
        assert!(e.as_any().downcast_ref::<Body>().is_some());
    }
}
