// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/torus.rs
// Назначение: тор — ссылка на фрейм и параметры большого и малого радиусов.
// Purpose   : a torus — a frame reference and major/minor radius parameters.
//
// Математика: MATH.md §2 (Torus: frame 6 + R + r → 8 DOF), §7 (ЛСК)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::{EntityId, ParamId};

/// Тор: фрейм несёт положение и ориентацию, радиусы — собственные параметры.
/// A torus: the frame carries position and orientation, the radii are own parameters.
///
/// # Математика / Math
/// `MATH.md` §2: `Torus | frame 6 + R + r | 8`. Фрейм живёт в ссылочном `Frame3`
/// (6 параметров); собственные параметры — большой радиус `R` и малый радиус `r`.
/// `MATH.md` §2: `Torus | frame 6 + R + r | 8`. The frame lives in the referenced
/// `Frame3` (6 parameters); the own parameters are the major radius `R` and the
/// minor radius `r`.
///
/// # Единицы / Units
/// Радиусы — безразмерные внутренние единицы длины.
/// The radii are in dimensionless internal length units.
///
/// # Ограничения / Limitations
/// `SurfaceEval` не реализуется: фрейм требуется развернуть из ссылки, что
/// невозможно без `Model` (D-008).
/// `SurfaceEval` is not implemented: the frame must be resolved from the
/// reference, which is impossible without `Model` (D-008).
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, PartialEq)]
pub struct Torus {
    /// Фрейм тора (ссылка на `Frame3`). / The torus frame (a `Frame3` reference).
    pub frame: EntityId,
    /// Параметр большого радиуса `R`. / The major radius parameter `R`.
    pub major: ParamId,
    /// Параметр малого радиуса `r`. / The minor radius parameter `r`.
    pub minor: ParamId,
}

impl Torus {
    /// Индекс большого радиуса. / Index of the major radius.
    const MAJOR: usize = 0;
    /// Индекс малого радиуса. / Index of the minor radius.
    const MINOR: usize = 1;
}

impl Entity for Torus {
    fn kind(&self) -> EntityKind {
        EntityKind::Torus
    }

    fn param_count(&self) -> usize {
        2
    }

    fn dof(&self) -> usize {
        2
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Оба радиуса приводятся к неотрицательным (идемпотентно).
    /// Both radii are made non-negative (idempotent).
    ///
    /// # Вырождения / Degeneracies
    /// `r = 0` вырождает тор в окружность; `R = 0` — в сферу радиуса `r`;
    /// детекция — за верхним уровнем.
    /// `r = 0` degenerates the torus into a circle; `R = 0` into a sphere of
    /// radius `r`; detection belongs to the upper level.
    fn normalize(&self, p: &mut [f64]) {
        if let Some(slot) = p.get_mut(Self::MAJOR) {
            *slot = slot.abs();
        }
        if let Some(slot) = p.get_mut(Self::MINOR) {
            *slot = slot.abs();
        }
    }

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
    use super::Torus;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityTag, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_torus() -> Torus {
        let mut ea = Arena::<EntityTag>::new();
        let mut pa = Arena::<ParamTag>::new();
        Torus {
            frame: ea.insert(EntityTag),
            major: pa.insert(ParamTag),
            minor: pa.insert(ParamTag),
        }
    }

    #[test]
    fn torus_param_count_and_dof_are_two_radii() {
        let t = make_torus();
        assert_eq!(t.param_count(), 2);
        assert_eq!(t.dof(), 2);
        assert_eq!(t.kind(), EntityKind::Torus);
    }

    #[test]
    fn torus_has_no_internal_residuals() {
        let t = make_torus();
        let mut r = [1.0; 1];
        assert_eq!(t.internal_residuals(&[5.0, 1.0], &mut r), 0);
        assert!(close(r[0], 1.0));
    }

    #[test]
    fn torus_normalize_makes_radii_non_negative() {
        let t = make_torus();
        let mut p = [-5.0, -1.0];
        t.normalize(&mut p);
        assert!(close(p[0], 5.0));
        assert!(close(p[1], 1.0));
    }

    #[test]
    fn torus_normalize_is_idempotent() {
        let t = make_torus();
        let mut p = [-5.0, 1.5];
        t.normalize(&mut p);
        let once = p;
        t.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn torus_bbox_is_empty_by_design() {
        let t = make_torus();
        let b = t.bbox(&[5.0, 1.0]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn torus_fields_are_accessible() {
        let t = make_torus();
        let _ = t.frame;
        assert_ne!(t.major, t.minor);
    }

    #[test]
    fn torus_as_any_downcasts() {
        let t = make_torus();
        let e: &dyn Entity = &t;
        assert!(e.as_any().downcast_ref::<Torus>().is_some());
        assert!(e
            .as_any()
            .downcast_ref::<crate::d3::sphere::Sphere>()
            .is_none());
    }
}
