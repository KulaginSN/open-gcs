// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/sketch.rs
// Назначение: 2D-эскиз на плоскости — список сущностей и ограничений.
// Purpose   : a 2D sketch on a plane — lists of entities and constraints.
//
// Математика: MATH.md §2 (2D-эскиз вкладывается в 3D через плоскость-frame)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::{ConstraintId, EntityId};

/// Эскиз: плоскость размещения и принадлежащие ему сущности и ограничения.
/// A sketch: its placement plane and the entities and constraints belonging to it.
///
/// # Детерминизм / Determinism
/// Списки хранятся в порядке добавления; обход — в этом порядке.
/// Lists are kept in insertion order; iteration follows that order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Sketch {
    /// Сущность-плоскость эскиза. / The sketch's plane entity.
    pub plane: EntityId,
    /// Сущности эскиза. / Sketch entities.
    pub entities: Vec<EntityId>,
    /// Ограничения эскиза. / Sketch constraints.
    pub constraints: Vec<ConstraintId>,
}

#[cfg(test)]
mod tests {
    use super::Sketch;
    use ogcs_core::{Arena, ConstraintTag, EntityTag};

    #[test]
    fn sketch_default_is_empty() {
        let s = Sketch::default();
        assert!(s.entities.is_empty());
        assert!(s.constraints.is_empty());
    }

    #[test]
    fn sketch_holds_plane_and_members() {
        let mut ea: Arena<EntityTag> = Arena::new();
        let mut ca: Arena<ConstraintTag> = Arena::new();
        let plane = ea.insert(EntityTag);
        let point = ea.insert(EntityTag);
        let fix = ca.insert(ConstraintTag);
        let s = Sketch {
            plane,
            entities: vec![point],
            constraints: vec![fix],
        };
        assert_eq!(s.plane, plane);
        assert_eq!(s.entities, vec![point]);
        assert_eq!(s.constraints, vec![fix]);
        assert_eq!(s.clone(), s);
    }
}
