// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/transform/transform2d.rs
// Назначение: жёсткое преобразование плоскости как данные (поворот + перенос).
// Purpose   : rigid plane transform as data (rotation + translation).
//
// Математика: MATH.md §0 (обозначения), §15 (аналитические шаблоны 2D)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::transform::rotation2d::Rot2;
use crate::vector::vec2::Vec2;

/// Жёсткое преобразование плоскости: `p' = rot·p + trans`.
/// Rigid plane transform: `p' = rot·p + trans`.
///
/// Контракт задаёт только состав полей; методов у типа нет и они не добавляются.
/// The contract fixes only the field layout; the type has no methods and none
/// are added.
///
/// # Математика / Math
/// `MATH.md` §15: аналитические шаблоны 2D оперируют поворотом и переносом.
/// `MATH.md` §15: 2D analytic templates operate on a rotation and a translation.
///
/// # Единицы / Units
/// `trans` — внутренние безразмерные единицы длины; угол — радианы.
/// `trans` is in internal dimensionless length units; the angle is in radians.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Transform2 {
    /// Поворот плоскости. / The plane rotation.
    pub rot: Rot2,
    /// Перенос. / The translation.
    pub trans: Vec2,
}

impl Transform2 {
    /// Тождественное преобразование (нулевой поворот и перенос).
    /// The identity transform (zero rotation and translation).
    ///
    /// # Математика / Math
    /// `MATH.md` §7: нейтральный элемент группы движений плоскости.
    /// `MATH.md` §7: the neutral element of the plane motion group.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn identity() -> Self {
        Self::default()
    }
}

#[cfg(test)]
mod tests {
    use super::Transform2;
    use crate::transform::rotation2d::Rot2;
    use crate::vector::vec2::Vec2;
    use core::f64::consts::PI;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn transform2_default_is_identity() {
        let t = Transform2::default();
        assert_eq!(t.rot, Rot2::default());
        assert_eq!(t.trans, Vec2::default());
    }

    #[test]
    fn transform2_identity_equals_default_and_is_neutral() {
        let t = Transform2::identity();
        assert_eq!(t, Transform2::default());
        assert!(close(t.rot.angle(), 0.0));
        assert!(close(t.trans.x, 0.0));
        assert!(close(t.trans.y, 0.0));
    }

    #[test]
    fn transform2_fields_are_assignable() {
        let mut t = Transform2::default();
        t.rot = Rot2::from_angle(0.5);
        t.trans = Vec2 { x: 1.0, y: -2.0 };
        assert!(close(t.rot.angle(), 0.5));
        assert!(close(t.trans.x, 1.0));
        assert!(close(t.trans.y, -2.0));
    }

    #[test]
    fn transform2_is_copy() {
        let a = Transform2 {
            rot: Rot2::from_angle(0.25),
            trans: Vec2 { x: 3.0, y: 4.0 },
        };
        let b = a;
        assert_eq!(a, b);
    }

    #[test]
    fn transform2_rotation_then_translation_matches_manual_formula() {
        let t = Transform2 {
            rot: Rot2::from_angle(PI / 2.0),
            trans: Vec2 { x: 1.0, y: 2.0 },
        };
        let p = Vec2 { x: 1.0, y: 0.0 };
        let got = t.rot.apply(p) + t.trans;
        assert!(close(got.x, 1.0));
        assert!(close(got.y, 3.0));
    }
}
