// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/transform/rotation2d.rs
// Назначение: поворот плоскости как пара (cos, sin) — без тригонометрии в горячем цикле.
// Purpose   : plane rotation as a (cos, sin) pair — no trigonometry in hot loops.
//
// Математика: MATH.md §3 (углы через atan2), §7 (нормировка после шага), §8 (wrap_pi)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use crate::robust::angles::atan2_robust;
use crate::vector::vec2::Vec2;

/// Поворот плоскости, хранимый как `(cos, sin)` — без вызовов тригонометрии
/// при применении и композиции.
/// Plane rotation stored as `(cos, sin)` — no trigonometric calls when applying
/// or composing.
///
/// # Математика / Math
/// `MATH.md` §3: угол восстанавливается через `atan2(sin, cos)`, не `acos`.
/// `MATH.md` §3: the angle is recovered via `atan2(sin, cos)`, not `acos`.
///
/// # Единицы / Units
/// Углы в радианах; компоненты безразмерные.
/// Angles in radians; the components are dimensionless.
///
/// # Ошибки / Errors
/// Паник нет. Вырожденная пара `(0, 0)` даёт угол 0 через `atan2_robust`.
/// No panics. The degenerate pair `(0, 0)` yields angle 0 via `atan2_robust`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rot2 {
    /// Косинус угла поворота. / Cosine of the rotation angle.
    pub cos: f64,
    /// Синус угла поворота. / Sine of the rotation angle.
    pub sin: f64,
}

impl Rot2 {
    /// Поворот на угол `a` (радианы). / Rotation by angle `a` (radians).
    #[inline]
    pub fn from_angle(a: f64) -> Self {
        Self {
            cos: libm::cos(a),
            sin: libm::sin(a),
        }
    }

    /// Угол поворота в `(−π, π]` через `atan2(sin, cos)`.
    /// Rotation angle in `(−π, π]` via `atan2(sin, cos)`.
    #[inline]
    pub fn angle(self) -> f64 {
        atan2_robust(self.sin, self.cos)
    }

    /// Применяет поворот к вектору: `R·v`.
    /// Applies the rotation to a vector: `R·v`.
    #[inline]
    pub fn apply(self, v: Vec2) -> Vec2 {
        Vec2 {
            x: self.cos * v.x - self.sin * v.y,
            y: self.sin * v.x + self.cos * v.y,
        }
    }

    /// Композиция `self ∘ o`: сначала `o`, затем `self` (сложение углов).
    /// Composition `self ∘ o`: first `o`, then `self` (angle addition).
    #[inline]
    pub fn compose(self, o: Self) -> Self {
        Self {
            cos: self.cos * o.cos - self.sin * o.sin,
            sin: self.sin * o.cos + self.cos * o.sin,
        }
    }
}

impl Default for Rot2 {
    /// Тождественный поворот `(1, 0)`. / The identity rotation `(1, 0)`.
    fn default() -> Self {
        Self { cos: 1.0, sin: 0.0 }
    }
}

#[cfg(test)]
mod tests {
    use super::Rot2;
    use crate::vector::vec2::Vec2;
    use core::f64::consts::PI;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn rot2_from_zero_angle_is_identity() {
        let r = Rot2::from_angle(0.0);
        assert!(close(r.cos, 1.0));
        assert!(close(r.sin, 0.0));
        assert_eq!(r, Rot2::default());
    }

    #[test]
    fn rot2_angle_roundtrips_through_from_angle() {
        for a in [0.0f64, 0.3, -1.2, 2.5, -3.0] {
            assert!(close(Rot2::from_angle(a).angle(), a));
        }
    }

    #[test]
    fn rot2_apply_rotates_basis_vector_by_quarter_turn() {
        let r = Rot2::from_angle(PI / 2.0);
        let v = r.apply(Vec2 { x: 1.0, y: 0.0 });
        assert!(close(v.x, 0.0));
        assert!(close(v.y, 1.0));
    }

    #[test]
    fn rot2_apply_preserves_norm() {
        let v = Vec2 { x: 3.0, y: -4.0 };
        let r = Rot2::from_angle(0.7);
        assert!(close(r.apply(v).norm(), v.norm()));
    }

    #[test]
    fn rot2_compose_adds_angles() {
        let a = Rot2::from_angle(0.4);
        let b = Rot2::from_angle(-1.1);
        let c = a.compose(b);
        assert!(close(c.angle(), -0.7));
    }

    #[test]
    fn rot2_compose_matches_sequential_application() {
        let a = Rot2::from_angle(0.9);
        let b = Rot2::from_angle(0.35);
        let v = Vec2 { x: -2.0, y: 1.5 };
        let seq = a.apply(b.apply(v));
        let comp = a.compose(b).apply(v);
        assert!(close(comp.x, seq.x));
        assert!(close(comp.y, seq.y));
    }

    #[test]
    fn rot2_default_apply_is_identity_map() {
        let v = Vec2 { x: -1.25, y: 7.0 };
        assert_eq!(Rot2::default().apply(v), v);
    }

    #[test]
    fn rot2_degenerate_pair_has_zero_angle() {
        let r = Rot2 { cos: 0.0, sin: 0.0 };
        assert!(close(r.angle(), 0.0));
    }
}
