// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/vector/vec2.rs
// Назначение: вектор плоскости на стеке — dot, cross, норма, направление, угол.
// Purpose   : stack-allocated plane vector — dot, cross, norm, direction, angle.
//
// Математика: MATH.md §0 (perp, cross), §4 (вырождение направления), §8 (atan2)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use crate::robust::angles::atan2_robust;
use core::ops::{Add, Mul, Neg, Sub};
use ogcs_core::EPS_GUARD;

/// Вектор плоскости во внутренних безразмерных единицах.
/// Plane vector in internal dimensionless units.
///
/// # Математика / Math
/// `MATH.md` §0: `perp(v) = (−v_y, v_x)`, `cross(u,v) = u_x v_y − u_y v_x`.
/// `MATH.md` §0: `perp(v) = (−v_y, v_x)`, `cross(u,v) = u_x v_y − u_y v_x`.
///
/// # Единицы / Units
/// Безразмерные внутренние; конверсия — на границе API (`ogcs-core::units`).
/// Dimensionless internally; conversion happens at the API boundary.
///
/// # Ошибки / Errors
/// Паник нет; вырожденное направление даёт `None` из `normalized`.
/// No panics; a degenerate direction yields `None` from `normalized`.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Vec2 {
    /// Координата x. / The x coordinate.
    pub x: f64,
    /// Координата y. / The y coordinate.
    pub y: f64,
}

impl Vec2 {
    /// Конструктор по координатам. / Constructor from coordinates.
    #[inline]
    pub fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    /// Скалярное произведение `x·o_x + y·o_y`.
    /// Dot product `x·o_x + y·o_y`.
    #[inline]
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y
    }

    /// Псевдоскалярное произведение (z-компонента векторного).
    /// Scalar cross product (the z component of the vector product).
    ///
    /// # Математика / Math
    /// `MATH.md` §0, §4: одна невязка параллельности — `cross(û, v̂)`.
    /// `MATH.md` §0, §4: a single parallelism residual is `cross(û, v̂)`.
    #[inline]
    pub fn cross(self, o: Self) -> f64 {
        self.x * o.y - self.y * o.x
    }

    /// Евклидова норма через `hypot` (без переполнения/потери точности).
    /// Euclidean norm via `hypot` (no overflow or precision loss).
    #[inline]
    pub fn norm(self) -> f64 {
        libm::hypot(self.x, self.y)
    }

    /// Единичное направление либо `None` при вырождении.
    /// Unit direction, or `None` on degeneracy.
    ///
    /// # Ошибки / Errors
    /// `None`, если норма не конечна или `≤ EPS_GUARD` (машинный ноль).
    /// `None` if the norm is non-finite or `≤ EPS_GUARD` (machine zero).
    /// Геометрический порог `ε_lin` проверяет вызывающий (`MATH.md` §4).
    /// The geometric threshold `ε_lin` is checked by the caller (`MATH.md` §4).
    pub fn normalized(self) -> Option<Self> {
        let n = self.norm();
        if !n.is_finite() || n <= EPS_GUARD {
            return None;
        }
        Some(Self {
            x: self.x / n,
            y: self.y / n,
        })
    }

    /// Поворот на +90°: `perp(v) = (−v_y, v_x)`.
    /// Rotation by +90°: `perp(v) = (−v_y, v_x)`.
    #[inline]
    pub fn perp(self) -> Self {
        Self {
            x: -self.y,
            y: self.x,
        }
    }

    /// Полярный угол `atan2(y, x)`; для нулевого вектора — 0.
    /// Polar angle `atan2(y, x)`; zero for the zero vector.
    ///
    /// # Математика / Math
    /// `MATH.md` §8: `atan2_robust(0,0) → 0` (вырождение фиксирует вызывающий).
    /// `MATH.md` §8: `atan2_robust(0,0) → 0` (the caller records the degeneracy).
    #[inline]
    pub fn angle(self) -> f64 {
        atan2_robust(self.y, self.x)
    }
}

// Покомпонентная арифметика: нужна для формул MATH.md §0.
// Component-wise arithmetic: required by the MATH.md §0 formulas.
impl Add for Vec2 {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        Self {
            x: self.x + o.x,
            y: self.y + o.y,
        }
    }
}

impl Sub for Vec2 {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self {
            x: self.x - o.x,
            y: self.y - o.y,
        }
    }
}

impl Neg for Vec2 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self {
            x: -self.x,
            y: -self.y,
        }
    }
}

impl Mul<f64> for Vec2 {
    type Output = Self;
    #[inline]
    fn mul(self, k: f64) -> Self {
        Self {
            x: self.x * k,
            y: self.y * k,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Vec2;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn vec2_dot_matches_component_formula() {
        let a = Vec2 { x: 1.0, y: 2.0 };
        let b = Vec2 { x: -3.0, y: 4.0 };
        assert!(close(a.dot(b), 5.0));
    }

    #[test]
    fn vec2_cross_sign_follows_orientation() {
        let a = Vec2 { x: 1.0, y: 0.0 };
        let b = Vec2 { x: 0.0, y: 1.0 };
        assert!(close(a.cross(b), 1.0));
        assert!(close(b.cross(a), -1.0));
    }

    #[test]
    fn vec2_norm_of_three_four_is_five() {
        assert!(close(Vec2 { x: 3.0, y: 4.0 }.norm(), 5.0));
    }

    #[test]
    fn vec2_norm_avoids_overflow() {
        let v = Vec2 {
            x: 1.0e200,
            y: 1.0e200,
        };
        assert!(v.norm().is_finite());
    }

    #[test]
    fn vec2_normalized_has_unit_length() {
        let v = Vec2 { x: -3.0, y: 4.0 };
        let u = v.normalized();
        assert!(u.is_some());
        if let Some(u) = u {
            assert!(close(u.norm(), 1.0));
        }
    }

    #[test]
    fn vec2_normalized_zero_returns_none() {
        assert!(Vec2::default().normalized().is_none());
        assert!(Vec2 {
            x: f64::NAN,
            y: 0.0
        }
        .normalized()
        .is_none());
    }

    #[test]
    fn vec2_perp_is_orthogonal_counterclockwise() {
        let v = Vec2 { x: 2.0, y: -3.0 };
        let p = v.perp();
        assert!(close(p.x, 3.0));
        assert!(close(p.y, 2.0));
        assert!(close(v.dot(p), 0.0));
        assert!(v.cross(p) > 0.0);
    }

    #[test]
    fn vec2_angle_covers_quadrants() {
        let pi = core::f64::consts::PI;
        assert!(close(Vec2 { x: 1.0, y: 0.0 }.angle(), 0.0));
        assert!(close(Vec2 { x: 0.0, y: 1.0 }.angle(), pi / 2.0));
        assert!(close(Vec2 { x: -1.0, y: 0.0 }.angle(), pi));
        assert!(close(Vec2 { x: 0.0, y: -1.0 }.angle(), -pi / 2.0));
        assert!(close(Vec2::default().angle(), 0.0));
    }

    #[test]
    fn vec2_operators_match_component_arithmetic() {
        let a = Vec2 { x: 1.0, y: 2.0 };
        let b = Vec2 { x: 3.0, y: -1.0 };
        assert_eq!(a + b, Vec2 { x: 4.0, y: 1.0 });
        assert_eq!(a - b, Vec2 { x: -2.0, y: 3.0 });
        assert_eq!(-a, Vec2 { x: -1.0, y: -2.0 });
        assert_eq!(a * 2.0, Vec2 { x: 2.0, y: 4.0 });
    }
}
