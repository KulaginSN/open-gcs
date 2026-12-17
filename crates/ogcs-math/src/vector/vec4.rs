// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/vector/vec4.rs
// Назначение: четырёхкомпонентный вектор на стеке (однородные координаты, ленты SIMD).
// Purpose   : stack-allocated four-component vector (homogeneous coords, SIMD lanes).
//
// Математика: MATH.md §0 (обозначения), §15 (Horn: 4-вектор кватерниона)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use core::ops::{Add, Mul, Neg, Sub};
use ogcs_core::EPS_GUARD;

/// Четырёхкомпонентный вектор; состав полей не задан контрактом и принят
/// минимально работоспособным (D-018): декартовы `x, y, z` и `w`.
/// Four-component vector; the field layout is not fixed by the contract and is
/// taken minimal-workable (D-018): Cartesian `x, y, z` plus `w`.
///
/// # Математика / Math
/// `MATH.md` §15 (Horn): собственный вектор 4×4 — кватернион поворота.
/// `MATH.md` §15 (Horn): an eigenvector of a 4×4 matrix is a rotation quaternion.
///
/// # Единицы / Units
/// Безразмерные внутренние. / Dimensionless internally.
///
/// # Ошибки / Errors
/// Паник нет; `normalized` возвращает `None` при вырождении.
/// No panics; `normalized` returns `None` on degeneracy.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Vec4 {
    /// Координата x. / The x coordinate.
    pub x: f64,
    /// Координата y. / The y coordinate.
    pub y: f64,
    /// Координата z. / The z coordinate.
    pub z: f64,
    /// Четвёртая компонента (однородная/скалярная).
    /// The fourth component (homogeneous/scalar).
    pub w: f64,
}

impl Vec4 {
    /// Скалярное произведение четырёх компонент.
    /// Dot product of the four components.
    #[inline]
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z + self.w * o.w
    }

    /// Евклидова норма через вложенный `hypot`.
    /// Euclidean norm via nested `hypot`.
    #[inline]
    pub fn norm(self) -> f64 {
        libm::hypot(libm::hypot(self.x, self.y), libm::hypot(self.z, self.w))
    }

    /// Единичный вектор либо `None` при вырождении.
    /// Unit vector, or `None` on degeneracy.
    ///
    /// # Ошибки / Errors
    /// `None`, если норма не конечна или `≤ EPS_GUARD`.
    /// `None` if the norm is non-finite or `≤ EPS_GUARD`.
    pub fn normalized(self) -> Option<Self> {
        let n = self.norm();
        if !n.is_finite() || n <= EPS_GUARD {
            return None;
        }
        Some(Self {
            x: self.x / n,
            y: self.y / n,
            z: self.z / n,
            w: self.w / n,
        })
    }
}

// Покомпонентная арифметика. / Component-wise arithmetic.
impl Add for Vec4 {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        Self {
            x: self.x + o.x,
            y: self.y + o.y,
            z: self.z + o.z,
            w: self.w + o.w,
        }
    }
}

impl Sub for Vec4 {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self {
            x: self.x - o.x,
            y: self.y - o.y,
            z: self.z - o.z,
            w: self.w - o.w,
        }
    }
}

impl Neg for Vec4 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self {
            x: -self.x,
            y: -self.y,
            z: -self.z,
            w: -self.w,
        }
    }
}

impl Mul<f64> for Vec4 {
    type Output = Self;
    #[inline]
    fn mul(self, k: f64) -> Self {
        Self {
            x: self.x * k,
            y: self.y * k,
            z: self.z * k,
            w: self.w * k,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Vec4;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn vec4_dot_matches_component_formula() {
        let a = Vec4 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
            w: 4.0,
        };
        let b = Vec4 {
            x: -1.0,
            y: 0.0,
            z: 1.0,
            w: 2.0,
        };
        assert!(close(a.dot(b), 10.0));
    }

    #[test]
    fn vec4_norm_of_ones_is_two() {
        let v = Vec4 {
            x: 1.0,
            y: 1.0,
            z: 1.0,
            w: 1.0,
        };
        assert!(close(v.norm(), 2.0));
    }

    #[test]
    fn vec4_normalized_has_unit_length() {
        let v = Vec4 {
            x: 1.0,
            y: -2.0,
            z: 2.0,
            w: 4.0,
        };
        let u = v.normalized();
        assert!(u.is_some());
        if let Some(u) = u {
            assert!(close(u.norm(), 1.0));
        }
    }

    #[test]
    fn vec4_normalized_zero_returns_none() {
        assert!(Vec4::default().normalized().is_none());
    }

    #[test]
    fn vec4_operators_match_component_arithmetic() {
        let a = Vec4 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
            w: 4.0,
        };
        let b = Vec4 {
            x: 0.5,
            y: 1.0,
            z: 1.5,
            w: 2.0,
        };
        assert_eq!(a - b, b);
        assert_eq!(b + b, a);
        assert_eq!(
            -b,
            Vec4 {
                x: -0.5,
                y: -1.0,
                z: -1.5,
                w: -2.0
            }
        );
        assert_eq!(b * 2.0, a);
    }
}
