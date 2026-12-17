// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/vector/vec3.rs
// Назначение: вектор пространства на стеке — dot, cross, норма, направление.
// Purpose   : stack-allocated space vector — dot, cross, norm, direction.
//
// Математика: MATH.md §0 (обозначения), §5 (базис дополнения), §7 (повороты)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use core::ops::{Add, Mul, Neg, Sub};
use ogcs_core::EPS_GUARD;

/// Вектор пространства во внутренних безразмерных единицах.
/// Space vector in internal dimensionless units.
///
/// # Математика / Math
/// `MATH.md` §5: направления выравниваются двумя невязками через базис
/// дополнения, а не тремя компонентами `cross`.
/// `MATH.md` §5: directions are aligned by two residuals via a complement
/// basis, not by the three components of `cross`.
///
/// # Единицы / Units
/// Безразмерные внутренние; углы — радианы. / Dimensionless; angles in radians.
///
/// # Ошибки / Errors
/// Паник нет; `normalized` возвращает `None` при вырождении.
/// No panics; `normalized` returns `None` on degeneracy.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Vec3 {
    /// Координата x. / The x coordinate.
    pub x: f64,
    /// Координата y. / The y coordinate.
    pub y: f64,
    /// Координата z. / The z coordinate.
    pub z: f64,
}

impl Vec3 {
    /// Конструктор по координатам. / Constructor from coordinates.
    #[inline]
    pub fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Скалярное произведение. / Dot product.
    #[inline]
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    /// Векторное произведение (правило правой руки).
    /// Cross product (right-hand rule).
    #[inline]
    pub fn cross(self, o: Self) -> Self {
        Self {
            x: self.y * o.z - self.z * o.y,
            y: self.z * o.x - self.x * o.z,
            z: self.x * o.y - self.y * o.x,
        }
    }

    /// Евклидова норма через вложенный `hypot` (устойчиво к масштабу).
    /// Euclidean norm via nested `hypot` (scale-robust).
    #[inline]
    pub fn norm(self) -> f64 {
        libm::hypot(libm::hypot(self.x, self.y), self.z)
    }

    /// Единичное направление либо `None` при вырождении.
    /// Unit direction, or `None` on degeneracy.
    ///
    /// # Ошибки / Errors
    /// `None`, если норма не конечна или `≤ EPS_GUARD`; геометрический порог
    /// `ε_lin` — забота вызывающего (`MATH.md` §4, §5).
    /// `None` if the norm is non-finite or `≤ EPS_GUARD`; the geometric
    /// threshold `ε_lin` belongs to the caller (`MATH.md` §4, §5).
    pub fn normalized(self) -> Option<Self> {
        let n = self.norm();
        if !n.is_finite() || n <= EPS_GUARD {
            return None;
        }
        Some(Self {
            x: self.x / n,
            y: self.y / n,
            z: self.z / n,
        })
    }
}

// Покомпонентная арифметика для формул MATH.md §0, §5, §7.
// Component-wise arithmetic for the MATH.md §0, §5, §7 formulas.
impl Add for Vec3 {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        Self {
            x: self.x + o.x,
            y: self.y + o.y,
            z: self.z + o.z,
        }
    }
}

impl Sub for Vec3 {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self {
            x: self.x - o.x,
            y: self.y - o.y,
            z: self.z - o.z,
        }
    }
}

impl Neg for Vec3 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self {
            x: -self.x,
            y: -self.y,
            z: -self.z,
        }
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    #[inline]
    fn mul(self, k: f64) -> Self {
        Self {
            x: self.x * k,
            y: self.y * k,
            z: self.z * k,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Vec3;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn vec3_dot_matches_component_formula() {
        let a = Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        };
        let b = Vec3 {
            x: -1.0,
            y: 0.5,
            z: 2.0,
        };
        assert!(close(a.dot(b), 6.0));
    }

    #[test]
    fn vec3_cross_of_basis_is_right_handed() {
        let x = Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        };
        let y = Vec3 {
            x: 0.0,
            y: 1.0,
            z: 0.0,
        };
        let z = x.cross(y);
        assert!(close(z.z, 1.0));
        assert!(close(z.x, 0.0));
        assert!(close(z.y, 0.0));
    }

    #[test]
    fn vec3_cross_is_orthogonal_to_arguments() {
        let a = Vec3 {
            x: 1.0,
            y: 2.0,
            z: -3.0,
        };
        let b = Vec3 {
            x: 0.5,
            y: -1.0,
            z: 2.0,
        };
        let c = a.cross(b);
        assert!(close(a.dot(c), 0.0));
        assert!(close(b.dot(c), 0.0));
    }

    #[test]
    fn vec3_norm_of_unit_axes_is_one() {
        assert!(close(
            Vec3 {
                x: 0.0,
                y: 0.0,
                z: -1.0
            }
            .norm(),
            1.0
        ));
        assert!(close(
            Vec3 {
                x: 2.0,
                y: 3.0,
                z: 6.0
            }
            .norm(),
            7.0
        ));
    }

    #[test]
    fn vec3_norm_avoids_overflow() {
        let v = Vec3 {
            x: 1.0e200,
            y: 1.0e200,
            z: 1.0e200,
        };
        assert!(v.norm().is_finite());
    }

    #[test]
    fn vec3_normalized_has_unit_length() {
        let v = Vec3 {
            x: 2.0,
            y: -3.0,
            z: 6.0,
        };
        let u = v.normalized();
        assert!(u.is_some());
        if let Some(u) = u {
            assert!(close(u.norm(), 1.0));
        }
    }

    #[test]
    fn vec3_normalized_zero_returns_none() {
        assert!(Vec3::default().normalized().is_none());
        assert!(Vec3 {
            x: 0.0,
            y: f64::INFINITY,
            z: 0.0
        }
        .normalized()
        .is_none());
    }

    #[test]
    fn vec3_operators_match_component_arithmetic() {
        let a = Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        };
        let b = Vec3 {
            x: 0.5,
            y: 1.0,
            z: -1.0,
        };
        assert_eq!(
            a + b,
            Vec3 {
                x: 1.5,
                y: 3.0,
                z: 2.0
            }
        );
        assert_eq!(
            a - b,
            Vec3 {
                x: 0.5,
                y: 1.0,
                z: 4.0
            }
        );
        assert_eq!(
            -a,
            Vec3 {
                x: -1.0,
                y: -2.0,
                z: -3.0
            }
        );
        assert_eq!(
            b * 2.0,
            Vec3 {
                x: 1.0,
                y: 2.0,
                z: -2.0
            }
        );
    }
}
