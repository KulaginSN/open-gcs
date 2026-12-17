// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/transform/quaternion.rs
// Назначение: единичные кватернионы Гамильтона — поворот, нормировка, slerp, матрица.
// Purpose   : unit Hamilton quaternions — rotation, normalisation, slerp, matrix.
//
// Математика: MATH.md §7 (конвенция Гамильтона, нормировка после шага, slerp),
//             §2 (уравнение нормировки не вводится), §20 (EPS_GUARD, TAU_RELATIVE)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use crate::matrix::mat3::Mat3;
use crate::vector::vec3::Vec3;
use core::ops::Mul;
use ogcs_core::{EPS_GUARD, TAU_RELATIVE};

/// Порог почти-параллельных кватернионов в slerp: `1 − τ_rel` (`MATH.md` §20).
/// Threshold for nearly parallel quaternions in slerp: `1 − τ_rel` (`MATH.md` §20).
const SLERP_LINEAR_DOT: f64 = 1.0 - TAU_RELATIVE;

/// Кватернион Гамильтона `(w, x, y, z)`; повороты хранятся единичными.
/// Hamilton quaternion `(w, x, y, z)`; rotations are stored unit-length.
///
/// # Математика / Math
/// `MATH.md` §7: конвенция Гамильтона, `q ← normalize(exp_so3(δω) ⊗ q)`,
/// `slerp(q₁,q₂,t) = q₁·(q₁⁻¹q₂)^t`. Уравнение нормировки как ограничение
/// не вводится (`MATH.md` §2, D-015).
/// `MATH.md` §7: Hamilton convention, `q ← normalize(exp_so3(δω) ⊗ q)`,
/// `slerp(q₁,q₂,t) = q₁·(q₁⁻¹q₂)^t`. The normalisation equation is never added
/// as a constraint (`MATH.md` §2, D-015).
///
/// # Единицы / Units
/// Компоненты безразмерные, углы в радианах.
/// Dimensionless components, angles in radians.
///
/// # Ошибки / Errors
/// Паник нет: вырожденная ось или нулевая норма дают единичный кватернион.
/// `rotate` ожидает единичный кватернион (нормировка — обязанность вызывающего
/// после каждого шага); `to_matrix` и `slerp` нормируют вход сами.
/// No panics: a degenerate axis or zero norm yields the identity quaternion.
/// `rotate` expects a unit quaternion (normalisation is the caller's duty after
/// each step); `to_matrix` and `slerp` normalise their inputs themselves.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quat {
    /// Скалярная часть `cos(θ/2)`. / Scalar part `cos(θ/2)`.
    pub w: f64,
    /// Векторная часть, x. / Vector part, x.
    pub x: f64,
    /// Векторная часть, y. / Vector part, y.
    pub y: f64,
    /// Векторная часть, z. / Vector part, z.
    pub z: f64,
}

impl Quat {
    /// Тождественный поворот `(1, 0, 0, 0)`. / The identity rotation `(1, 0, 0, 0)`.
    #[inline]
    pub fn identity() -> Self {
        Self {
            w: 1.0,
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }

    /// Кватернион поворота вокруг оси `axis` на угол `a` (радианы).
    /// Rotation quaternion about `axis` by angle `a` (radians).
    ///
    /// # Ошибки / Errors
    /// Вырожденная ось (`|axis| ≤ EPS_GUARD`, NaN) → единичный кватернион.
    /// A degenerate axis (`|axis| ≤ EPS_GUARD`, NaN) → the identity quaternion.
    pub fn from_axis_angle(axis: Vec3, a: f64) -> Self {
        let Some(u) = axis.normalized() else {
            return Self::identity();
        };
        let half = 0.5 * a;
        let s = libm::sin(half);
        Self {
            w: libm::cos(half),
            x: u.x * s,
            y: u.y * s,
            z: u.z * s,
        }
    }

    /// Нормировка к единичной длине; при вырождении — единичный кватернион.
    /// Normalisation to unit length; on degeneracy — the identity quaternion.
    ///
    /// # Математика / Math
    /// `MATH.md` §7: нормировка после каждого шага решает дрейф.
    /// `MATH.md` §7: normalisation after each step addresses drift.
    pub fn normalize(self) -> Self {
        let n = libm::hypot(libm::hypot(self.w, self.x), libm::hypot(self.y, self.z));
        if !n.is_finite() || n <= EPS_GUARD {
            return Self::identity();
        }
        Self {
            w: self.w / n,
            x: self.x / n,
            y: self.y / n,
            z: self.z / n,
        }
    }

    /// Поворот вектора: `v' = v + w·t + q_v × t`, где `t = 2·(q_v × v)`.
    /// Vector rotation: `v' = v + w·t + q_v × t`, where `t = 2·(q_v × v)`.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций и тригонометрии — пригодно для горячего цикла.
    /// O(1), allocation-free and trigonometry-free — suitable for hot loops.
    pub fn rotate(self, v: Vec3) -> Vec3 {
        let qv = Vec3 {
            x: self.x,
            y: self.y,
            z: self.z,
        };
        let t = qv.cross(v) * 2.0;
        v + t * self.w + qv.cross(t)
    }

    /// Сферическая линейная интерполяция по кратчайшей дуге.
    /// Spherical linear interpolation along the shortest arc.
    ///
    /// # Математика / Math
    /// `MATH.md` §7: `slerp(q₁,q₂,t) = q₁·(q₁⁻¹q₂)^t`; при `q₁·q₂ < 0` второй
    /// кватернион меняет знак (двойное накрытие SO(3)).
    /// `MATH.md` §7: `slerp(q₁,q₂,t) = q₁·(q₁⁻¹q₂)^t`; when `q₁·q₂ < 0` the
    /// second quaternion flips sign (the double cover of SO(3)).
    ///
    /// # Вырождения / Degeneracies
    /// Почти параллельные (`dot > 1 − τ_rel`) — линейная смесь с нормировкой.
    /// Nearly parallel (`dot > 1 − τ_rel`) — a normalised linear blend.
    pub fn slerp(a: Self, b: Self, t: f64) -> Self {
        let a = a.normalize();
        let mut b = b.normalize();
        let mut d = a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z;
        if d < 0.0 {
            b = b.negated();
            d = -d;
        }
        if !d.is_finite() || d > SLERP_LINEAR_DOT {
            let blended = Self {
                w: a.w + t * (b.w - a.w),
                x: a.x + t * (b.x - a.x),
                y: a.y + t * (b.y - a.y),
                z: a.z + t * (b.z - a.z),
            };
            return blended.normalize();
        }
        let d = if d > 1.0 { 1.0 } else { d };
        let theta = libm::acos(d);
        let s = libm::sin(theta);
        if !(s > EPS_GUARD) {
            return a;
        }
        let wa = libm::sin((1.0 - t) * theta) / s;
        let wb = libm::sin(t * theta) / s;
        Self {
            w: wa * a.w + wb * b.w,
            x: wa * a.x + wb * b.x,
            y: wa * a.y + wb * b.y,
            z: wa * a.z + wb * b.z,
        }
        .normalize()
    }

    /// Матрица поворота 3×3 (активный поворот, векторы-столбцы).
    /// The 3×3 rotation matrix (active rotation, column vectors).
    ///
    /// # Математика / Math
    /// `MATH.md` §7: стандартное отображение единичного кватерниона в SO(3);
    /// вход нормируется внутри.
    /// `MATH.md` §7: the standard map of a unit quaternion into SO(3); the input
    /// is normalised internally.
    pub fn to_matrix(self) -> Mat3 {
        let q = self.normalize();
        let (w, x, y, z) = (q.w, q.x, q.y, q.z);
        let xx = x * x;
        let yy = y * y;
        let zz = z * z;
        let xy = x * y;
        let xz = x * z;
        let yz = y * z;
        let wx = w * x;
        let wy = w * y;
        let wz = w * z;
        Mat3 {
            m: [
                [1.0 - 2.0 * (yy + zz), 2.0 * (xy - wz), 2.0 * (xz + wy)],
                [2.0 * (xy + wz), 1.0 - 2.0 * (xx + zz), 2.0 * (yz - wx)],
                [2.0 * (xz - wy), 2.0 * (yz + wx), 1.0 - 2.0 * (xx + yy)],
            ],
        }
    }

    /// Кватернион по матрице поворота 3×3 (обратное к [`Quat::to_matrix`]).
    /// The quaternion of a 3×3 rotation matrix (inverse of [`Quat::to_matrix`]).
    ///
    /// # Математика / Math
    /// `MATH.md` §7: алгоритм Шеппарда по следу и наибольшему диагональному
    /// элементу; результат нормируется.
    /// `MATH.md` §7: Shepperd's algorithm by the trace and the largest diagonal
    /// element; the result is normalised.
    ///
    /// # Вырождения / Degeneracies
    /// Нулевой след и нулевая норма → единичный кватернион.
    /// Zero trace and zero norm yield the identity quaternion.
    pub fn from_matrix(m: Mat3) -> Self {
        let a = m.m;
        let tr = a[0][0] + a[1][1] + a[2][2];
        let q = if tr > 0.0 {
            let s = libm::sqrt((tr + 1.0).max(0.0)) * 2.0;
            Self {
                w: 0.25 * s,
                x: (a[2][1] - a[1][2]) / s,
                y: (a[0][2] - a[2][0]) / s,
                z: (a[1][0] - a[0][1]) / s,
            }
        } else if a[0][0] > a[1][1] && a[0][0] > a[2][2] {
            let s = libm::sqrt((1.0 + a[0][0] - a[1][1] - a[2][2]).max(0.0)) * 2.0;
            Self {
                w: (a[2][1] - a[1][2]) / s,
                x: 0.25 * s,
                y: (a[0][1] + a[1][0]) / s,
                z: (a[0][2] + a[2][0]) / s,
            }
        } else if a[1][1] > a[2][2] {
            let s = libm::sqrt((1.0 + a[1][1] - a[0][0] - a[2][2]).max(0.0)) * 2.0;
            Self {
                w: (a[0][2] - a[2][0]) / s,
                x: (a[0][1] + a[1][0]) / s,
                y: 0.25 * s,
                z: (a[1][2] + a[2][1]) / s,
            }
        } else {
            let s = libm::sqrt((1.0 + a[2][2] - a[0][0] - a[1][1]).max(0.0)) * 2.0;
            Self {
                w: (a[1][0] - a[0][1]) / s,
                x: (a[0][2] + a[2][0]) / s,
                y: (a[1][2] + a[2][1]) / s,
                z: 0.25 * s,
            }
        };
        q.normalize()
    }

    /// Смена знака всех компонент (тот же поворот, другое накрытие).
    /// Negates all components (same rotation, the other cover element).
    fn negated(self) -> Self {
        Self {
            w: -self.w,
            x: -self.x,
            y: -self.y,
            z: -self.z,
        }
    }
}

impl Default for Quat {
    /// Тождественный поворот. / The identity rotation.
    fn default() -> Self {
        Self::identity()
    }
}

// Произведение Гамильтона: композиция поворотов (self ∘ o).
// Hamilton product: rotation composition (self ∘ o).
impl Mul for Quat {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self {
            w: self.w * o.w - self.x * o.x - self.y * o.y - self.z * o.z,
            x: self.w * o.x + self.x * o.w + self.y * o.z - self.z * o.y,
            y: self.w * o.y - self.x * o.z + self.y * o.w + self.z * o.x,
            z: self.w * o.z + self.x * o.y - self.y * o.x + self.z * o.w,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Quat;
    use crate::vector::vec3::Vec3;
    use core::f64::consts::PI;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn close_vec(a: Vec3, b: Vec3) -> bool {
        close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z)
    }

    fn axis_z() -> Vec3 {
        Vec3 {
            x: 0.0,
            y: 0.0,
            z: 1.0,
        }
    }

    #[test]
    fn quat_identity_rotates_vector_to_itself() {
        let v = Vec3 {
            x: 1.0,
            y: -2.0,
            z: 3.0,
        };
        assert!(close_vec(Quat::identity().rotate(v), v));
        assert_eq!(Quat::default(), Quat::identity());
    }

    #[test]
    fn quat_from_axis_angle_quarter_turn_maps_x_to_y() {
        let q = Quat::from_axis_angle(axis_z(), PI / 2.0);
        let got = q.rotate(Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        });
        assert!(close_vec(
            got,
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn quat_from_axis_angle_with_degenerate_axis_is_identity() {
        let q = Quat::from_axis_angle(Vec3::default(), 1.0);
        assert_eq!(q, Quat::identity());
        let nan = Quat::from_axis_angle(
            Vec3 {
                x: f64::NAN,
                y: 0.0,
                z: 0.0,
            },
            1.0,
        );
        assert_eq!(nan, Quat::identity());
    }

    #[test]
    fn quat_normalize_restores_unit_length() {
        let q = Quat {
            w: 2.0,
            x: 0.0,
            y: 0.0,
            z: 2.0,
        };
        let n = q.normalize();
        let len = libm::sqrt(n.w * n.w + n.x * n.x + n.y * n.y + n.z * n.z);
        assert!(close(len, 1.0));
    }

    #[test]
    fn quat_normalize_of_zero_is_identity() {
        let z = Quat {
            w: 0.0,
            x: 0.0,
            y: 0.0,
            z: 0.0,
        };
        assert_eq!(z.normalize(), Quat::identity());
    }

    #[test]
    fn quat_rotate_preserves_norm() {
        let q = Quat::from_axis_angle(
            Vec3 {
                x: 1.0,
                y: 1.0,
                z: -2.0,
            },
            0.83,
        );
        let v = Vec3 {
            x: 3.0,
            y: -4.0,
            z: 12.0,
        };
        assert!(close(q.rotate(v).norm(), v.norm()));
    }

    #[test]
    fn quat_product_composes_rotations() {
        let a = Quat::from_axis_angle(axis_z(), 0.4);
        let b = Quat::from_axis_angle(axis_z(), 0.9);
        let v = Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        };
        let composed = (a * b).rotate(v);
        let sequential = a.rotate(b.rotate(v));
        assert!(close_vec(composed, sequential));
    }

    #[test]
    fn quat_to_matrix_matches_rotate() {
        let q = Quat::from_axis_angle(
            Vec3 {
                x: 0.3,
                y: -0.5,
                z: 0.8,
            },
            1.1,
        );
        let m = q.to_matrix();
        for v in [
            Vec3 {
                x: 1.0,
                y: 0.0,
                z: 0.0,
            },
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0,
            },
            Vec3 {
                x: -2.0,
                y: 3.0,
                z: 0.5,
            },
        ] {
            assert!(close_vec(m * v, q.rotate(v)));
        }
    }

    #[test]
    fn quat_to_matrix_of_identity_is_identity() {
        let m = Quat::identity().to_matrix();
        let v = Vec3 {
            x: 1.5,
            y: -2.5,
            z: 0.25,
        };
        assert!(close_vec(m * v, v));
    }

    #[test]
    fn quat_slerp_endpoints_reproduce_inputs() {
        let a = Quat::from_axis_angle(axis_z(), 0.2);
        let b = Quat::from_axis_angle(axis_z(), 1.4);
        let s0 = Quat::slerp(a, b, 0.0);
        let s1 = Quat::slerp(a, b, 1.0);
        assert!(close(s0.w, a.w));
        assert!(close(s1.w, b.w));
        assert!(close(s1.z, b.z));
    }

    #[test]
    fn quat_slerp_midpoint_is_half_angle() {
        let a = Quat::from_axis_angle(axis_z(), 0.0);
        let b = Quat::from_axis_angle(axis_z(), PI / 2.0);
        let mid = Quat::slerp(a, b, 0.5);
        let expected = Quat::from_axis_angle(axis_z(), PI / 4.0);
        assert!(close(mid.w, expected.w));
        assert!(close(mid.z, expected.z));
    }

    #[test]
    fn quat_slerp_takes_short_path_for_antipodal_input() {
        let a = Quat::from_axis_angle(axis_z(), 0.0);
        let b = Quat::from_axis_angle(axis_z(), 0.6);
        let flipped = Quat {
            w: -b.w,
            x: -b.x,
            y: -b.y,
            z: -b.z,
        };
        let s = Quat::slerp(a, flipped, 0.5);
        let expected = Quat::from_axis_angle(axis_z(), 0.3);
        assert!(close(libm::fabs(s.w), libm::fabs(expected.w)));
        assert!(close(libm::fabs(s.z), libm::fabs(expected.z)));
    }

    #[test]
    fn quat_slerp_of_parallel_inputs_is_normalized() {
        let a = Quat::from_axis_angle(axis_z(), 0.7);
        let s = Quat::slerp(a, a, 0.5);
        let len = libm::sqrt(s.w * s.w + s.x * s.x + s.y * s.y + s.z * s.z);
        assert!(close(len, 1.0));
        assert!(close(s.w, a.w));
    }
}
