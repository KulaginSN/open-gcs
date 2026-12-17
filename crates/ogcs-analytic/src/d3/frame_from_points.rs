// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d3/frame_from_points.rs
// Назначение: ЛСК из трёх точек; общие 3D-хелперы (векторы, матрицы, кватернионы).
// Purpose   : frame from three points; shared 3D helpers (vectors, matrices, quaternions).
//
// Математика: MATH.md §15 (ЛСК из трёх точек), §7 (кватернионы Гамильтона, exp/log),
//             §5 (устойчивый базис дополнения), §20 (THETA_SMALL, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `Transform3::from_rotation_translation([f64;4], Vec3)` — единственная
// точка сборки преобразования; кватернион `[w, x, y, z]`, единичный, Гамильтон (D-015).
// Assumption: `Transform3::from_rotation_translation([f64;4], Vec3)` is the single
// assembly point; the quaternion is `[w, x, y, z]`, unit, Hamilton (D-015).

use ogcs_core::{Error, Result};
use ogcs_math::{Quat, Transform3, Vec3};

use crate::point_two_distances::{lin_eps, scale_of, EPS_GUARD};

/// Порог разложения в ряд. / Series expansion threshold.
/// `MATH.md` §20: `THETA_SMALL = 1e-8`.
pub(crate) const THETA_SMALL: f64 = 1e-8;

/// Локальная система координат по трём точкам.
/// Local frame from three points.
///
/// # Математика / Math
/// `MATH.md` §15: `x̂ = normalize(p₁−p₀)`, `ẑ = normalize(x̂ × (p₂−p₀))`, `ŷ = ẑ × x̂`.
/// Вырождение: коллинеарность `|x̂ × (p₂−p₀)| < ε`.
/// `MATH.md` §15: same formulas; collinearity is the degeneracy.
///
/// # Единицы / Units
/// Безразмерные; допуск `τ_lin · s`. / Dimensionless; tolerance `τ_lin · s`.
///
/// # Ошибки / Errors
/// `InvalidModel` — неконечные точки, совпадение `o` и `x`, коллинеарность.
/// `InvalidModel` — non-finite points, coincident `o` and `x`, collinearity.
pub fn frame_from_three_points(o: Vec3, x: Vec3, xy: Vec3) -> Result<Transform3> {
    if !finite3(o) || !finite3(x) || !finite3(xy) {
        return Err(Error::InvalidModel("analytic: non-finite frame points"));
    }
    let dx = sub3(x, o);
    let dp = sub3(xy, o);
    let s = scale_of(&[dx.x, dx.y, dx.z, dp.x, dp.y, dp.z]);
    let eps = lin_eps(s);
    let xa = unit3(dx).ok_or(Error::InvalidModel("analytic: degenerate frame axis"))?;
    let n = cross3(xa, dp);
    if norm3(n) <= eps {
        return Err(Error::InvalidModel("analytic: collinear frame points"));
    }
    let za = unit3(n).ok_or(Error::InvalidModel("analytic: degenerate frame normal"))?;
    let ya = cross3(za, xa);
    let m = Mat3::from_columns(xa, ya, za);
    let q = quat_from_mat3(m);
    Ok(make_transform(q, o))
}

/// Конструктор вектора. / Vector constructor.
pub(crate) fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// Сумма. / Sum.
pub(crate) fn add3(a: Vec3, b: Vec3) -> Vec3 {
    v3(a.x + b.x, a.y + b.y, a.z + b.z)
}

/// Разность. / Difference.
pub(crate) fn sub3(a: Vec3, b: Vec3) -> Vec3 {
    v3(a.x - b.x, a.y - b.y, a.z - b.z)
}

/// Умножение на скаляр. / Scalar multiplication.
pub(crate) fn mul3(a: Vec3, k: f64) -> Vec3 {
    v3(a.x * k, a.y * k, a.z * k)
}

/// Скалярное произведение. / Dot product.
pub(crate) fn dot3(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}

/// Векторное произведение. / Cross product.
pub(crate) fn cross3(a: Vec3, b: Vec3) -> Vec3 {
    v3(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    )
}

/// Норма. / Norm.
pub(crate) fn norm3(a: Vec3) -> f64 {
    a.x.hypot(a.y).hypot(a.z)
}

/// Единичное направление. / Unit direction.
pub(crate) fn unit3(a: Vec3) -> Option<Vec3> {
    let n = norm3(a);
    if n <= EPS_GUARD {
        None
    } else {
        Some(mul3(a, 1.0 / n))
    }
}

/// Проверка конечности. / Finiteness check.
pub(crate) fn finite3(a: Vec3) -> bool {
    a.x.is_finite() && a.y.is_finite() && a.z.is_finite()
}

/// Устойчивый базис ортогонального дополнения.
/// Stable orthogonal-complement basis.
///
/// # Математика / Math
/// `MATH.md` §5: ось с наименьшей `|âᵢ|` — устойчивый выбор.
/// `MATH.md` §5: choose the axis with the smallest `|âᵢ|`.
pub(crate) fn complement_basis(a: Vec3) -> (Vec3, Vec3) {
    let ax = a.x.abs();
    let ay = a.y.abs();
    let az = a.z.abs();
    let seed = if ax <= ay && ax <= az {
        v3(1.0, 0.0, 0.0)
    } else if ay <= az {
        v3(0.0, 1.0, 0.0)
    } else {
        v3(0.0, 0.0, 1.0)
    };
    let e1 = unit3(cross3(a, seed)).unwrap_or_else(|| v3(1.0, 0.0, 0.0));
    let e2 = cross3(a, e1);
    (e1, e2)
}

/// Сборка преобразования из кватерниона и переноса.
/// Transform assembly from a quaternion and a translation.
pub(crate) fn make_transform(q: [f64; 4], t: Vec3) -> Transform3 {
    let n = quat_normalize(q);
    let rot = Quat {
        w: n[0],
        x: n[1],
        y: n[2],
        z: n[3],
    };
    Transform3::from_rotation_translation(rot, t)
}

/// Единичное преобразование. / Identity transform.
#[cfg(test)]
pub(crate) fn identity_transform() -> Transform3 {
    Transform3::identity()
}

/// Нормировка кватерниона. / Quaternion normalization.
/// `MATH.md` §7: кватернионы единичные, нормировка после каждого шага.
pub(crate) fn quat_normalize(q: [f64; 4]) -> [f64; 4] {
    let n = q[0].hypot(q[1]).hypot(q[2]).hypot(q[3]);
    if n <= EPS_GUARD {
        return [1.0, 0.0, 0.0, 0.0];
    }
    [q[0] / n, q[1] / n, q[2] / n, q[3] / n]
}

/// Кватернион из оси и угла. / Quaternion from axis and angle.
/// `MATH.md` §7: `q = (cos(θ/2), sin(θ/2)·ω/θ)`.
pub(crate) fn quat_from_axis_angle(axis: Vec3, angle: f64) -> [f64; 4] {
    let u = match unit3(axis) {
        Some(u) => u,
        None => return [1.0, 0.0, 0.0, 0.0],
    };
    let (s, c) = (0.5 * angle).sin_cos();
    quat_normalize([c, s * u.x, s * u.y, s * u.z])
}

/// Поворот вектора кватернионом. / Vector rotation by a quaternion.
pub(crate) fn quat_rotate(q: [f64; 4], v: Vec3) -> Vec3 {
    let qv = v3(q[1], q[2], q[3]);
    let t = mul3(cross3(qv, v), 2.0);
    add3(add3(v, mul3(t, q[0])), cross3(qv, t))
}

/// Логарифм кватерниона (вектор поворота). / Quaternion logarithm (rotation vector).
/// `MATH.md` §7: `θ = 2·atan2(|q_v|, q_w)`, `ω = θ·q_v/|q_v|`; при `|q_v| → 0`: `2q_v/q_w`.
pub(crate) fn quat_log(q: [f64; 4]) -> Vec3 {
    let qn = quat_normalize(q);
    let v = v3(qn[1], qn[2], qn[3]);
    let nv = norm3(v);
    if nv <= THETA_SMALL {
        let w = if qn[0].abs() <= EPS_GUARD { 1.0 } else { qn[0] };
        return mul3(v, 2.0 / w);
    }
    let theta = 2.0 * nv.atan2(qn[0]);
    mul3(v, theta / nv)
}

/// Матрица 3×3 (столбцы — базис). / 3×3 matrix (columns are the basis).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Mat3 {
    /// Элементы по строкам. / Row-major elements.
    pub m: [[f64; 3]; 3],
}

impl Mat3 {
    /// Единичная матрица. / Identity matrix.
    pub(crate) fn identity() -> Self {
        Self {
            m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        }
    }

    /// Из столбцов-базиса. / From basis columns.
    pub(crate) fn from_columns(x: Vec3, y: Vec3, z: Vec3) -> Self {
        Self {
            m: [
                [x.x, y.x, z.x],
                [x.y, y.y, z.y],
                [x.z, y.z, z.z],
            ],
        }
    }

    /// Транспонирование. / Transpose.
    pub(crate) fn transpose(&self) -> Self {
        let mut out = *self;
        for i in 0..3 {
            for j in 0..3 {
                out.m[i][j] = self.m[j][i];
            }
        }
        out
    }

    /// Произведение. / Product.
    pub(crate) fn mul(&self, other: &Self) -> Self {
        let mut out = Self { m: [[0.0; 3]; 3] };
        for i in 0..3 {
            for j in 0..3 {
                let mut acc = 0.0;
                for k in 0..3 {
                    acc += self.m[i][k] * other.m[k][j];
                }
                out.m[i][j] = acc;
            }
        }
        out
    }

    /// Действие на вектор. / Action on a vector.
    pub(crate) fn apply(&self, v: Vec3) -> Vec3 {
        v3(
            self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        )
    }

    /// Определитель. / Determinant.
    pub(crate) fn det(&self) -> f64 {
        let m = &self.m;
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }

    /// Столбец. / Column.
    pub(crate) fn col(&self, j: usize) -> Vec3 {
        if j >= 3 {
            return crate::axis_align::zero3();
        }
        v3(self.m[0][j], self.m[1][j], self.m[2][j])
    }
}

/// Кватернион из матрицы поворота (метод Шеппарда).
/// Quaternion from a rotation matrix (Shepperd's method).
///
/// # Математика / Math
/// `MATH.md` §7: конвенция Гамильтона, единичный кватернион; переход матрица→кватернион
/// стандартный, выполняется по наибольшей диагонали для устойчивости.
/// `MATH.md` §7: Hamilton convention, unit quaternion; the matrix→quaternion
/// conversion is standard and uses the largest diagonal for stability.
pub(crate) fn quat_from_mat3(m: Mat3) -> [f64; 4] {
    let t = m.m[0][0] + m.m[1][1] + m.m[2][2];
    let q = if t > 0.0 {
        let s = (t + 1.0).sqrt() * 2.0;
        [
            0.25 * s,
            (m.m[2][1] - m.m[1][2]) / s,
            (m.m[0][2] - m.m[2][0]) / s,
            (m.m[1][0] - m.m[0][1]) / s,
        ]
    } else if m.m[0][0] >= m.m[1][1] && m.m[0][0] >= m.m[2][2] {
        let s = (1.0 + m.m[0][0] - m.m[1][1] - m.m[2][2]).max(0.0).sqrt() * 2.0;
        if s <= EPS_GUARD {
            [1.0, 0.0, 0.0, 0.0]
        } else {
            [
                (m.m[2][1] - m.m[1][2]) / s,
                0.25 * s,
                (m.m[0][1] + m.m[1][0]) / s,
                (m.m[0][2] + m.m[2][0]) / s,
            ]
        }
    } else if m.m[1][1] >= m.m[2][2] {
        let s = (1.0 + m.m[1][1] - m.m[0][0] - m.m[2][2]).max(0.0).sqrt() * 2.0;
        if s <= EPS_GUARD {
            [1.0, 0.0, 0.0, 0.0]
        } else {
            [
                (m.m[0][2] - m.m[2][0]) / s,
                (m.m[0][1] + m.m[1][0]) / s,
                0.25 * s,
                (m.m[1][2] + m.m[2][1]) / s,
            ]
        }
    } else {
        let s = (1.0 + m.m[2][2] - m.m[0][0] - m.m[1][1]).max(0.0).sqrt() * 2.0;
        if s <= EPS_GUARD {
            [1.0, 0.0, 0.0, 0.0]
        } else {
            [
                (m.m[1][0] - m.m[0][1]) / s,
                (m.m[0][2] + m.m[2][0]) / s,
                (m.m[1][2] + m.m[2][1]) / s,
                0.25 * s,
            ]
        }
    };
    quat_normalize(q)
}

/// Матрица поворота из кватерниона. / Rotation matrix from a quaternion.
pub(crate) fn mat3_from_quat(q: [f64; 4]) -> Mat3 {
    let n = quat_normalize(q);
    let (w, x, y, z) = (n[0], n[1], n[2], n[3]);
    Mat3 {
        m: [
            [
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y - z * w),
                2.0 * (x * z + y * w),
            ],
            [
                2.0 * (x * y + z * w),
                1.0 - 2.0 * (x * x + z * z),
                2.0 * (y * z - x * w),
            ],
            [
                2.0 * (x * z - y * w),
                2.0 * (y * z + x * w),
                1.0 - 2.0 * (x * x + y * y),
            ],
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frame_axes_are_orthonormal() {
        let o = v3(1.0, 2.0, 3.0);
        let x = v3(3.0, 2.0, 3.0);
        let xy = v3(1.0, 5.0, 3.0);
        assert!(frame_from_three_points(o, x, xy).is_ok());
        let xa = unit3(sub3(x, o)).unwrap();
        let za = unit3(cross3(xa, sub3(xy, o))).unwrap();
        let ya = cross3(za, xa);
        assert!(dot3(xa, ya).abs() < 1e-12);
        assert!((norm3(ya) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn collinear_points_are_rejected() {
        let o = v3(0.0, 0.0, 0.0);
        assert!(frame_from_three_points(o, v3(1.0, 0.0, 0.0), v3(2.0, 0.0, 0.0)).is_err());
        assert!(frame_from_three_points(o, o, v3(1.0, 1.0, 0.0)).is_err());
    }

    #[test]
    fn quaternion_matrix_round_trip() {
        let q = quat_from_axis_angle(v3(0.0, 0.0, 1.0), 0.7);
        let m = mat3_from_quat(q);
        let back = quat_from_mat3(m);
        for i in 0..4 {
            assert!((q[i].abs() - back[i].abs()).abs() < 1e-9);
        }
    }

    #[test]
    fn log_of_small_rotation_is_linear() {
        let w = v3(0.0, 0.0, 1e-10);
        let q = quat_from_axis_angle(v3(0.0, 0.0, 1.0), 1e-10);
        let back = quat_log(q);
        assert!((back.z - w.z).abs() < 1e-12);
    }

    #[test]
    fn complement_basis_is_orthogonal() {
        let a = unit3(v3(1.0, 0.0, 0.0)).unwrap();
        let (e1, e2) = complement_basis(a);
        assert!(dot3(a, e1).abs() < 1e-12);
        assert!(dot3(a, e2).abs() < 1e-12);
    }
}
