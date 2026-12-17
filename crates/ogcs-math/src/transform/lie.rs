// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/transform/lie.rs
// Назначение: SO(3)/SE(3) — экспонента, логарифм, правый якобиан, касательное пространство.
// Purpose   : SO(3)/SE(3) — exponential, logarithm, right Jacobian, tangent space.
//
// Математика: MATH.md §7 (exp_so3/log_so3, J_r, V, exp_se3), §20 (THETA_SMALL, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use crate::matrix::mat3::Mat3;
use crate::robust::angles::atan2_robust;
use crate::transform::quaternion::Quat;
use crate::transform::transform3d::Transform3;
use crate::vector::vec3::Vec3;
use ogcs_core::EPS_GUARD;

/// Порог разложения в ряд (`MATH.md` §20: THETA_SMALL = 1e-8).
/// Series-expansion threshold (`MATH.md` §20: THETA_SMALL = 1e-8).
const THETA_SMALL: f64 = 1.0e-8;

/// Знаменатель члена −θ²/48 ряда `sin(θ/2)/θ` (`MATH.md` §7).
/// Denominator of the −θ²/48 term of `sin(θ/2)/θ` (`MATH.md` §7).
const SIN_HALF_DENOM_2: f64 = 48.0;
/// Знаменатель члена +θ⁴/3840 ряда `sin(θ/2)/θ` (`MATH.md` §7).
/// Denominator of the +θ⁴/3840 term of `sin(θ/2)/θ` (`MATH.md` §7).
const SIN_HALF_DENOM_4: f64 = 3840.0;

/// Знаменатель члена −θ²/24 ряда `(1−cos θ)/θ²`.
/// Denominator of the −θ²/24 term of `(1−cos θ)/θ²`.
const A_DENOM_2: f64 = 24.0;
/// Знаменатель члена +θ⁴/720 ряда `(1−cos θ)/θ²`.
/// Denominator of the +θ⁴/720 term of `(1−cos θ)/θ²`.
const A_DENOM_4: f64 = 720.0;
/// Знаменатель члена −θ²/120 ряда `(θ−sin θ)/θ³`.
/// Denominator of the −θ²/120 term of `(θ−sin θ)/θ³`.
const B_DENOM_2: f64 = 120.0;
/// Знаменатель члена +θ⁴/5040 ряда `(θ−sin θ)/θ³`.
/// Denominator of the +θ⁴/5040 term of `(θ−sin θ)/θ³`.
const B_DENOM_4: f64 = 5040.0;
/// Свободный член ряда `(θ−sin θ)/θ³` → 1/6.
/// Constant term of the `(θ−sin θ)/θ³` series → 1/6.
const ONE_SIXTH: f64 = 1.0 / 6.0;

/// Кососимметричная матрица `[w]×`. / The skew-symmetric matrix `[w]×`.
fn skew(w: Vec3) -> Mat3 {
    Mat3 {
        m: [[0.0, -w.z, w.y], [w.z, 0.0, -w.x], [-w.y, w.x, 0.0]],
    }
}

/// Произведение 3×3 (индексы ограничены константой 3).
/// 3×3 product (indices are bounded by the constant 3).
fn mul3(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            for t in 0..3 {
                *cell += a.m[i][t] * b.m[t][j];
            }
        }
    }
    Mat3 { m: out }
}

/// `base + k·m` поэлементно. / Element-wise `base + k·m`.
fn add_scaled(base: Mat3, k: f64, m: &Mat3) -> Mat3 {
    let mut out = base;
    for (i, row) in out.m.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            *cell += k * m.m[i][j];
        }
    }
    out
}

/// Коэффициенты `a = (1−cos θ)/θ²`, `b = (θ−sin θ)/θ³` с рядом при малом угле.
/// Coefficients `a = (1−cos θ)/θ²`, `b = (θ−sin θ)/θ³` with a small-angle series.
///
/// # Математика / Math
/// `MATH.md` §7: при `θ → 0` прямые формулы теряют точность (сокращение),
/// поэтому берутся ряды `a ≈ 1/2 − θ²/24 + θ⁴/720`, `b ≈ 1/6 − θ²/120 + θ⁴/5040`.
/// `MATH.md` §7: as `θ → 0` the direct formulas cancel catastrophically, so the
/// series `a ≈ 1/2 − θ²/24 + θ⁴/720`, `b ≈ 1/6 − θ²/120 + θ⁴/5040` are used.
fn so3_coeffs(theta: f64) -> (f64, f64) {
    if theta < THETA_SMALL {
        let t2 = theta * theta;
        let t4 = t2 * t2;
        let a = 0.5 - t2 / A_DENOM_2 + t4 / A_DENOM_4;
        let b = ONE_SIXTH - t2 / B_DENOM_2 + t4 / B_DENOM_4;
        (a, b)
    } else {
        // Делитель ≥ THETA_SMALL > 0 по условию ветки.
        // The divisor is ≥ THETA_SMALL > 0 by the branch condition.
        let t2 = theta * theta;
        let a = (1.0 - libm::cos(theta)) / t2;
        let b = (theta - libm::sin(theta)) / (t2 * theta);
        (a, b)
    }
}

/// Левый якобиан `V(ω) = I + a[ω]× + b[ω]×²` из `MATH.md` §7 (SE(3)).
/// The left Jacobian `V(ω) = I + a[ω]× + b[ω]×²` from `MATH.md` §7 (SE(3)).
fn v_matrix(w: Vec3) -> Mat3 {
    let theta = w.norm();
    let (a, b) = so3_coeffs(theta);
    let wx = skew(w);
    let wx2 = mul3(&wx, &wx);
    add_scaled(add_scaled(Mat3::identity(), a, &wx), b, &wx2)
}

/// Экспонента SO(3): приращение поворота из касательного вектора `ω`.
/// SO(3) exponential: a rotation increment from the tangent vector `ω`.
///
/// # Математика / Math
/// `MATH.md` §7: `θ = |ω|`, `q = (cos(θ/2), sin(θ/2)·ω/θ)`; при `θ < θ_small`
/// множитель `sin(θ/2)/θ ≈ 1/2 − θ²/48 + θ⁴/3840`.
/// `MATH.md` §7: `θ = |ω|`, `q = (cos(θ/2), sin(θ/2)·ω/θ)`; for `θ < θ_small`
/// the factor is `sin(θ/2)/θ ≈ 1/2 − θ²/48 + θ⁴/3840`.
///
/// # Единицы / Units
/// `ω` — радианы (вектор поворота), результат безразмерный.
/// `ω` is in radians (rotation vector); the result is dimensionless.
///
/// # Ошибки / Errors
/// Паник нет; неконечный `ω` даёт единичный кватернион.
/// No panics; a non-finite `ω` yields the identity quaternion.
pub fn exp_so3(w: Vec3) -> Quat {
    let theta = w.norm();
    if !theta.is_finite() {
        return Quat::identity();
    }
    let half = 0.5 * theta;
    let k = if theta < THETA_SMALL {
        let t2 = theta * theta;
        0.5 - t2 / SIN_HALF_DENOM_2 + (t2 * t2) / SIN_HALF_DENOM_4
    } else {
        libm::sin(half) / theta
    };
    Quat {
        w: libm::cos(half),
        x: k * w.x,
        y: k * w.y,
        z: k * w.z,
    }
}

/// Логарифм SO(3): вектор поворота длиной `θ ∈ [0, π]`.
/// SO(3) logarithm: a rotation vector of length `θ ∈ [0, π]`.
///
/// # Математика / Math
/// `MATH.md` §7: `θ = 2·atan2(|q_v|, q_w)`, `ω = θ·q_v/|q_v|`; при `|q_v| → 0`
/// используется `ω ≈ 2·q_v/q_w`. Вход нормируется, знак приводится к `q_w ≥ 0`
/// (кратчайший поворот, двойное накрытие SO(3)).
/// `MATH.md` §7: `θ = 2·atan2(|q_v|, q_w)`, `ω = θ·q_v/|q_v|`; as `|q_v| → 0`
/// the form `ω ≈ 2·q_v/q_w` is used. The input is normalised and flipped to
/// `q_w ≥ 0` (shortest rotation, the double cover of SO(3)).
///
/// # Единицы / Units
/// Результат в радианах. / The result is in radians.
///
/// # Ошибки / Errors
/// Паник нет; вырожденный кватернион даёт нулевой вектор.
/// No panics; a degenerate quaternion yields the zero vector.
pub fn log_so3(q: Quat) -> Vec3 {
    let q = q.normalize();
    let q = if q.w < 0.0 {
        Quat {
            w: -q.w,
            x: -q.x,
            y: -q.y,
            z: -q.z,
        }
    } else {
        q
    };
    let v = Vec3 {
        x: q.x,
        y: q.y,
        z: q.z,
    };
    let nv = v.norm();
    if nv < THETA_SMALL {
        if q.w.abs() > EPS_GUARD {
            return v * (2.0 / q.w);
        }
        return Vec3::default();
    }
    let theta = 2.0 * atan2_robust(nv, q.w);
    v * (theta / nv)
}

/// Экспонента SE(3): `xi = [ρ (3), ω (3)]` → жёсткое преобразование.
/// SE(3) exponential: `xi = [ρ (3), ω (3)]` → a rigid transform.
///
/// # Математика / Math
/// `MATH.md` §7: `exp_se3(ρ, ω) = (exp_so3(ω), V·ρ)`,
/// `V = I + ((1−cos θ)/θ²)[ω]× + ((θ−sin θ)/θ³)[ω]×²`.
/// `MATH.md` §7: `exp_se3(ρ, ω) = (exp_so3(ω), V·ρ)` with the same `V`.
///
/// # Единицы / Units
/// `ρ` — внутренние безразмерные единицы длины, `ω` — радианы.
/// `ρ` is in internal dimensionless length units, `ω` in radians.
///
/// # Ошибки / Errors
/// Паник нет; неконечные компоненты дают тождественное преобразование.
/// No panics; non-finite components yield the identity transform.
pub fn exp_se3(xi: &[f64; 6]) -> Transform3 {
    let rho = Vec3 {
        x: xi[0],
        y: xi[1],
        z: xi[2],
    };
    let w = Vec3 {
        x: xi[3],
        y: xi[4],
        z: xi[5],
    };
    let rot = exp_so3(w);
    let v = v_matrix(w);
    Transform3 {
        rot,
        trans: v * rho,
    }
}

/// Логарифм SE(3): жёсткое преобразование → `[ρ (3), ω (3)]`.
/// SE(3) logarithm: a rigid transform → `[ρ (3), ω (3)]`.
///
/// # Математика / Math
/// `MATH.md` §7: `ω = log_so3(q)`, `ρ` восстанавливается из `t = V·ρ`.
/// Отдельной формулы `V⁻¹` в `MATH.md` нет, поэтому система решается
/// `Mat3::solve` (Гаусс с частичным выбором ведущего, `MATH.md` §9).
/// `MATH.md` §7: `ω = log_so3(q)`; `ρ` is recovered from `t = V·ρ`. Since
/// `MATH.md` gives no explicit `V⁻¹`, the system is solved by `Mat3::solve`
/// (Gauss with partial pivoting, `MATH.md` §9).
///
/// # Ошибки / Errors
/// Паник нет; при вырожденном `V` берётся `ρ = t` (консервативный откат).
/// No panics; on a degenerate `V` the fallback `ρ = t` is used.
pub fn log_se3(t: &Transform3) -> [f64; 6] {
    let w = log_so3(t.rot);
    let v = v_matrix(w);
    let rho = match v.solve(t.trans) {
        Some(r) => r,
        None => t.trans,
    };
    [rho.x, rho.y, rho.z, w.x, w.y, w.z]
}

/// Правый якобиан экспоненты SO(3).
/// The right Jacobian of the SO(3) exponential.
///
/// # Математика / Math
/// `MATH.md` §7: `J_r(ω) = I − ((1−cos θ)/θ²)[ω]× + ((θ−sin θ)/θ³)[ω]×²`.
/// Левый якобиан совпадает с `V(ω) = J_r(−ω)` (используется в `exp_se3`).
/// `MATH.md` §7: the formula above. The left Jacobian equals `V(ω) = J_r(−ω)`
/// (used by `exp_se3`).
///
/// # Единицы / Units
/// Безразмерная матрица; аргумент в радианах.
/// A dimensionless matrix; the argument is in radians.
///
/// # Сложность / Complexity
/// O(1), без аллокаций и рекурсии. / O(1), allocation-free and non-recursive.
pub fn jacobian_exp_so3(w: Vec3) -> Mat3 {
    let theta = w.norm();
    let (a, b) = so3_coeffs(theta);
    let wx = skew(w);
    let wx2 = mul3(&wx, &wx);
    add_scaled(add_scaled(Mat3::identity(), -a, &wx), b, &wx2)
}

#[cfg(test)]
mod tests {
    use super::{exp_se3, exp_so3, jacobian_exp_so3, log_se3, log_so3};
    use crate::transform::quaternion::Quat;
    use crate::transform::transform3d::Transform3;
    use crate::vector::vec3::Vec3;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn close_vec(a: Vec3, b: Vec3) -> bool {
        close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z)
    }

    #[test]
    fn exp_so3_of_zero_is_identity() {
        let q = exp_so3(Vec3::default());
        assert!(close(q.w, 1.0));
        assert!(close(q.x, 0.0));
        assert!(close(q.y, 0.0));
        assert!(close(q.z, 0.0));
    }

    #[test]
    fn exp_so3_matches_from_axis_angle() {
        let axis = Vec3 {
            x: 0.3,
            y: -0.5,
            z: 0.8,
        };
        let u = axis.normalized();
        assert!(u.is_some());
        if let Some(u) = u {
            let a = 1.25;
            let q = exp_so3(u * a);
            let r = Quat::from_axis_angle(u, a);
            assert!(close(q.w, r.w));
            assert!(close(q.x, r.x));
            assert!(close(q.y, r.y));
            assert!(close(q.z, r.z));
        }
    }

    #[test]
    fn exp_so3_log_so3_roundtrip_for_regular_angles() {
        let axes = [
            Vec3 {
                x: 1.0,
                y: 0.0,
                z: 0.0,
            },
            Vec3 {
                x: 0.0,
                y: -2.0,
                z: 0.0,
            },
            Vec3 {
                x: 1.0,
                y: 1.0,
                z: 1.0,
            },
            Vec3 {
                x: -0.4,
                y: 0.2,
                z: 0.9,
            },
        ];
        for axis in axes {
            let u = axis.normalized();
            assert!(u.is_some());
            if let Some(u) = u {
                for angle in [0.0f64, 1.0e-12, 0.3, 1.0, 2.5, 3.0] {
                    let w = u * angle;
                    let back = log_so3(exp_so3(w));
                    assert!(close_vec(back, w));
                }
            }
        }
    }

    #[test]
    fn exp_so3_log_so3_roundtrip_uses_series_for_tiny_angles() {
        let w = Vec3 {
            x: 1.0e-14,
            y: -2.0e-14,
            z: 0.5e-14,
        };
        let q = exp_so3(w);
        assert!(close(q.w, 1.0));
        assert!(close_vec(log_so3(q), w));
    }

    #[test]
    fn log_so3_of_negated_quaternion_takes_short_path() {
        let w = Vec3 {
            x: 0.0,
            y: 0.0,
            z: 0.7,
        };
        let q = exp_so3(w);
        let flipped = Quat {
            w: -q.w,
            x: -q.x,
            y: -q.y,
            z: -q.z,
        };
        assert!(close_vec(log_so3(flipped), w));
    }

    #[test]
    fn log_so3_of_degenerate_quaternion_is_zero() {
        let z = Quat {
            w: 0.0,
            x: 0.0,
            y: 0.0,
            z: 0.0,
        };
        assert!(close_vec(log_so3(z), Vec3::default()));
    }

    #[test]
    fn exp_so3_of_non_finite_is_identity() {
        let q = exp_so3(Vec3 {
            x: f64::NAN,
            y: 0.0,
            z: 0.0,
        });
        assert_eq!(q, Quat::identity());
    }

    #[test]
    fn jacobian_exp_so3_at_zero_is_identity() {
        let j = jacobian_exp_so3(Vec3::default());
        let v = Vec3 {
            x: 1.0,
            y: -2.0,
            z: 3.0,
        };
        assert!(close_vec(j * v, v));
    }

    #[test]
    fn jacobian_exp_so3_keeps_axis_fixed() {
        let w = Vec3 {
            x: 0.2,
            y: -0.4,
            z: 0.9,
        };
        let j = jacobian_exp_so3(w);
        assert!(close_vec(j * w, w));
    }

    #[test]
    fn right_jacobian_of_negated_axis_equals_se3_translation_map() {
        // V(ω) = J_r(−ω): сверка двух формул MATH.md §7.
        // V(ω) = J_r(−ω): cross-check of the two MATH.md §7 formulas.
        let w = Vec3 {
            x: 0.3,
            y: 0.5,
            z: -0.7,
        };
        let rho = Vec3 {
            x: 1.0,
            y: -2.0,
            z: 0.5,
        };
        let xi = [rho.x, rho.y, rho.z, w.x, w.y, w.z];
        let t = exp_se3(&xi);
        let mapped = jacobian_exp_so3(-w) * rho;
        assert!(close_vec(mapped, t.trans));
    }

    #[test]
    fn exp_se3_pure_translation_keeps_identity_rotation() {
        let xi = [1.0, -2.0, 3.0, 0.0, 0.0, 0.0];
        let t = exp_se3(&xi);
        assert!(close(t.rot.w, 1.0));
        assert!(close_vec(
            t.trans,
            Vec3 {
                x: 1.0,
                y: -2.0,
                z: 3.0
            }
        ));
    }

    #[test]
    fn exp_se3_pure_rotation_has_zero_translation() {
        let xi = [0.0, 0.0, 0.0, 0.0, 0.0, 1.1];
        let t = exp_se3(&xi);
        assert!(close_vec(t.trans, Vec3::default()));
    }

    #[test]
    fn exp_se3_log_se3_roundtrip() {
        for xi in [
            [1.0, -2.0, 3.0, 0.2, -0.4, 0.6],
            [0.5, 0.0, -1.0, 0.0, 0.0, 0.0],
            [10.0, 20.0, -5.0, 1.0e-12, 0.0, 0.0],
            [-3.0, 4.0, 0.0, 0.9, 0.8, -0.7],
        ] {
            let t = exp_se3(&xi);
            let back = log_se3(&t);
            for k in 0..6 {
                assert!(close(back[k], xi[k]));
            }
        }
    }

    #[test]
    fn log_se3_of_identity_is_zero() {
        let t = Transform3::default();
        let xi = log_se3(&t);
        for v in xi {
            assert!(close(v, 0.0));
        }
    }
}
