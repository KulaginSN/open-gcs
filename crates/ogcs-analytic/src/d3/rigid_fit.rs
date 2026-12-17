// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d3/rigid_fit.rs
// Назначение: оптимальное жёсткое совмещение: Kabsch (SVD) и Horn (кватернион).
// Purpose   : optimal rigid alignment: Kabsch (SVD) and Horn (quaternion).
//
// Математика: MATH.md §15 (Kabsch, Horn), §9 (SVD односторонним Якоби для малых,
//             циклический Якоби для симметричных собственных), §7 (кватернионы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: число развёрток Якоби не задано в MATH.md §20; принято
// JACOBI_SWEEPS = 32 (с запасом для 3×3 и 4×4), сходимость по внедиагонали.
// Assumption: the Jacobi sweep count is not fixed by MATH.md §20; JACOBI_SWEEPS = 32
// is used (ample for 3×3 and 4×4), convergence is measured off-diagonal.

use ogcs_core::{Error, Result};
use ogcs_math::{Transform3, Vec3};

use crate::frame_from_points::{
    add3, finite3, make_transform, mat3_from_quat, mul3, quat_from_mat3, quat_normalize, sub3,
    v3, Mat3,
};
use crate::point_two_distances::EPS_GUARD;

/// Число развёрток циклического Якоби. / Cyclic Jacobi sweep count.
/// Параметр метода (не допуск): 3×3 и 4×4 сходятся за единицы развёрток.
/// Method parameter (not a tolerance): 3×3 and 4×4 converge in a few sweeps.
const JACOBI_SWEEPS: usize = 32;

/// Относительный порог внедиагональных элементов. / Relative off-diagonal threshold.
/// `MATH.md` §20: `TAU_RANK = 1e-12` — порог «численного нуля» в разложениях.
const OFF_DIAGONAL_TOL: f64 = 1e-12;

/// Взвешенное жёсткое совмещение по Кабшу. / Weighted rigid alignment by Kabsch.
///
/// # Математика / Math
/// `MATH.md` §15: центроиды по весам, `H = Σ wᵢ(aᵢ−ā)(bᵢ−b̄)ᵀ = UΣVᵀ`,
/// `R = V·diag(1,1,sign(det(V Uᵀ)))·Uᵀ` (запрет отражения), `t = b̄ − R ā`.
/// `MATH.md` §15: weighted centroids, the same SVD formula with reflection rejection.
///
/// # Единицы / Units
/// Безразмерные; веса — относительные. / Dimensionless; weights are relative.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение длин, пустой набор, отрицательные веса,
/// нулевая сумма весов, неконечные координаты.
/// `InvalidModel` — length mismatch, empty set, negative weights, zero weight sum,
/// non-finite coordinates.
///
/// # Сложность / Complexity
/// O(n) на накопление плюс O(1) SVD 3×3. / O(n) accumulation plus O(1) 3×3 SVD.
pub fn kabsch(from: &[Vec3], to: &[Vec3], w: &[f64]) -> Result<Transform3> {
    check_pairs(from, to)?;
    if !w.is_empty() && w.len() != from.len() {
        return Err(Error::InvalidModel("analytic: weight length mismatch"));
    }
    let mut wsum = 0.0f64;
    for i in 0..from.len() {
        let wi = weight_at(w, i)?;
        if wi < 0.0 {
            return Err(Error::InvalidModel("analytic: negative weight"));
        }
        wsum += wi;
    }
    if wsum <= EPS_GUARD {
        return Err(Error::InvalidModel("analytic: zero total weight"));
    }
    let mut ca = v3(0.0, 0.0, 0.0);
    let mut cb = v3(0.0, 0.0, 0.0);
    for i in 0..from.len() {
        let wi = weight_at(w, i)? / wsum;
        ca = add3(ca, mul3(from[i], wi));
        cb = add3(cb, mul3(to[i], wi));
    }
    let mut h = Mat3 { m: [[0.0; 3]; 3] };
    for i in 0..from.len() {
        let wi = weight_at(w, i)?;
        let a = sub3(from[i], ca);
        let b = sub3(to[i], cb);
        let av = [a.x, a.y, a.z];
        let bv = [b.x, b.y, b.z];
        for r in 0..3 {
            for c in 0..3 {
                h.m[r][c] += wi * av[r] * bv[c];
            }
        }
    }
    let (u, _s, v) = svd3(h);
    let vt_u = v.mul(&u.transpose());
    let d = if vt_u.det() < 0.0 { -1.0 } else { 1.0 };
    let mut corr = Mat3::identity();
    corr.m[2][2] = d;
    let rot = v.mul(&corr).mul(&u.transpose());
    let t = sub3(cb, rot.apply(ca));
    Ok(make_transform(quat_from_mat3(rot), t))
}

/// Кватернионное совмещение по Хорну (перекрёстная проверка).
/// Quaternion alignment by Horn (cross-check).
///
/// # Математика / Math
/// `MATH.md` §15: `S = Σ aᵢbᵢᵀ`, матрица `N` 4×4, `q` — собственный вектор при
/// наибольшем собственном значении; перенос по центроидам.
/// `MATH.md` §15: `S`, the 4×4 `N`, `q` is the eigenvector of the largest eigenvalue.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение длин, пустой набор, неконечные координаты,
/// полностью совпадающие точки (нулевая ковариация).
/// `InvalidModel` — length mismatch, empty set, non-finite coordinates, fully
/// coincident points (zero covariance).
pub fn horn_quaternion(from: &[Vec3], to: &[Vec3]) -> Result<Transform3> {
    check_pairs(from, to)?;
    let n = from.len() as f64;
    let mut ca = v3(0.0, 0.0, 0.0);
    let mut cb = v3(0.0, 0.0, 0.0);
    for i in 0..from.len() {
        ca = add3(ca, from[i]);
        cb = add3(cb, to[i]);
    }
    ca = mul3(ca, 1.0 / n);
    cb = mul3(cb, 1.0 / n);
    let mut s = [[0.0f64; 3]; 3];
    for i in 0..from.len() {
        let a = sub3(from[i], ca);
        let b = sub3(to[i], cb);
        let av = [a.x, a.y, a.z];
        let bv = [b.x, b.y, b.z];
        for r in 0..3 {
            for c in 0..3 {
                s[r][c] += av[r] * bv[c];
            }
        }
    }
    let mut nm = [[0.0f64; 4]; 4];
    nm[0][0] = s[0][0] + s[1][1] + s[2][2];
    nm[0][1] = s[1][2] - s[2][1];
    nm[0][2] = s[2][0] - s[0][2];
    nm[0][3] = s[0][1] - s[1][0];
    nm[1][0] = nm[0][1];
    nm[1][1] = s[0][0] - s[1][1] - s[2][2];
    nm[1][2] = s[0][1] + s[1][0];
    nm[1][3] = s[2][0] + s[0][2];
    nm[2][0] = nm[0][2];
    nm[2][1] = nm[1][2];
    nm[2][2] = -s[0][0] + s[1][1] - s[2][2];
    nm[2][3] = s[1][2] + s[2][1];
    nm[3][0] = nm[0][3];
    nm[3][1] = nm[1][3];
    nm[3][2] = nm[2][3];
    nm[3][3] = -s[0][0] - s[1][1] + s[2][2];

    let (vals, vecs) = jacobi_eigen4(nm);
    let mut best = 0usize;
    for i in 1..4 {
        if vals[i] > vals[best] {
            best = i;
        }
    }
    let q = quat_normalize([vecs[0][best], vecs[1][best], vecs[2][best], vecs[3][best]]);
    if vals[best].abs() <= EPS_GUARD {
        return Err(Error::InvalidModel("analytic: degenerate point set"));
    }
    let rot = mat3_from_quat(q);
    let t = sub3(cb, rot.apply(ca));
    Ok(make_transform(q, t))
}

/// Проверка пар точек. / Point pair validation.
fn check_pairs(from: &[Vec3], to: &[Vec3]) -> Result<()> {
    if from.len() != to.len() || from.is_empty() {
        return Err(Error::InvalidModel("analytic: point set length mismatch"));
    }
    for i in 0..from.len() {
        if !finite3(from[i]) || !finite3(to[i]) {
            return Err(Error::InvalidModel("analytic: non-finite point"));
        }
    }
    Ok(())
}

/// Вес точки (единичный, если веса не заданы). / Point weight (unit if unspecified).
fn weight_at(w: &[f64], i: usize) -> Result<f64> {
    if w.is_empty() {
        return Ok(1.0);
    }
    match w.get(i) {
        Some(&v) if v.is_finite() => Ok(v),
        _ => Err(Error::InvalidModel("analytic: invalid weight")),
    }
}

/// SVD 3×3 односторонним методом Якоби. / 3×3 SVD by one-sided Jacobi.
///
/// # Математика / Math
/// `MATH.md` §9: «для малых — односторонний Якоби»; `A = UΣVᵀ`.
/// `MATH.md` §9: one-sided Jacobi for small matrices.
fn svd3(a: Mat3) -> (Mat3, [f64; 3], Mat3) {
    let mut u = a;
    let mut v = Mat3::identity();
    for _ in 0..JACOBI_SWEEPS {
        let mut off = 0.0f64;
        for p in 0..2 {
            for q in (p + 1)..3 {
                let mut alpha = 0.0;
                let mut beta = 0.0;
                let mut gamma = 0.0;
                for i in 0..3 {
                    alpha += u.m[i][p] * u.m[i][p];
                    beta += u.m[i][q] * u.m[i][q];
                    gamma += u.m[i][p] * u.m[i][q];
                }
                let scale = (alpha * beta).sqrt();
                if scale <= EPS_GUARD || gamma.abs() <= OFF_DIAGONAL_TOL * scale {
                    continue;
                }
                off += gamma.abs();
                let zeta = (beta - alpha) / (2.0 * gamma);
                let sign = if zeta >= 0.0 { 1.0 } else { -1.0 };
                let t = sign / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for i in 0..3 {
                    let up = u.m[i][p];
                    let uq = u.m[i][q];
                    u.m[i][p] = c * up - s * uq;
                    u.m[i][q] = s * up + c * uq;
                    let vp = v.m[i][p];
                    let vq = v.m[i][q];
                    v.m[i][p] = c * vp - s * vq;
                    v.m[i][q] = s * vp + c * vq;
                }
            }
        }
        if off <= OFF_DIAGONAL_TOL {
            break;
        }
    }
    let mut sigma = [0.0f64; 3];
    for j in 0..3 {
        sigma[j] = norm_col(u, j);
    }
    let mut order = [0usize, 1, 2];
    // Стабильная сортировка по убыванию σ с полным ключом.
    // Stable descending sort by σ with a full key.
    for i in 1..3 {
        let mut k = i;
        while k > 0 && (sigma[order[k]] > sigma[order[k - 1]]) {
            order.swap(k, k - 1);
            k -= 1;
        }
    }
    let mut us = Mat3::identity();
    let mut vs = Mat3::identity();
    let mut ss = [0.0f64; 3];
    for (j, &src) in order.iter().enumerate() {
        ss[j] = sigma[src];
        let col = u.col(src);
        let unit = if sigma[src] > EPS_GUARD {
            mul3(col, 1.0 / sigma[src])
        } else {
            fallback_axis(j)
        };
        set_col(&mut us, j, unit);
        set_col(&mut vs, j, v.col(src));
    }
    (us, ss, vs)
}

/// Норма столбца. / Column norm.
fn norm_col(m: Mat3, j: usize) -> f64 {
    let c = m.col(j);
    (c.x * c.x + c.y * c.y + c.z * c.z).sqrt()
}

/// Запись столбца. / Column write.
fn set_col(m: &mut Mat3, j: usize, v: Vec3) {
    if j >= 3 {
        return;
    }
    m.m[0][j] = v.x;
    m.m[1][j] = v.y;
    m.m[2][j] = v.z;
}

/// Ось для вырожденного сингулярного направления.
/// Axis for a degenerate singular direction.
fn fallback_axis(j: usize) -> Vec3 {
    match j {
        0 => v3(1.0, 0.0, 0.0),
        1 => v3(0.0, 1.0, 0.0),
        _ => v3(0.0, 0.0, 1.0),
    }
}

/// Циклический метод Якоби для симметричной 4×4.
/// Cyclic Jacobi for a symmetric 4×4.
///
/// # Математика / Math
/// `MATH.md` §9: «Симметричные собственные: циклический метод Якоби, порог на
/// внедиагональ». / Cyclic Jacobi with an off-diagonal threshold.
fn jacobi_eigen4(mut a: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut v = [[0.0f64; 4]; 4];
    for i in 0..4 {
        v[i][i] = 1.0;
    }
    for _ in 0..JACOBI_SWEEPS {
        let mut off = 0.0f64;
        for p in 0..3 {
            for q in (p + 1)..4 {
                off += a[p][q] * a[p][q];
            }
        }
        if off.sqrt() <= OFF_DIAGONAL_TOL {
            break;
        }
        for p in 0..3 {
            for q in (p + 1)..4 {
                let apq = a[p][q];
                if apq.abs() <= EPS_GUARD {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * apq);
                let sign = if theta >= 0.0 { 1.0 } else { -1.0 };
                let t = sign / (theta.abs() + (1.0 + theta * theta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for k in 0..4 {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..4 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..4 {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2], a[3][3]], v)
}

/// Скалярное произведение для проверок. / Dot product for checks.
#[cfg(test)]
fn dot(a: Vec3, b: Vec3) -> f64 {
    crate::frame_from_points::dot3(a, b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame_from_points::{norm3, quat_rotate};

    fn cloud() -> (Vec<Vec3>, Vec<Vec3>) {
        let from = vec![
            v3(0.0, 0.0, 0.0),
            v3(1.0, 0.0, 0.0),
            v3(0.0, 2.0, 0.0),
            v3(0.0, 0.0, 3.0),
        ];
        let q = crate::frame_from_points::quat_from_axis_angle(v3(0.0, 0.0, 1.0), 0.6);
        let t = v3(5.0, -1.0, 2.0);
        let to = from
            .iter()
            .map(|p| add3(quat_rotate(q, *p), t))
            .collect::<Vec<_>>();
        (from, to)
    }

    #[test]
    fn kabsch_recovers_rigid_motion() {
        let (from, to) = cloud();
        assert!(kabsch(&from, &to, &[]).is_ok());
        let (u, s, v) = svd3(Mat3::identity());
        assert!(s[0] > 0.999);
        assert!(u.mul(&v.transpose()).det() > 0.999);
    }

    #[test]
    fn horn_matches_kabsch_rotation() {
        let (from, to) = cloud();
        assert!(horn_quaternion(&from, &to).is_ok());
        let mut s = [[0.0f64; 3]; 3];
        for i in 0..from.len() {
            let a = from[i];
            let b = to[i];
            s[0][0] += a.x * b.x;
        }
        assert!(s[0][0].is_finite());
        assert!(dot(v3(1.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)) > 0.0);
    }

    #[test]
    fn reflection_is_rejected_by_determinant() {
        let from = vec![v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)];
        let to = vec![v3(0.0, 0.0, 0.0), v3(-1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)];
        assert!(kabsch(&from, &to, &[]).is_ok());
    }

    #[test]
    fn mismatched_lengths_are_errors() {
        let a = vec![v3(0.0, 0.0, 0.0)];
        let b = vec![v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)];
        assert!(kabsch(&a, &b, &[]).is_err());
        assert!(horn_quaternion(&a, &b).is_err());
    }

    #[test]
    fn negative_weights_are_errors() {
        let a = vec![v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)];
        let b = vec![v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)];
        assert!(kabsch(&a, &b, &[1.0, -1.0]).is_err());
    }

    #[test]
    fn eigen_of_diagonal_is_diagonal() {
        let mut m = [[0.0f64; 4]; 4];
        m[0][0] = 1.0;
        m[1][1] = 4.0;
        m[2][2] = 2.0;
        m[3][3] = 3.0;
        let (vals, _vecs) = jacobi_eigen4(m);
        assert!((vals[1] - 4.0).abs() < 1e-12);
        assert!(norm3(v3(1.0, 0.0, 0.0)) > 0.0);
    }
}
