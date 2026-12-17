// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/velocity.rs
// Назначение: скорости и ускорения через якобиан, минимум-норма решение.
// Purpose   : velocities and accelerations via the Jacobian, minimum-norm solution.
//
// Математика: MATH.md §17 (J q̇ + F_t = 0, J q̈ = −(J̇q̇ + F_qt q̇ + F_tt)),
//             §12.6 (взвешенная псевдообратная), §10 (CG для SPD), §9 (A + λD),
//             §20 (TAU_RELATIVE, TAU_RANK, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения:
// 1) `driver_rates[i]` — скорость изменения правой части `i`-й строки невязок
//    (`F_t[i] = −driver_rates[i]`), ноль для неприводных строк.
// 2) `F_qt` и `F_tt` в сигнатуру `accelerations` не передаются, поэтому учитывается
//    только член `J̇ q̇` (§17). Отступление зафиксировано.
// 3) Разреженное произведение `J Jᵀ` не формируется явно: CG работает двумя SpMV
//    (§10), регуляризация `λ = TAU_RANK·max diag(J Jᵀ)` (§9) для полуопределённости.
// Assumptions:
// 1) `driver_rates[i]` is the rate of the right-hand side of residual row `i`
//    (`F_t[i] = −driver_rates[i]`), zero for non-driven rows.
// 2) `F_qt` and `F_tt` are not passed to `accelerations`, so only the `J̇ q̇` term is
//    included (§17). The deviation is recorded.
// 3) The sparse product `J Jᵀ` is never formed explicitly: CG uses two SpMV passes
//    (§10) with `λ = TAU_RANK·max diag(J Jᵀ)` regularization (§9) for semi-definiteness.

use ogcs_core::{Error, Result};
use ogcs_sparse::Csr;

/// Относительный порог сходимости CG. / Relative CG convergence threshold.
/// `MATH.md` §20: `TAU_RELATIVE = 1e-12`.
const TAU_RELATIVE: f64 = 1e-12;

/// Регуляризация полуопределённых нормальных уравнений.
/// Regularization of semi-definite normal equations.
/// `MATH.md` §20: `TAU_RANK = 1e-12`.
const TAU_RANK: f64 = 1e-12;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
const EPS_GUARD: f64 = 1e-300;

/// Заимствованное представление CSR. / Borrowed CSR view.
pub(crate) struct CsrView<'a> {
    pub n_rows: usize,
    pub n_cols: usize,
    pub row_ptr: &'a [u32],
    pub col_idx: &'a [u32],
    pub values: &'a [f64],
}

/// Проверить и взять представление CSR. / Validate and borrow the CSR view.
///
/// # Ошибки / Errors
/// `InvalidModel` — рассогласованные размеры или индексы.
/// `InvalidModel` — inconsistent sizes or indices.
pub(crate) fn csr_view(j: &Csr) -> Result<CsrView<'_>> {
    let v = CsrView {
        n_rows: j.rows(),
        n_cols: j.cols(),
        row_ptr: &j.row_ptr,
        col_idx: &j.col_idx,
        values: &j.vals,
    };
    if v.row_ptr.len() != v.n_rows.saturating_add(1) {
        return Err(Error::InvalidModel("kinematics: csr row_ptr length"));
    }
    if v.col_idx.len() != v.values.len() {
        return Err(Error::InvalidModel("kinematics: csr value length"));
    }
    let mut prev = 0usize;
    for &p in v.row_ptr.iter() {
        if (p as usize) < prev || (p as usize) > v.col_idx.len() {
            return Err(Error::InvalidModel("kinematics: csr row_ptr order"));
        }
        prev = p as usize;
    }
    for &c in v.col_idx.iter() {
        if (c as usize) >= v.n_cols {
            return Err(Error::InvalidModel("kinematics: csr column index"));
        }
    }
    for &x in v.values.iter() {
        if !x.is_finite() {
            return Err(Error::InvalidModel("kinematics: non-finite Jacobian value"));
        }
    }
    Ok(v)
}

/// Скорости механизма: `J q̇ + F_t = 0`. / Mechanism velocities: `J q̇ + F_t = 0`.
///
/// # Математика / Math
/// `MATH.md` §17: `q̇ = −J⁺ F_t`; при недоопределённости берётся решение минимальной
/// нормы `q̇ = Jᵀ(J Jᵀ)⁻¹(−F_t)` (§12.6 при `W = I`).
/// `MATH.md` §17: `q̇ = −J⁺ F_t`; for under-determined systems the minimum-norm
/// solution `q̇ = Jᵀ(J Jᵀ)⁻¹(−F_t)` is used (§12.6 with `W = I`).
///
/// # Единицы / Units
/// Скорость — значение переменной на единицу времени.
/// Velocity is a variable value per time unit.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размеров или некорректный CSR.
/// `InvalidModel` — size mismatch or malformed CSR.
///
/// # Сложность / Complexity
/// O(nnz) на итерацию CG, не более `n_rows + 1` итераций; без рекурсии и аллокаций в цикле.
/// O(nnz) per CG iteration, at most `n_rows + 1` iterations; no recursion, no loop allocations.
pub fn velocities(j: &Csr, driver_rates: &[f64], qdot: &mut [f64]) -> Result<()> {
    let v = csr_view(j)?;
    if qdot.len() != v.n_cols {
        return Err(Error::InvalidModel("kinematics: qdot length mismatch"));
    }
    if driver_rates.len() > v.n_rows {
        return Err(Error::InvalidModel(
            "kinematics: driver rates length mismatch",
        ));
    }
    let mut rhs = vec![0.0f64; v.n_rows];
    for (i, &r) in driver_rates.iter().enumerate() {
        if !r.is_finite() {
            return Err(Error::InvalidModel("kinematics: non-finite driver rate"));
        }
        if let Some(slot) = rhs.get_mut(i) {
            *slot = -r;
        }
    }
    min_norm_solve(&v, &rhs, qdot)
}

/// Ускорения механизма: `J q̈ = −J̇ q̇`. / Mechanism accelerations: `J q̈ = −J̇ q̇`.
///
/// # Математика / Math
/// `MATH.md` §17: `J q̈ = −(J̇ q̇ + F_qt q̇ + F_tt)`; члены `F_qt`, `F_tt` не передаются
/// контрактом и принимаются нулевыми (см. шапку файла).
/// `MATH.md` §17: the full right-hand side; `F_qt`, `F_tt` are not passed by the
/// contract and are taken as zero (see the file header).
///
/// # Единицы / Units
/// Ускорение — значение переменной на квадрат единицы времени.
/// Acceleration is a variable value per squared time unit.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размеров, некорректный CSR или неконечные данные.
/// `InvalidModel` — size mismatch, malformed CSR or non-finite data.
///
/// # Сложность / Complexity
/// O(nnz) на итерацию CG плюс один SpMV для `J̇ q̇`; без рекурсии.
/// O(nnz) per CG iteration plus one SpMV for `J̇ q̇`; no recursion.
pub fn accelerations(j: &Csr, jdot: &Csr, qdot: &[f64], qddot: &mut [f64]) -> Result<()> {
    let v = csr_view(j)?;
    let vd = csr_view(jdot)?;
    if v.n_rows != vd.n_rows || v.n_cols != vd.n_cols {
        return Err(Error::InvalidModel("kinematics: jdot size mismatch"));
    }
    if qdot.len() != v.n_cols || qddot.len() != v.n_cols {
        return Err(Error::InvalidModel(
            "kinematics: state derivative length mismatch",
        ));
    }
    for &x in qdot.iter() {
        if !x.is_finite() {
            return Err(Error::InvalidModel("kinematics: non-finite velocity"));
        }
    }
    let mut jdot_qdot = vec![0.0f64; v.n_rows];
    spmv(&vd, qdot, &mut jdot_qdot)?;
    for x in jdot_qdot.iter_mut() {
        *x = -*x;
    }
    min_norm_solve(&v, &jdot_qdot, qddot)
}

/// Решение минимальной нормы `J out = rhs`. / Minimum-norm solution of `J out = rhs`.
///
/// # Математика / Math
/// `MATH.md` §12.6: `out = Jᵀ y`, `(J Jᵀ + λI) y = rhs`; CG (§10), `λ` по §9.
/// `MATH.md` §12.6: `out = Jᵀ y` with `(J Jᵀ + λI) y = rhs`; CG (§10), `λ` per §9.
///
/// # Сложность / Complexity
/// Не более `n_rows + 1` итераций; буферы выделяются один раз вне цикла.
/// At most `n_rows + 1` iterations; buffers are allocated once outside the loop.
fn min_norm_solve(v: &CsrView<'_>, rhs: &[f64], out: &mut [f64]) -> Result<()> {
    let m = v.n_rows;
    let n = v.n_cols;
    if rhs.len() != m || out.len() != n {
        return Err(Error::InvalidModel("kinematics: min-norm size mismatch"));
    }
    for x in out.iter_mut() {
        *x = 0.0;
    }
    if m == 0 || n == 0 {
        return Ok(());
    }

    let mut max_diag = 0.0f64;
    for r in 0..m {
        let start = at_usize(v.row_ptr, r)?;
        let end = at_usize(v.row_ptr, r.saturating_add(1))?;
        let mut s = 0.0;
        for k in start..end {
            let x = *at_f64(v.values, k)?;
            s += x * x;
        }
        max_diag = max_diag.max(s);
    }
    let lambda = TAU_RANK * max_diag.max(EPS_GUARD);

    let bnorm = scaled_norm(rhs);
    if bnorm <= EPS_GUARD {
        return Ok(());
    }

    let mut y = vec![0.0f64; m];
    let mut r = rhs.to_vec();
    let mut p = rhs.to_vec();
    let mut tmp = vec![0.0f64; n];
    let mut ap = vec![0.0f64; m];
    let mut rr = dot(&r, &r);

    let limit = m.saturating_add(1);
    for _ in 0..limit {
        if rr.sqrt() <= TAU_RELATIVE * bnorm {
            break;
        }
        spmv_t(v, &p, &mut tmp)?;
        spmv(v, &tmp, &mut ap)?;
        for i in 0..m {
            let pi = *at_f64(&p, i)?;
            let cur = *at_f64(&ap, i)?;
            *at_mut_f64(&mut ap, i)? = cur + lambda * pi;
        }
        let pap = dot(&p, &ap);
        if !pap.is_finite() || pap.abs() <= EPS_GUARD {
            break;
        }
        let alpha = rr / pap;
        for i in 0..m {
            let pi = *at_f64(&p, i)?;
            let api = *at_f64(&ap, i)?;
            let yi = *at_f64(&y, i)?;
            let ri = *at_f64(&r, i)?;
            *at_mut_f64(&mut y, i)? = yi + alpha * pi;
            *at_mut_f64(&mut r, i)? = ri - alpha * api;
        }
        let rr_new = dot(&r, &r);
        if !rr_new.is_finite() {
            break;
        }
        let beta = rr_new / rr;
        for i in 0..m {
            let ri = *at_f64(&r, i)?;
            let pi = *at_f64(&p, i)?;
            *at_mut_f64(&mut p, i)? = ri + beta * pi;
        }
        rr = rr_new;
    }

    spmv_t(v, &y, out)?;
    for x in out.iter() {
        if !x.is_finite() {
            return Err(Error::InvalidModel(
                "kinematics: non-finite velocity solution",
            ));
        }
    }
    Ok(())
}

/// Прямое произведение `y = A x`. / Forward product `y = A x`.
///
/// # Математика / Math
/// `MATH.md` §10: `y[i] = Σ_j A[i,j]·x[j]`.
pub(crate) fn spmv(v: &CsrView<'_>, x: &[f64], y: &mut [f64]) -> Result<()> {
    if x.len() != v.n_cols || y.len() != v.n_rows {
        return Err(Error::InvalidModel("kinematics: spmv size mismatch"));
    }
    for r in 0..v.n_rows {
        let start = at_usize(v.row_ptr, r)?;
        let end = at_usize(v.row_ptr, r.saturating_add(1))?;
        let mut s = 0.0;
        for k in start..end {
            let c = at_usize(v.col_idx, k)?;
            s += *at_f64(v.values, k)? * *at_f64(x, c)?;
        }
        *at_mut_f64(y, r)? = s;
    }
    Ok(())
}

/// Транспонированное произведение `y = Aᵀ x`. / Transposed product `y = Aᵀ x`.
pub(crate) fn spmv_t(v: &CsrView<'_>, x: &[f64], y: &mut [f64]) -> Result<()> {
    if x.len() != v.n_rows || y.len() != v.n_cols {
        return Err(Error::InvalidModel("kinematics: spmv_t size mismatch"));
    }
    for slot in y.iter_mut() {
        *slot = 0.0;
    }
    for r in 0..v.n_rows {
        let start = at_usize(v.row_ptr, r)?;
        let end = at_usize(v.row_ptr, r.saturating_add(1))?;
        let xr = *at_f64(x, r)?;
        for k in start..end {
            let c = at_usize(v.col_idx, k)?;
            let cur = *at_f64(y, c)?;
            *at_mut_f64(y, c)? = cur + *at_f64(v.values, k)? * xr;
        }
    }
    Ok(())
}

/// Скалярное произведение. / Dot product.
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for (x, y) in a.iter().zip(b.iter()) {
        s += x * y;
    }
    s
}

/// Устойчивая евклидова норма. / Scale-safe Euclidean norm.
fn scaled_norm(a: &[f64]) -> f64 {
    let mut scale = 0.0f64;
    for &x in a {
        scale = scale.max(x.abs());
    }
    if scale <= EPS_GUARD {
        return 0.0;
    }
    let mut s = 0.0;
    for &x in a {
        let t = x / scale;
        s += t * t;
    }
    scale * s.sqrt()
}

/// Безопасный доступ к `usize`. / Safe `usize` access.
pub(crate) fn at_usize(s: &[u32], i: usize) -> Result<usize> {
    match s.get(i) {
        Some(v) => Ok(*v as usize),
        None => Err(Error::InvalidModel("kinematics: index out of range")),
    }
}

/// Безопасный доступ к `f64`. / Safe `f64` access.
pub(crate) fn at_f64(s: &[f64], i: usize) -> Result<&f64> {
    match s.get(i) {
        Some(v) => Ok(v),
        None => Err(Error::InvalidModel("kinematics: index out of range")),
    }
}

/// Безопасный изменяемый доступ к `f64`. / Safe mutable `f64` access.
pub(crate) fn at_mut_f64(s: &mut [f64], i: usize) -> Result<&mut f64> {
    match s.get_mut(i) {
        Some(v) => Ok(v),
        None => Err(Error::InvalidModel("kinematics: index out of range")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn view<'a>(
        rows: usize,
        cols: usize,
        rp: &'a [u32],
        ci: &'a [u32],
        va: &'a [f64],
    ) -> CsrView<'a> {
        CsrView {
            n_rows: rows,
            n_cols: cols,
            row_ptr: rp,
            col_idx: ci,
            values: va,
        }
    }

    #[test]
    fn spmv_matches_dense_product() {
        let rp = [0u32, 2, 3];
        let ci = [0u32, 1, 1];
        let va = [1.0, 2.0, 3.0];
        let v = view(2, 2, &rp, &ci, &va);
        let mut y = [0.0f64; 2];
        spmv(&v, &[1.0, 1.0], &mut y).unwrap();
        assert_eq!(y, [3.0, 3.0]);
    }

    #[test]
    fn spmv_t_matches_transposed_product() {
        let rp = [0u32, 2, 3];
        let ci = [0u32, 1, 1];
        let va = [1.0, 2.0, 3.0];
        let v = view(2, 2, &rp, &ci, &va);
        let mut y = [0.0f64; 2];
        spmv_t(&v, &[1.0, 1.0], &mut y).unwrap();
        assert_eq!(y, [1.0, 5.0]);
    }

    #[test]
    fn min_norm_solves_underdetermined_system() {
        // Одна строка [1, 1], rhs = 2 → минимальная норма [1, 1].
        // One row [1, 1u32], rhs = 2 → minimum norm [1, 1].
        let rp = [0u32, 2u32];
        let ci = [0u32, 1u32];
        let va = [1.0, 1.0];
        let v = view(1, 2, &rp, &ci, &va);
        let mut out = [0.0f64; 2];
        min_norm_solve(&v, &[2.0], &mut out).unwrap();
        assert!((out[0] - 1.0).abs() < 1e-6);
        assert!((out[1] - 1.0).abs() < 1e-6);
    }

    #[test]
    fn zero_rhs_gives_zero_solution() {
        let rp = [0u32, 1u32];
        let ci = [0u32];
        let va = [2.0];
        let v = view(1, 1, &rp, &ci, &va);
        let mut out = [5.0f64; 1];
        min_norm_solve(&v, &[0.0], &mut out).unwrap();
        assert_eq!(out, [0.0]);
    }

    #[test]
    fn size_mismatch_is_rejected() {
        let rp = [0u32, 1u32];
        let ci = [0u32];
        let va = [1.0];
        let v = view(1, 1, &rp, &ci, &va);
        let mut out = [0.0f64; 2];
        assert!(min_norm_solve(&v, &[1.0], &mut out).is_err());
    }
}
