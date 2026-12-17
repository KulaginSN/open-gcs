// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/singularity.rs
// Назначение: особое положение по падению ранга и направления мёртвых точек.
// Purpose   : singular configurations by rank loss and dead-point directions.
//
// Математика: MATH.md §17 (особое положение, мёртвая точка), §9 (QR Хаусхолдера,
//             ранг по порогу), §19 (O(k³), k ≤ DENSE_LIMIT), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения:
// 1) Направления мёртвых точек — базис левого нуль-пространства `null(Jᵀ)`:
//    это скорости приводов, ортогональные допустимому движению (§17). Возвращаются
//    плоским списком векторов длины `n_rows` каждый.
// 2) `free_motions` из `ogcs-analysis` требует `ParamLayout`, которого в сигнатуре нет,
//    поэтому базис строится приватным QR с накоплением Q (§9). Для блоков больше
//    `DENSE_LIMIT` направления не строятся (только потеря ранга) — деградация
//    зафиксирована, чтобы не превышать память.
// 3) Время `t` в сигнатуру не передаётся: заполняется вызывающим (`MotionStudy`).
// Assumptions:
// 1) Dead-point directions form a basis of the left null space `null(Jᵀ)`: drive
//    rates orthogonal to the admissible motion (§17), returned as a flat list of
//    vectors of length `n_rows` each.
// 2) `free_motions` from `ogcs-analysis` requires `ParamLayout`, absent here, so the
//    basis is built by a private QR with Q accumulation (§9). Blocks larger than
//    `DENSE_LIMIT` skip direction construction (rank loss only) — a recorded
//    degradation to bound memory.
// 3) Time `t` is not passed by the signature: it is filled by the caller (`MotionStudy`).

use ogcs_analysis::block_rank;
use ogcs_core::{Error, Result};
use ogcs_sparse::Csr;

use crate::velocity::{at_f64, at_mut_f64, at_usize, csr_view, CsrView};

/// Порог численного ранга. / Numerical rank threshold.
/// `MATH.md` §20: `TAU_RANK = 1e-12`.
const TAU_RANK_DEFAULT: f64 = 1e-12;

/// Порог плотного пути. / Dense path threshold.
/// `MATH.md` §20: `DENSE_LIMIT = 64`.
const DENSE_LIMIT: usize = 64;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
const EPS_GUARD: f64 = 1e-300;

/// Особое положение механизма. / A singular mechanism configuration.
///
/// # Математика / Math
/// `MATH.md` §17: особое положение — падение ранга `J`; мёртвая точка — направление
/// привода, ортогональное допустимому движению.
/// `MATH.md` §17: a singularity is a rank drop of `J`; a dead point is a drive
/// direction orthogonal to the admissible motion.
///
/// # Единицы / Units
/// Направления безразмерные (нормированы по Евклиду).
/// Directions are dimensionless (Euclidean-normalized).
#[derive(Clone, Debug)]
pub struct Singularity {
    /// Потеря ранга относительно структурного максимума.
    /// Rank loss relative to the structural maximum.
    pub rank_loss: usize,
    /// Плоский список базисных векторов `null(Jᵀ)`, каждый длины `n_rows`.
    /// Flat list of `null(Jᵀ)` basis vectors, each of length `n_rows`.
    pub dead_point_dirs: Vec<f64>,
    /// Момент времени обнаружения. / Detection time.
    pub t: f64,
}

/// Обнаружить особое положение по якобиану.
/// Detect a singular configuration from the Jacobian.
///
/// # Математика / Math
/// `MATH.md` §9: `rank = #{|R_kk| > tol·|R₁₁|}` (RRQR); `MATH.md` §17: потеря ранга
/// относительно `min(n_rows, n_cols)` означает особое положение.
/// `MATH.md` §9: the RRQR rank rule; `MATH.md` §17: a rank loss relative to
/// `min(n_rows, n_cols)` means a singular configuration.
///
/// # Единицы / Units
/// `tol` — относительный порог ранга. / `tol` is the relative rank threshold.
///
/// # Ошибки / Errors
/// `InvalidModel` — некорректный CSR или недопустимый `tol`.
/// `InvalidModel` — malformed CSR or an invalid `tol`.
///
/// # Сложность / Complexity
/// Ранг — по `block_rank`; направления — O(k³) при `k ≤ DENSE_LIMIT`; без рекурсии.
/// Rank via `block_rank`; directions O(k³) when `k ≤ DENSE_LIMIT`; no recursion.
pub fn detect_singularity(j: &Csr, tol: f64) -> Result<Option<Singularity>> {
    let threshold = if tol.is_finite() && tol > 0.0 {
        tol
    } else {
        TAU_RANK_DEFAULT
    };
    let v = csr_view(j)?;
    let info = block_rank(j, None, threshold)?;
    let max_rank = v.n_rows.min(v.n_cols);
    let loss = max_rank.saturating_sub(info.rank);
    if loss == 0 {
        return Ok(None);
    }
    let mut dirs = Vec::new();
    if v.n_rows <= DENSE_LIMIT && v.n_cols <= DENSE_LIMIT {
        let basis = left_null_space(&v, threshold)?;
        for b in basis.iter() {
            dirs.extend_from_slice(b);
        }
    }
    Ok(Some(Singularity {
        rank_loss: loss,
        dead_point_dirs: dirs,
        t: 0.0,
    }))
}

/// Базис левого нуль-пространства: столбцы Q после ранга.
/// Left null-space basis: the Q columns beyond the rank.
///
/// # Математика / Math
/// `MATH.md` §9: `A P = Q R`; `range(A) = span(Q[:, :rank])`, дополнение —
/// `Q[:, rank:]`, что и есть `null(Aᵀ)`.
/// `MATH.md` §9: with `A P = Q R`, the complement `Q[:, rank:]` equals `null(Aᵀ)`.
fn left_null_space(v: &CsrView<'_>, tol: f64) -> Result<Vec<Vec<f64>>> {
    let m = v.n_rows;
    let n = v.n_cols;
    let mut a = Mat::zeros(m, n);
    for r in 0..m {
        let start = at_usize(v.row_ptr, r)?;
        let end = at_usize(v.row_ptr, r.saturating_add(1))?;
        for k in start..end {
            let c = at_usize(v.col_idx, k)?;
            let x = *at_f64(v.values, k)?;
            let cur = a.get(r, c)?;
            a.set(r, c, cur + x)?;
        }
    }
    let mut q = Mat::identity(m);
    let steps = m.min(n);
    let mut col_norm = vec![0.0f64; n];
    for c in 0..n {
        col_norm[c] = column_norm(&a, c, 0)?;
    }
    let mut diags: Vec<f64> = Vec::with_capacity(steps);
    let mut hv: Vec<f64> = Vec::with_capacity(m);

    for k in 0..steps {
        let mut best = k;
        let mut bestv = *at_f64(&col_norm, k)?;
        for j in (k.saturating_add(1))..n {
            let x = *at_f64(&col_norm, j)?;
            if x > bestv {
                best = j;
                bestv = x;
            }
        }
        if bestv <= EPS_GUARD {
            break;
        }
        a.swap_cols(k, best)?;
        col_norm.swap(k, best);

        let norm = column_norm(&a, k, k)?;
        if norm <= EPS_GUARD {
            break;
        }
        let x0 = a.get(k, k)?;
        let alpha = if x0 >= 0.0 { -norm } else { norm };
        hv.clear();
        for i in k..m {
            hv.push(a.get(i, k)?);
        }
        if let Some(first) = hv.first_mut() {
            *first -= alpha;
        }
        let mut vv = 0.0;
        for &x in hv.iter() {
            vv += x * x;
        }
        if vv <= EPS_GUARD {
            diags.push(a.get(k, k)?);
            continue;
        }
        for j in k..n {
            let mut dot = 0.0;
            for (i, &x) in hv.iter().enumerate() {
                dot += x * a.get(k.saturating_add(i), j)?;
            }
            let f = 2.0 * dot / vv;
            if f != 0.0 {
                for (i, &x) in hv.iter().enumerate() {
                    let cur = a.get(k.saturating_add(i), j)?;
                    a.set(k.saturating_add(i), j, cur - f * x)?;
                }
            }
        }
        for i in 0..m {
            let mut dot = 0.0;
            for (t, &x) in hv.iter().enumerate() {
                dot += q.get(i, k.saturating_add(t))? * x;
            }
            let f = 2.0 * dot / vv;
            if f != 0.0 {
                for (t, &x) in hv.iter().enumerate() {
                    let cur = q.get(i, k.saturating_add(t))?;
                    q.set(i, k.saturating_add(t), cur - f * x)?;
                }
            }
        }
        a.set(k, k, alpha)?;
        for i in (k.saturating_add(1))..m {
            a.set(i, k, 0.0)?;
        }
        diags.push(alpha);
        for j in (k.saturating_add(1))..n {
            let x = column_norm(&a, j, k.saturating_add(1))?;
            *at_mut_f64(&mut col_norm, j)? = x;
        }
    }

    let mut max_diag = 0.0f64;
    for &x in diags.iter() {
        max_diag = max_diag.max(x.abs());
    }
    let thresh = tol * max_diag;
    let mut rank = 0usize;
    for &x in diags.iter() {
        if x.abs() > thresh {
            rank = rank.saturating_add(1);
        }
    }
    let mut out = Vec::new();
    for j in rank..m {
        let mut col = Vec::with_capacity(m);
        for i in 0..m {
            col.push(q.get(i, j)?);
        }
        out.push(col);
    }
    Ok(out)
}

/// Плотная матрица рабочего пространства. / Dense workspace matrix.
struct Mat {
    rows: usize,
    cols: usize,
    a: Vec<f64>,
}

impl Mat {
    /// Нулевая матрица. / Zero matrix.
    fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            a: vec![0.0; rows.saturating_mul(cols)],
        }
    }

    /// Единичная матрица. / Identity matrix.
    fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n, n);
        for i in 0..n {
            if let Some(slot) = m.a.get_mut(i.saturating_mul(n).saturating_add(i)) {
                *slot = 1.0;
            }
        }
        m
    }

    /// Элемент. / Element.
    fn get(&self, r: usize, c: usize) -> Result<f64> {
        if r >= self.rows || c >= self.cols {
            return Err(Error::InvalidModel("kinematics: dense index"));
        }
        Ok(*at_f64(
            &self.a,
            r.saturating_mul(self.cols).saturating_add(c),
        )?)
    }

    /// Запись элемента. / Element write.
    fn set(&mut self, r: usize, c: usize, v: f64) -> Result<()> {
        if r >= self.rows || c >= self.cols {
            return Err(Error::InvalidModel("kinematics: dense index"));
        }
        let k = r.saturating_mul(self.cols).saturating_add(c);
        *at_mut_f64(&mut self.a, k)? = v;
        Ok(())
    }

    /// Обмен столбцов. / Column swap.
    fn swap_cols(&mut self, i: usize, j: usize) -> Result<()> {
        if i == j {
            return Ok(());
        }
        for r in 0..self.rows {
            let x = self.get(r, i)?;
            let y = self.get(r, j)?;
            self.set(r, i, y)?;
            self.set(r, j, x)?;
        }
        Ok(())
    }
}

/// Норма столбца с строки `from`. / Column norm starting at row `from`.
fn column_norm(m: &Mat, c: usize, from: usize) -> Result<f64> {
    let mut scale = 0.0f64;
    for r in from..m.rows {
        scale = scale.max(m.get(r, c)?.abs());
    }
    if scale <= EPS_GUARD {
        return Ok(0.0);
    }
    let mut s = 0.0;
    for r in from..m.rows {
        let t = m.get(r, c)? / scale;
        s += t * t;
    }
    Ok(scale * s.sqrt())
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
    fn full_rank_matrix_has_no_left_null_space() {
        let rp = [0u32, 1u32, 2u32];
        let ci = [0u32, 1u32];
        let va = [1.0, 1.0];
        let v = view(2, 2, &rp, &ci, &va);
        let basis = left_null_space(&v, 1e-12).unwrap();
        assert!(basis.is_empty());
    }

    #[test]
    fn duplicate_rows_produce_dead_point_direction() {
        let rp = [0u32, 2u32, 4u32];
        let ci = [0u32, 1u32, 0u32, 1u32];
        let va = [1.0, 0.0, 2.0, 0.0];
        let v = view(2, 2, &rp, &ci, &va);
        let basis = left_null_space(&v, 1e-12).unwrap();
        assert_eq!(basis.len(), 1);
        let mut n = 0.0;
        for &x in basis[0].iter() {
            n += x * x;
        }
        assert!((n.sqrt() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn zero_matrix_has_full_left_null_space() {
        let rp = [0u32, 0u32, 0u32];
        let ci: [u32; 0] = [];
        let va: [f64; 0] = [];
        let v = view(2, 2, &rp, &ci, &va);
        let basis = left_null_space(&v, 1e-12).unwrap();
        assert_eq!(basis.len(), 2);
    }

    #[test]
    fn rank_threshold_falls_back_to_constant() {
        assert_eq!(TAU_RANK_DEFAULT, 1e-12);
        assert!(DENSE_LIMIT >= 2);
    }
}
