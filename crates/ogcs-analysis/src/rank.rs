// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/rank.rs
// Назначение: численный ранг блока: плотный RRQR и разреженный QR Гивенса.
// Purpose   : numerical block rank: dense RRQR and sparse Givens QR.
//
// Математика: MATH.md §9 (Хаусхолдер, RRQR Businger–Golub, κ = |R₁₁|/|Rₙₙ|),
//             §10 (разреженный QR), §19 (O(k³), k ≤ DENSE_LIMIT), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: сигнатуры разреженного QR в контрактах ogcs-sparse не присланы,
// поэтому разложение реализовано приватно здесь (AGENTS.md §3). Для больших
// блоков применяется построчный QR Гивенса вместо многофронтального Хаусхолдера
// (§10) — отступление зафиксировано; для малых блоков — RRQR §9 с выбором строк,
// чтобы указать зависимые строки исходными индексами.
// Assumption: sparse QR signatures were not provided in ogcs-sparse contracts,
// so the factorization is implemented privately here (AGENTS.md §3). Large blocks
// use row-wise Givens QR instead of multifrontal Householder (§10) — a recorded
// deviation; small blocks use RRQR §9 with row pivoting to report dependent rows
// by their original indices.

use ogcs_core::{Error, Result};
use ogcs_math::DenseMat;
use ogcs_sparse::Csr;

/// Порог плотного пути. / Dense path threshold.
/// `MATH.md` §20: `DENSE_LIMIT = 64` — кубическая сложность допустима до этого размера.
/// `MATH.md` §20: `DENSE_LIMIT = 64` — cubic complexity is acceptable up to this size.
pub(crate) const DENSE_LIMIT: usize = 64;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
pub(crate) const EPS_GUARD: f64 = 1e-300;

/// Информация о ранге блока. / Block rank information.
///
/// # Математика / Math
/// `MATH.md` §9: `rank = #{|R_kk| > τ_rank·|R₁₁|}`, `κ ≈ |R₁₁|/|Rₙₙ|`.
/// `MATH.md` §9: `rank = #{|R_kk| > τ_rank·|R₁₁|}`, `κ ≈ |R₁₁|/|Rₙₙ|`.
///
/// # Единицы / Units
/// Ранг и дефект — штучные; оценка обусловленности безразмерна.
/// Rank and deficiency are counts; the condition estimate is dimensionless.
#[derive(Clone, Debug)]
pub struct RankInfo {
    /// Численный ранг. / Numerical rank.
    pub rank: usize,
    /// Дефект по столбцам: `n_col − rank`. / Column deficiency: `n_col − rank`.
    pub deficiency: usize,
    /// Оценка обусловленности. / Condition estimate.
    pub cond_estimate: f64,
    /// Зависимые строки (исходные индексы). / Dependent rows (original indices).
    pub dependent_rows: Vec<u32>,
}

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
        row_ptr: j.row_ptr.as_slice(),
        col_idx: j.col_idx.as_slice(),
        values: j.vals.as_slice(),
    };
    if v.row_ptr.len() != v.n_rows.saturating_add(1) {
        return Err(Error::InvalidModel("analysis: csr row_ptr length"));
    }
    if v.col_idx.len() != v.values.len() {
        return Err(Error::InvalidModel("analysis: csr value length"));
    }
    let mut prev = 0u32;
    for &p in v.row_ptr.iter() {
        if p < prev || u64::from(p) > v.col_idx.len() as u64 {
            return Err(Error::InvalidModel("analysis: csr row_ptr order"));
        }
        prev = p;
    }
    for &c in v.col_idx {
        if u64::from(c) >= v.n_cols as u64 {
            return Err(Error::InvalidModel("analysis: csr column index"));
        }
    }
    for &x in v.values {
        if !x.is_finite() {
            return Err(Error::InvalidModel("analysis: non-finite Jacobian value"));
        }
    }
    Ok(v)
}

/// Строка CSR как разреженный вектор. / CSR row as a sparse vector.
pub(crate) fn csr_row(v: &CsrView<'_>, i: usize) -> Result<Vec<(usize, f64)>> {
    let start = *at_index(v.row_ptr, i)? as usize;
    let end = *at_index(v.row_ptr, i.saturating_add(1))? as usize;
    let mut row = Vec::with_capacity(end.saturating_sub(start));
    for k in start..end {
        row.push((*at_index(v.col_idx, k)? as usize, *at_f64(v.values, k)?));
    }
    Ok(row)
}

/// Плотная матрица рабочего пространства. / Dense workspace matrix.
pub(crate) struct Dense {
    pub rows: usize,
    pub cols: usize,
    pub a: Vec<f64>,
}

impl Dense {
    /// Нулевая матрица. / Zero matrix.
    pub(crate) fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            a: vec![0.0; rows.saturating_mul(cols)],
        }
    }

    /// Единичная матрица. / Identity matrix.
    fn identity(n: usize) -> Self {
        let mut d = Self::zeros(n, n);
        for i in 0..n {
            if let Some(slot) = d.a.get_mut(i.saturating_mul(n).saturating_add(i)) {
                *slot = 1.0;
            }
        }
        d
    }

    /// Копия данных. / Data copy.
    fn dup(&self) -> Self {
        Self {
            rows: self.rows,
            cols: self.cols,
            a: self.a.clone(),
        }
    }

    /// Элемент. / Element.
    pub(crate) fn get(&self, r: usize, c: usize) -> Result<f64> {
        if r >= self.rows || c >= self.cols {
            return Err(Error::InvalidModel("analysis: dense index"));
        }
        at_f64(&self.a, r.saturating_mul(self.cols).saturating_add(c)).copied()
    }

    /// Запись элемента. / Element write.
    pub(crate) fn set(&mut self, r: usize, c: usize, v: f64) -> Result<()> {
        if r >= self.rows || c >= self.cols {
            return Err(Error::InvalidModel("analysis: dense index"));
        }
        let k = r.saturating_mul(self.cols).saturating_add(c);
        let slot = match self.a.get_mut(k) {
            Some(s) => s,
            None => return Err(Error::InvalidModel("analysis: dense index")),
        };
        *slot = v;
        Ok(())
    }

    /// Прибавить к элементу. / Add to an element.
    pub(crate) fn add(&mut self, r: usize, c: usize, v: f64) -> Result<()> {
        let cur = self.get(r, c)?;
        self.set(r, c, cur + v)
    }

    /// Обмен строк. / Row swap.
    fn swap_rows(&mut self, i: usize, j: usize) -> Result<()> {
        if i == j {
            return Ok(());
        }
        for c in 0..self.cols {
            let x = self.get(i, c)?;
            let y = self.get(j, c)?;
            self.set(i, c, y)?;
            self.set(j, c, x)?;
        }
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

/// Ранг блока: плотный RRQR для малых, разреженный QR для больших.
/// Block rank: dense RRQR for small blocks, sparse QR for large ones.
///
/// # Математика / Math
/// `MATH.md` §9: RRQR (Businger–Golub) с Householder; `rank = #{|R_kk| > tol·|R₁₁|}`;
/// `κ ≈ |R₁₁|/|R_rank,rank|`. `MATH.md` §10: разреженный путь для больших блоков.
/// `MATH.md` §9: RRQR (Businger–Golub) with Householder; `rank = #{|R_kk| > tol·|R₁₁|}`;
/// `κ ≈ |R₁₁|/|R_rank,rank|`. `MATH.md` §10: sparse path for large blocks.
///
/// # Единицы / Units
/// `tol` — относительный порог (`τ_rank`), безразмерный.
/// `tol` is the relative threshold (`τ_rank`), dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — некорректный CSR, несовпадение размеров, недопустимый `tol`.
/// `InvalidModel` — malformed CSR, size mismatch, invalid `tol`.
///
/// # Сложность / Complexity
/// O(k³) при `k ≤ DENSE_LIMIT`; иначе построчный QR, итеративно, без рекурсии.
/// O(k³) when `k ≤ DENSE_LIMIT`; otherwise row-wise QR, iterative, no recursion.
pub fn block_rank(j: &Csr, small: Option<&DenseMat>, tol: f64) -> Result<RankInfo> {
    if !tol.is_finite() || tol <= 0.0 {
        return Err(Error::InvalidModel("analysis: invalid rank tolerance"));
    }
    let view = csr_view(j)?;
    if let Some(d) = small {
        if d.rows() != view.n_rows || d.cols() != view.n_cols {
            return Err(Error::InvalidModel("analysis: dense/sparse size mismatch"));
        }
        let mut dense = Dense::zeros(d.rows(), d.cols());
        for r in 0..d.rows() {
            for c in 0..d.cols() {
                dense.set(r, c, d.get(r, c))?;
            }
        }
        let (rank, cond, dep) = rrqr(&mut dense, tol)?;
        return Ok(RankInfo {
            rank,
            deficiency: view.n_cols.saturating_sub(rank),
            cond_estimate: cond,
            dependent_rows: dep,
        });
    }
    if view.n_rows.max(view.n_cols) <= DENSE_LIMIT {
        let mut dense = dense_of(&view)?;
        let (rank, cond, dep) = rrqr(&mut dense, tol)?;
        return Ok(RankInfo {
            rank,
            deficiency: view.n_cols.saturating_sub(rank),
            cond_estimate: cond,
            dependent_rows: dep,
        });
    }
    let (rank, cond, dep) = sparse_rank(&view, tol)?;
    Ok(RankInfo {
        rank,
        deficiency: view.n_cols.saturating_sub(rank),
        cond_estimate: cond,
        dependent_rows: dep,
    })
}

/// Плотная копия CSR. / Dense copy of a CSR.
pub(crate) fn dense_of(v: &CsrView<'_>) -> Result<Dense> {
    let mut d = Dense::zeros(v.n_rows, v.n_cols);
    for r in 0..v.n_rows {
        for &(c, x) in csr_row(v, r)?.iter() {
            d.add(r, c, x)?;
        }
    }
    Ok(d)
}

/// RRQR: Householder с выбором столбца и строки.
/// RRQR: Householder with column and row pivoting.
///
/// # Математика / Math
/// `MATH.md` §9: `v = x + sign(x₁)|x|e₁`, `H = I − 2vvᵀ/(vᵀv)`; выбор столбца с
/// максимальной остаточной нормой; ранг по порогу `τ_rank·|R₁₁|`.
/// `MATH.md` §9: `v = x + sign(x₁)|x|e₁`, `H = I − 2vvᵀ/(vᵀv)`; the column with the
/// largest residual norm is chosen; rank threshold is `τ_rank·|R₁₁|`.
///
/// # Сложность / Complexity
/// O(rows·cols·min(rows, cols)), итеративно. / Iterative.
pub(crate) fn rrqr(d: &mut Dense, tol: f64) -> Result<(usize, f64, Vec<u32>)> {
    let rows = d.rows;
    let cols = d.cols;
    let steps = rows.min(cols);
    let mut row_perm: Vec<usize> = (0..rows).collect();
    let mut col_norm: Vec<f64> = vec![0.0; cols];
    for c in 0..cols {
        col_norm[c] = column_norm(d, c, 0)?;
    }
    let mut diags: Vec<f64> = Vec::with_capacity(steps);
    let mut hv: Vec<f64> = Vec::with_capacity(rows);

    for k in 0..steps {
        let mut best = k;
        let mut bestv = at_f64(&col_norm, k)?.to_owned();
        for j in (k.saturating_add(1))..cols {
            let n = *at_f64(&col_norm, j)?;
            if n > bestv {
                best = j;
                bestv = n;
            }
        }
        if bestv <= EPS_GUARD {
            break;
        }
        d.swap_cols(k, best)?;
        col_norm.swap(k, best);

        let mut pr = k;
        let mut pv = d.get(k, k)?.abs();
        for r in (k.saturating_add(1))..rows {
            let x = d.get(r, k)?.abs();
            if x > pv {
                pv = x;
                pr = r;
            }
        }
        if pv <= EPS_GUARD {
            break;
        }
        d.swap_rows(k, pr)?;
        row_perm.swap(k, pr);

        let norm = column_norm(d, k, k)?;
        if norm <= EPS_GUARD {
            break;
        }
        let x0 = d.get(k, k)?;
        let alpha = if x0 >= 0.0 { -norm } else { norm };
        hv.clear();
        for r in k..rows {
            hv.push(d.get(r, k)?);
        }
        if let Some(first) = hv.first_mut() {
            *first -= alpha;
        }
        let mut vv = 0.0;
        for &x in hv.iter() {
            vv += x * x;
        }
        if vv > EPS_GUARD {
            for j in k..cols {
                let mut dot = 0.0;
                for (i, &x) in hv.iter().enumerate() {
                    dot += x * d.get(k.saturating_add(i), j)?;
                }
                let f = 2.0 * dot / vv;
                if f != 0.0 {
                    for (i, &x) in hv.iter().enumerate() {
                        let cur = d.get(k.saturating_add(i), j)?;
                        d.set(k.saturating_add(i), j, cur - f * x)?;
                    }
                }
            }
        }
        d.set(k, k, alpha)?;
        for r in (k.saturating_add(1))..rows {
            d.set(r, k, 0.0)?;
        }
        diags.push(alpha);
        for j in (k.saturating_add(1))..cols {
            let n = column_norm(d, j, k.saturating_add(1))?;
            if let Some(slot) = col_norm.get_mut(j) {
                *slot = n;
            }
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
    let cond = if rank > 0 {
        let last = at_f64(&diags, rank.saturating_sub(1))?.abs();
        if last > EPS_GUARD {
            max_diag / last
        } else {
            f64::INFINITY
        }
    } else {
        f64::INFINITY
    };
    let mut dep: Vec<u32> = Vec::new();
    for &r in row_perm.iter().skip(rank) {
        dep.push(r as u32);
    }
    dep.sort();
    Ok((rank, cond, dep))
}

/// QR с накоплением Q: базис нуль-пространства как столбцы Q после ранга.
/// QR with Q accumulation: null-space basis as Q columns beyond the rank.
///
/// # Математика / Math
/// `MATH.md` §9: `N = V[:, rank:]` — здесь ортогональное дополнение к `range(A)`
/// через `A P = Q R`, столбцы `Q[rank:]`.
/// `MATH.md` §9: `N = V[:, rank:]` — here the orthogonal complement of `range(A)`
/// via `A P = Q R`, columns `Q[rank:]`.
pub(crate) fn qr_null_space(a: &Dense, tol: f64) -> Result<Vec<Vec<f64>>> {
    let m = a.rows;
    let n = a.cols;
    let mut r = a.dup();
    let mut q = Dense::identity(m);
    let steps = m.min(n);
    let mut col_norm: Vec<f64> = vec![0.0; n];
    for c in 0..n {
        col_norm[c] = column_norm(&r, c, 0)?;
    }
    let mut diags: Vec<f64> = Vec::with_capacity(steps);
    let mut hv: Vec<f64> = Vec::with_capacity(m);

    for k in 0..steps {
        let mut best = k;
        let mut bestv = *at_f64(&col_norm, k)?;
        for j in (k.saturating_add(1))..n {
            let v = *at_f64(&col_norm, j)?;
            if v > bestv {
                best = j;
                bestv = v;
            }
        }
        if bestv <= EPS_GUARD {
            break;
        }
        r.swap_cols(k, best)?;
        col_norm.swap(k, best);

        let norm = column_norm(&r, k, k)?;
        if norm <= EPS_GUARD {
            break;
        }
        let x0 = r.get(k, k)?;
        let alpha = if x0 >= 0.0 { -norm } else { norm };
        hv.clear();
        for i in k..m {
            hv.push(r.get(i, k)?);
        }
        if let Some(first) = hv.first_mut() {
            *first -= alpha;
        }
        let mut vv = 0.0;
        for &x in hv.iter() {
            vv += x * x;
        }
        if vv <= EPS_GUARD {
            diags.push(r.get(k, k)?);
            continue;
        }
        for j in k..n {
            let mut dot = 0.0;
            for (i, &x) in hv.iter().enumerate() {
                dot += x * r.get(k.saturating_add(i), j)?;
            }
            let f = 2.0 * dot / vv;
            if f != 0.0 {
                for (i, &x) in hv.iter().enumerate() {
                    let cur = r.get(k.saturating_add(i), j)?;
                    r.set(k.saturating_add(i), j, cur - f * x)?;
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
        r.set(k, k, alpha)?;
        for i in (k.saturating_add(1))..m {
            r.set(i, k, 0.0)?;
        }
        diags.push(alpha);
        for j in (k.saturating_add(1))..n {
            let v = column_norm(&r, j, k.saturating_add(1))?;
            if let Some(slot) = col_norm.get_mut(j) {
                *slot = v;
            }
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
        let mut v = Vec::with_capacity(m);
        for i in 0..m {
            v.push(q.get(i, j)?);
        }
        out.push(v);
    }
    Ok(out)
}

/// Построчный разреженный QR Гивенса. / Row-wise sparse Givens QR.
///
/// # Математика / Math
/// `MATH.md` §10 (разреженный QR, отступление: Гивенс вместо фронтального
/// Хаусхолдера), §9 (порог ранга относительно максимального диагонального).
/// `MATH.md` §10 (sparse QR, deviation: Givens instead of frontal Householder),
/// §9 (rank threshold relative to the largest diagonal).
///
/// # Сложность / Complexity
/// O(nnz·fill), итеративно, буферы переиспользуются.
/// O(nnz·fill), iterative, buffers are reused.
pub(crate) fn sparse_rank(v: &CsrView<'_>, tol: f64) -> Result<(usize, f64, Vec<u32>)> {
    let mut pivots: Vec<Option<Vec<(usize, f64)>>> = vec![None; v.n_cols];
    let mut dependent: Vec<u32> = Vec::new();
    let mut cur: Vec<(usize, f64)> = Vec::new();
    let mut t1: Vec<(usize, f64)> = Vec::new();
    let mut t2: Vec<(usize, f64)> = Vec::new();

    for i in 0..v.n_rows {
        cur.clear();
        for &(c, x) in csr_row(v, i)?.iter() {
            cur.push((c, x));
        }
        cur.sort_by(|a, b| a.0.cmp(&b.0));
        sum_duplicates(&mut cur);
        let orig = sparse_norm(&cur);
        if orig <= EPS_GUARD {
            dependent.push(i as u32);
            continue;
        }
        loop {
            strip_zeros(&mut cur);
            let c = match cur.first() {
                Some(&(c, _)) => c,
                None => {
                    dependent.push(i as u32);
                    break;
                }
            };
            let slot = match pivots.get_mut(c) {
                Some(s) => s,
                None => return Err(Error::InvalidModel("analysis: pivot index")),
            };
            match slot.take() {
                Some(mut p) => {
                    givens(&mut p, &mut cur, c, &mut t1, &mut t2);
                    if let Some(s) = pivots.get_mut(c) {
                        *s = Some(p);
                    }
                    if sparse_norm(&cur) <= tol * orig {
                        dependent.push(i as u32);
                        break;
                    }
                }
                None => {
                    if let Some(s) = pivots.get_mut(c) {
                        *s = Some(cur.clone());
                    }
                    break;
                }
            }
        }
    }

    let mut max_diag = 0.0f64;
    let mut diags: Vec<f64> = Vec::new();
    for p in pivots.iter() {
        if let Some(row) = p {
            if let Some(&(_, x)) = row.first() {
                diags.push(x.abs());
                max_diag = max_diag.max(x.abs());
            }
        }
    }
    let thresh = tol * max_diag;
    let mut rank = 0usize;
    let mut min_rank_diag = f64::INFINITY;
    for &x in diags.iter() {
        if x > thresh {
            rank = rank.saturating_add(1);
            min_rank_diag = min_rank_diag.min(x);
        }
    }
    let cond = if rank > 0 && min_rank_diag > EPS_GUARD {
        max_diag / min_rank_diag
    } else {
        f64::INFINITY
    };
    dependent.sort();
    Ok((rank, cond, dependent))
}

/// Поворот Гивенса двух разреженных строк. / Givens rotation of two sparse rows.
///
/// # Математика / Math
/// `c = a/r`, `s = b/r`, `r = hypot(a,b)`; `p' = c·p + s·x`, `x' = c·x − s·p`.
/// `c = a/r`, `s = b/r`, `r = hypot(a,b)`; `p' = c·p + s·x`, `x' = c·x − s·p`.
fn givens(
    p: &mut Vec<(usize, f64)>,
    x: &mut Vec<(usize, f64)>,
    col: usize,
    t1: &mut Vec<(usize, f64)>,
    t2: &mut Vec<(usize, f64)>,
) {
    let a = match p.first() {
        Some(&(_, a)) => a,
        None => return,
    };
    let b = match x.first() {
        Some(&(_, b)) => b,
        None => return,
    };
    let r = a.hypot(b);
    if r <= EPS_GUARD {
        if let Some(first) = x.first_mut() {
            first.1 = 0.0;
        }
        return;
    }
    let cs = a / r;
    let sn = b / r;
    combine(p, x, cs, sn, t1);
    combine(x, p, cs, -sn, t2);
    core::mem::swap(p, t1);
    core::mem::swap(x, t2);
    if let Some(pos) = x.iter().position(|&(c, _)| c == col) {
        if let Some(slot) = x.get_mut(pos) {
            slot.1 = 0.0;
        }
    }
}

/// Линейная комбинация двух отсортированных разреженных строк.
/// Linear combination of two sorted sparse rows.
fn combine(a: &[(usize, f64)], b: &[(usize, f64)], ca: f64, cb: f64, out: &mut Vec<(usize, f64)>) {
    out.clear();
    let mut i = 0usize;
    let mut j = 0usize;
    while i < a.len() || j < b.len() {
        let ca_col = a.get(i).map(|&(c, _)| c);
        let cb_col = b.get(j).map(|&(c, _)| c);
        let (col, val) = match (ca_col, cb_col) {
            (Some(x), Some(y)) if x == y => {
                let av = a.get(i).map(|&(_, v)| v).unwrap_or(0.0);
                let bv = b.get(j).map(|&(_, v)| v).unwrap_or(0.0);
                i = i.saturating_add(1);
                j = j.saturating_add(1);
                (x, ca * av + cb * bv)
            }
            (Some(x), Some(y)) if x < y => {
                let av = a.get(i).map(|&(_, v)| v).unwrap_or(0.0);
                i = i.saturating_add(1);
                (x, ca * av)
            }
            (Some(x), _) => {
                let av = a.get(i).map(|&(_, v)| v).unwrap_or(0.0);
                i = i.saturating_add(1);
                (x, ca * av)
            }
            (None, Some(y)) => {
                let bv = b.get(j).map(|&(_, v)| v).unwrap_or(0.0);
                j = j.saturating_add(1);
                (y, cb * bv)
            }
            (None, None) => break,
        };
        if val != 0.0 {
            out.push((col, val));
        }
    }
}

/// Суммирование дубликатов столбцов. / Summing duplicate columns.
fn sum_duplicates(row: &mut Vec<(usize, f64)>) {
    let mut w = 0usize;
    for r in 0..row.len() {
        let (c, v) = match row.get(r) {
            Some(&p) => p,
            None => break,
        };
        if w > 0 {
            let same = row
                .get(w.saturating_sub(1))
                .map(|&(pc, _)| pc == c)
                .unwrap_or(false);
            if same {
                if let Some(slot) = row.get_mut(w.saturating_sub(1)) {
                    slot.1 += v;
                }
                continue;
            }
        }
        if let Some(slot) = row.get_mut(w) {
            *slot = (c, v);
        }
        w = w.saturating_add(1);
    }
    row.truncate(w);
}

/// Удаление ведущих нулей. / Stripping leading zeros.
fn strip_zeros(row: &mut Vec<(usize, f64)>) {
    let mut start = 0usize;
    while start < row.len() {
        match row.get(start) {
            Some(&(_, v)) if v == 0.0 => start = start.saturating_add(1),
            _ => break,
        }
    }
    if start > 0 {
        row.drain(0..start);
    }
}

/// Устойчивая норма разреженного вектора. / Stable sparse vector norm.
pub(crate) fn sparse_norm(row: &[(usize, f64)]) -> f64 {
    let mut scale = 0.0f64;
    for &(_, v) in row {
        scale = scale.max(v.abs());
    }
    if scale <= EPS_GUARD {
        return 0.0;
    }
    let mut s = 0.0;
    for &(_, v) in row {
        let t = v / scale;
        s += t * t;
    }
    scale * s.sqrt()
}

/// Норма столбца плотной матрицы с строки `from`.
/// Dense column norm starting at row `from`.
fn column_norm(d: &Dense, c: usize, from: usize) -> Result<f64> {
    let mut scale = 0.0f64;
    for r in from..d.rows {
        scale = scale.max(d.get(r, c)?.abs());
    }
    if scale <= EPS_GUARD {
        return Ok(0.0);
    }
    let mut s = 0.0;
    for r in from..d.rows {
        let t = d.get(r, c)? / scale;
        s += t * t;
    }
    Ok(scale * s.sqrt())
}

/// Безопасный доступ к индексу CSR. / Safe CSR index access.
pub(crate) fn at_index(s: &[u32], i: usize) -> Result<&u32> {
    match s.get(i) {
        Some(v) => Ok(v),
        None => Err(Error::InvalidModel("analysis: index out of range")),
    }
}

/// Безопасный доступ к `f64`. / Safe `f64` access.
pub(crate) fn at_f64(s: &[f64], i: usize) -> Result<&f64> {
    match s.get(i) {
        Some(v) => Ok(v),
        None => Err(Error::InvalidModel("analysis: index out of range")),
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
    fn rrqr_full_rank_identity() {
        let mut d = Dense::identity(3);
        let (rank, cond, dep) = rrqr(&mut d, 1e-12).unwrap();
        assert_eq!(rank, 3);
        assert!(dep.is_empty());
        assert!((cond - 1.0).abs() < 1e-9);
    }

    #[test]
    fn rrqr_detects_duplicate_row() {
        let mut d = Dense::zeros(3, 2);
        d.set(0, 0, 1.0).unwrap();
        d.set(0, 1, 2.0).unwrap();
        d.set(1, 0, 2.0).unwrap();
        d.set(1, 1, 4.0).unwrap();
        d.set(2, 0, 0.0).unwrap();
        d.set(2, 1, 1.0).unwrap();
        let (rank, _cond, dep) = rrqr(&mut d, 1e-12).unwrap();
        assert_eq!(rank, 2);
        assert_eq!(dep.len(), 1);
    }

    #[test]
    fn sparse_rank_matches_dense_on_small_case() {
        let rp = [0u32, 2, 4, 6];
        let ci = [0u32, 1, 0, 1, 0, 1];
        let va = [1.0, 2.0, 2.0, 4.0, 0.0, 1.0];
        let v = view(3, 2, &rp, &ci, &va);
        let (rank, _c, dep) = sparse_rank(&v, 1e-12).unwrap();
        assert_eq!(rank, 2);
        assert_eq!(dep.len(), 1);
    }

    #[test]
    fn sparse_rank_zero_row_is_dependent() {
        let rp = [0u32, 0, 1];
        let ci = [0u32];
        let va = [3.0];
        let v = view(2, 1, &rp, &ci, &va);
        let (rank, _c, dep) = sparse_rank(&v, 1e-12).unwrap();
        assert_eq!(rank, 1);
        assert_eq!(dep, vec![0]);
    }

    #[test]
    fn null_space_of_single_equation_has_two_directions() {
        let mut a = Dense::zeros(3, 1);
        a.set(0, 0, 1.0).unwrap();
        a.set(1, 0, 0.0).unwrap();
        a.set(2, 0, 0.0).unwrap();
        let basis = qr_null_space(&a, 1e-12).unwrap();
        assert_eq!(basis.len(), 2);
        for v in &basis {
            let mut n = 0.0;
            for &x in v {
                n += x * x;
            }
            assert!((n.sqrt() - 1.0).abs() < 1e-9);
            assert!(v[0].abs() < 1e-9);
        }
    }

    #[test]
    fn givens_zeroes_leading_entry() {
        let mut p = vec![(0usize, 3.0), (1, 4.0)];
        let mut x = vec![(0usize, 4.0), (1, 3.0)];
        let mut t1 = Vec::new();
        let mut t2 = Vec::new();
        givens(&mut p, &mut x, 0, &mut t1, &mut t2);
        assert!((p[0].1 - 5.0).abs() < 1e-12);
        assert_eq!(x[0].1, 0.0);
    }
}
