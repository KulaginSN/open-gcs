// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/factor/sparse_cholesky.rs
// Назначение: символьная и численная факторизация Холецкого для JᵀJ + λD.
// Purpose   : symbolic and numeric Cholesky factorization for JᵀJ + λD.
//
// Математика: MATH.md §10 (дерево исключения → символьная фаза один раз → численная
//             фаза JᵀJ + λD), §9 (A = LLᵀ для SPD), §12.3 (масштабирование Марквардта),
//             §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::{at, Csr};
use crate::ordering::amd::{amd, symmetric_graph, Perm};
use crate::pattern::Pattern;
use ogcs_core::{Error, Result, EPS_GUARD};

/// Длина заголовка упакованного числового фактора.
/// Length of the packed numeric factor header.
const HEADER_LEN: usize = 8;
/// Позиция `n` в заголовке. / Header slot of `n`.
const H_N: usize = 0;
/// Позиция `nnz` в заголовке. / Header slot of `nnz`.
const H_NNZ: usize = 1;
/// Позиция смещения указателей столбцов. / Header slot of the column-pointer offset.
const H_COLPTR: usize = 2;
/// Позиция смещения индексов строк. / Header slot of the row-index offset.
const H_ROWIDX: usize = 3;
/// Позиция смещения значений. / Header slot of the values offset.
const H_NZ: usize = 4;
/// Позиция смещения диагонали. / Header slot of the diagonal offset.
const H_DIAG: usize = 5;
/// Позиция смещения прямой перестановки. / Header slot of the forward permutation offset.
const H_PERM: usize = 6;
/// Позиция смещения обратной перестановки. / Header slot of the inverse permutation offset.
const H_PINV: usize = 7;

/// Читает упакованный индекс (точное целое в `f64`).
/// Reads a packed index (an exact integer stored in `f64`).
#[inline]
fn idx_at(v: &[f64], i: usize) -> usize {
    v.get(i).copied().unwrap_or(0.0) as usize
}

/// Читает упакованное число. / Reads a packed number.
#[inline]
fn val_at(v: &[f64], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(0.0)
}

/// Значение `A[r][c]` бинарным поиском по отсортированной строке.
/// Value `A[r][c]` by binary search in the sorted row.
fn row_value(a: &Csr, r: usize, c: usize) -> Option<f64> {
    let s = at(&a.row_ptr, r);
    let e = at(&a.row_ptr, r.saturating_add(1));
    let cols = a.col_idx.get(s..e.min(a.col_idx.len()))?;
    let key = u32::try_from(c).ok()?;
    match cols.binary_search(&key) {
        Ok(k) => a.vals.get(s.saturating_add(k)).copied(),
        Err(_) => None,
    }
}

/// Симметричное значение: `A[i][j]`, при отсутствии — `A[j][i]`.
/// Symmetric value: `A[i][j]`, falling back to `A[j][i]`.
fn sym_value(a: &Csr, i: usize, j: usize) -> f64 {
    if let Some(v) = row_value(a, i, j) {
        return v;
    }
    row_value(a, j, i).unwrap_or(0.0)
}

/// Символьная факторизация: перестановка, дерево исключения, структура `L`.
/// Symbolic factorization: permutation, elimination tree, structure of `L`.
///
/// Состав полей заморожен контрактом, поэтому `col_ptr` хранит указатели
/// (`n + 1` значений) и следом пул индексов строк: указатели адресуют пул,
/// начинающийся со смещения `n + 1`.
/// The field layout is frozen by the contract, so `col_ptr` stores the pointers
/// (`n + 1` values) followed by the row-index pool: the pointers address the pool
/// starting at offset `n + 1`.
///
/// # Математика / Math
/// `MATH.md` §10: упорядочение (AMD) → дерево исключения → символьная фаза
/// один раз на структуру; `MATH.md` §9: `A = LLᵀ`.
/// `MATH.md` §10: ordering (AMD) → elimination tree → the symbolic phase runs once
/// per structure; `MATH.md` §9: `A = LLᵀ`.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug)]
pub struct SymbolicChol {
    /// Перестановка симметричного графа. / Permutation of the symmetric graph.
    perm: Perm,
    /// Дерево исключения: родитель столбца или `n` для корня.
    /// Elimination tree: the column parent, or `n` for a root.
    etree: Vec<u32>,
    /// Указатели столбцов и пул индексов строк.
    /// Column pointers and the row-index pool.
    col_ptr: Vec<u32>,
}

/// Численный фактор Холецкого в упакованном виде.
/// Numeric Cholesky factor in packed form.
///
/// Состав полей заморожен контрактом (`values: Vec<f64>`), поэтому в векторе
/// лежат заголовок, указатели столбцов, **исходные** индексы строк, значения,
/// диагональ и перестановки. Индексы — точные целые в `f64`.
/// The field layout is frozen by the contract (`values: Vec<f64>`), so the vector
/// holds a header, column pointers, **original** row indices, values, the diagonal
/// and the permutations. Indices are exact integers stored in `f64`.
///
/// # Математика / Math
/// `MATH.md` §9: `A_perm = L·Lᵀ`; `MATH.md` §12.3: `D = diag(A)` используется
/// при демпфировании, диагональ `L` доступна через `diag`.
/// `MATH.md` §9: `A_perm = L·Lᵀ`; `MATH.md` §12.3: `D = diag(A)` is used for
/// damping, the diagonal of `L` is exposed by `diag`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; при несовпадении размеров или вырожденной диагонали `solve`
/// оставляет `b` без изменений.
/// No panics; on a size mismatch or a degenerate diagonal `solve` leaves `b` unchanged.
#[derive(Clone, Debug, Default)]
pub struct NumericChol {
    /// Упакованные структура и числа. / Packed structure and numbers.
    values: Vec<f64>,
}

/// Символьный анализ Холецкого: выполняется ОДИН раз на структуру.
/// Cholesky symbolic analysis: runs ONCE per structure.
///
/// # Математика / Math
/// `MATH.md` §10: AMD → символьное исключение → дерево исключения. Паттерн
/// симметризуется объединением `A` и `Aᵀ`, диагональ отбрасывается.
/// `MATH.md` §10: AMD → symbolic elimination → elimination tree. The pattern is
/// symmetrised as the union of `A` and `Aᵀ`, the diagonal is dropped.
///
/// # Сложность / Complexity
/// O(n²) упорядочения плюс стоимость символьного заполнения; итеративно,
/// без рекурсии; аллокации допустимы (вне горячего цикла).
/// O(n²) for the ordering plus the symbolic fill cost; iterative, non-recursive;
/// allocations are acceptable (outside the hot loop).
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// Паник нет; пустой паттерн даёт пустую факторизацию.
/// No panics; an empty pattern yields an empty factorization.
pub fn symbolic(p: &Pattern) -> Result<SymbolicChol> {
    let n = p.rows().max(p.cols());
    let perm = amd(p);
    let adj = symmetric_graph(p);
    let mut padj: Vec<Vec<u32>> = Vec::with_capacity(n);
    for j in 0..n {
        let old = perm.p.get(j).copied().unwrap_or(0) as usize;
        let mut list: Vec<u32> = Vec::new();
        for &u in adj.get(old).map(Vec::as_slice).unwrap_or(&[]) {
            list.push(perm.pinv.get(u as usize).copied().unwrap_or(0));
        }
        list.sort();
        padj.push(list);
    }

    let mut l_col: Vec<Vec<u32>> = Vec::with_capacity(n);
    let mut l_row: Vec<Vec<u32>> = Vec::with_capacity(n);
    for _ in 0..n {
        l_row.push(Vec::new());
    }
    let mut mark = vec![u32::MAX; n];
    for j in 0..n {
        let stamp = u32::try_from(j).unwrap_or(u32::MAX);
        let mut rows: Vec<u32> = Vec::new();
        for &i in padj.get(j).map(Vec::as_slice).unwrap_or(&[]) {
            let iu = i as usize;
            if iu > j && mark.get(iu).copied().unwrap_or(stamp) != stamp {
                if let Some(m) = mark.get_mut(iu) {
                    *m = stamp;
                }
                rows.push(i);
            }
        }
        for &k in l_row.get(j).map(Vec::as_slice).unwrap_or(&[]) {
            for &i in l_col.get(k as usize).map(Vec::as_slice).unwrap_or(&[]) {
                let iu = i as usize;
                if iu > j && mark.get(iu).copied().unwrap_or(stamp) != stamp {
                    if let Some(m) = mark.get_mut(iu) {
                        *m = stamp;
                    }
                    rows.push(i);
                }
            }
        }
        rows.sort();
        for &i in &rows {
            if let Some(list) = l_row.get_mut(i as usize) {
                list.push(stamp);
            }
        }
        l_col.push(rows);
    }

    let n_u32 = u32::try_from(n).unwrap_or(u32::MAX);
    let mut etree = Vec::with_capacity(n);
    for list in &l_col {
        etree.push(list.first().copied().unwrap_or(n_u32));
    }
    let mut col_ptr: Vec<u32> = Vec::with_capacity(n.saturating_add(1));
    let mut pool: Vec<u32> = Vec::new();
    col_ptr.push(0u32);
    for list in &l_col {
        pool.extend_from_slice(list);
        col_ptr.push(u32::try_from(pool.len()).unwrap_or(u32::MAX));
    }
    col_ptr.extend_from_slice(&pool);
    Ok(SymbolicChol {
        perm,
        etree,
        col_ptr,
    })
}

impl SymbolicChol {
    /// Размер задачи. / Problem size.
    pub(crate) fn n(&self) -> usize {
        self.perm.p.len()
    }

    /// Указатель начала столбца в пуле. / Column start pointer into the pool.
    fn ptr(&self, j: usize) -> usize {
        at(&self.col_ptr, j)
    }

    /// Индексы строк столбца `j` (в переставленной нумерации).
    /// Row indices of column `j` (in the permuted numbering).
    fn rows_of(&self, j: usize) -> &[u32] {
        let base = self.n().saturating_add(1);
        let s = base.saturating_add(self.ptr(j));
        let e = base.saturating_add(self.ptr(j.saturating_add(1)));
        self.col_ptr.get(s..e).unwrap_or(&[])
    }

    /// Число внедиагональных элементов фактора.
    /// Number of off-diagonal entries of the factor.
    fn nnz(&self) -> usize {
        self.col_ptr
            .len()
            .saturating_sub(self.n().saturating_add(1))
    }

    /// Списки столбцов для каждой строки (подсчётом, O(nnz)).
    /// Column lists per row (counting sort, O(nnz)).
    fn row_lists(&self) -> (Vec<u32>, Vec<u32>) {
        let n = self.n();
        let mut ptr = vec![0u32; n.saturating_add(1)];
        for j in 0..n {
            for &i in self.rows_of(j) {
                let t = (i as usize).saturating_add(1);
                if let Some(c) = ptr.get_mut(t) {
                    *c = c.saturating_add(1);
                }
            }
        }
        for i in 1..ptr.len() {
            let prev = u32::try_from(at(&ptr, i.saturating_sub(1))).unwrap_or(u32::MAX);
            if let Some(c) = ptr.get_mut(i) {
                *c = c.saturating_add(prev);
            }
        }
        let mut cursor = ptr.clone();
        let mut idx = vec![0u32; self.nnz()];
        for j in 0..n {
            let ju = u32::try_from(j).unwrap_or(u32::MAX);
            for &i in self.rows_of(j) {
                let Some(pos) = cursor.get_mut(i as usize) else {
                    continue;
                };
                if let Some(slot) = idx.get_mut(*pos as usize) {
                    *slot = ju;
                }
                *pos = pos.saturating_add(1);
            }
        }
        (ptr, idx)
    }

    /// Значение `L[row][col]` из уже вычисленных столбцов.
    /// Value `L[row][col]` from the already computed columns.
    fn col_value(&self, nz: &[f64], col: usize, row: usize) -> f64 {
        let key = u32::try_from(row).unwrap_or(u32::MAX);
        let rows = self.rows_of(col);
        match rows.binary_search(&key) {
            Ok(k) => val_at(nz, self.ptr(col).saturating_add(k)),
            Err(_) => 0.0,
        }
    }

    /// Численная факторизация `A + damping·D`, `D = diag(A)`.
    /// Numeric factorization of `A + damping·D`, `D = diag(A)`.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.3: система `(JᵀJ + λD)δ = −JᵀF`, `D = diag(JᵀJ)`; при
    /// нулевой диагонали множитель берётся равным 1 (`MATH.md` §9: модификация
    /// `A + λD` при полуопределённости).
    /// `MATH.md` §12.3: the system `(JᵀJ + λD)δ = −JᵀF` with `D = diag(JᵀJ)`; a
    /// zero diagonal falls back to 1 (`MATH.md` §9: the `A + λD` modification for
    /// semidefinite matrices).
    ///
    /// # Сложность / Complexity
    /// O(nnz(L)·среднее число вкладов); итеративно, без рекурсии; рабочий
    /// вектор и списки строк выделяются один раз на вызов.
    /// O(nnz(L)·average contributions); iterative, non-recursive; the workspace
    /// and row lists are allocated once per call.
    ///
    /// # Единицы / Units
    /// Безразмерные внутренние величины. / Dimensionless internal quantities.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — матрица больше символьного размера или некорректное
    /// демпфирование; `Numerical` — матрица не положительно определена.
    /// `InvalidModel` — the matrix exceeds the symbolic size or the damping is
    /// invalid; `Numerical` — the matrix is not positive definite.
    pub fn factor(&self, a: &Csr, damping: f64) -> Result<NumericChol> {
        let n = self.n();
        if a.rows() > n || a.cols() > n {
            return Err(Error::InvalidModel(
                "sparse cholesky: matrix exceeds symbolic size",
            ));
        }
        if !damping.is_finite() || damping < 0.0 {
            return Err(Error::InvalidModel("sparse cholesky: invalid damping"));
        }
        let nnz = self.nnz();
        let (lrow_ptr, lrow_idx) = self.row_lists();
        let mut w = vec![0.0f64; n];
        let mut nz = vec![0.0f64; nnz];
        let mut diag = vec![0.0f64; n];

        for j in 0..n {
            if let Some(slot) = w.get_mut(j) {
                *slot = 0.0;
            }
            for &i in self.rows_of(j) {
                if let Some(slot) = w.get_mut(i as usize) {
                    *slot = 0.0;
                }
            }
            let oj = self.perm.p.get(j).copied().unwrap_or(0) as usize;
            let ajj = sym_value(a, oj, oj);
            let dj = if ajj > EPS_GUARD { ajj } else { 1.0 };
            if let Some(slot) = w.get_mut(j) {
                *slot = ajj + damping * dj;
            }
            for &i in self.rows_of(j) {
                let oi = self.perm.p.get(i as usize).copied().unwrap_or(0) as usize;
                let v = sym_value(a, oi, oj);
                if let Some(slot) = w.get_mut(i as usize) {
                    *slot = v;
                }
            }
            let ks = at(&lrow_ptr, j);
            let ke = at(&lrow_ptr, j.saturating_add(1));
            for t in ks..ke.min(lrow_idx.len()) {
                let k = at(&lrow_idx, t);
                let ljk = self.col_value(&nz, k, j);
                if ljk == 0.0 {
                    continue;
                }
                let base = self.ptr(k);
                for (u, &i) in self.rows_of(k).iter().enumerate() {
                    let iu = i as usize;
                    if iu < j {
                        continue;
                    }
                    let v = val_at(&nz, base.saturating_add(u));
                    if let Some(slot) = w.get_mut(iu) {
                        *slot -= ljk * v;
                    }
                }
            }
            let d = val_at(&w, j);
            if !(d > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "sparse cholesky: not positive definite",
                });
            }
            let ljj = d.sqrt();
            if let Some(slot) = diag.get_mut(j) {
                *slot = ljj;
            }
            let base = self.ptr(j);
            for (u, &i) in self.rows_of(j).iter().enumerate() {
                let v = val_at(&w, i as usize) / ljj;
                if let Some(slot) = nz.get_mut(base.saturating_add(u)) {
                    *slot = v;
                }
            }
        }

        let colptr_off = HEADER_LEN;
        let rowidx_off = colptr_off.saturating_add(n).saturating_add(1);
        let nz_off = rowidx_off.saturating_add(nnz);
        let diag_off = nz_off.saturating_add(nnz);
        let p_off = diag_off.saturating_add(n);
        let pinv_off = p_off.saturating_add(n);
        let mut values = Vec::with_capacity(pinv_off.saturating_add(n));
        values.push(n as f64);
        values.push(nnz as f64);
        values.push(colptr_off as f64);
        values.push(rowidx_off as f64);
        values.push(nz_off as f64);
        values.push(diag_off as f64);
        values.push(p_off as f64);
        values.push(pinv_off as f64);
        for j in 0..=n {
            values.push(self.ptr(j) as f64);
        }
        let pool_base = n.saturating_add(1);
        for t in 0..nnz {
            let i = at(&self.col_ptr, pool_base.saturating_add(t));
            values.push(self.perm.p.get(i).copied().unwrap_or(0) as f64);
        }
        values.extend_from_slice(&nz);
        values.extend_from_slice(&diag);
        for &v in &self.perm.p {
            values.push(v as f64);
        }
        for &v in &self.perm.pinv {
            values.push(v as f64);
        }
        Ok(NumericChol { values })
    }

    /// Дерево исключения: родитель каждого столбца (`n` — корень).
    /// Elimination tree: the parent of each column (`n` marks a root).
    ///
    /// # Математика / Math
    /// `MATH.md` §10: дерево исключения строится символьной фазой и задаёт
    /// порядок вычислительной зависимости столбцов `L`.
    /// `MATH.md` §10: the elimination tree is built by the symbolic phase and
    /// encodes the computational dependency order of the `L` columns.
    ///
    /// # Единицы / Units
    /// Индексы безразмерные. / Indices are dimensionless.
    pub fn etree(&self) -> &[u32] {
        &self.etree
    }
}

impl NumericChol {
    /// Решает `A·x = b` на месте, без аллокаций.
    /// Solves `A·x = b` in place, allocation-free.
    ///
    /// Прямой ход `L`, обратный ход `Lᵀ` в переставленной нумерации: индексы
    /// хранятся исходные, поэтому перестановка `b` не требуется.
    /// Forward `L` and back `Lᵀ` substitution in the permuted numbering: indices
    /// are stored in the original numbering, so permuting `b` is unnecessary.
    ///
    /// # Сложность / Complexity
    /// O(nnz(L)), без аллокаций. / O(nnz(L)), allocation-free.
    ///
    /// # Ошибки / Errors
    /// Несовпадение длины или вырожденная диагональ → `b` не изменяется.
    /// A length mismatch or a degenerate diagonal leaves `b` unchanged.
    pub fn solve(&self, b: &mut [f64]) {
        let n = idx_at(&self.values, H_N);
        if n == 0 || b.len() != n {
            return;
        }
        let colptr = idx_at(&self.values, H_COLPTR);
        let rowidx = idx_at(&self.values, H_ROWIDX);
        let nzoff = idx_at(&self.values, H_NZ);
        let diagoff = idx_at(&self.values, H_DIAG);
        let poff = idx_at(&self.values, H_PERM);
        for j in 0..n {
            let d = val_at(&self.values, diagoff.saturating_add(j));
            if !(d.abs() > EPS_GUARD) {
                return;
            }
        }
        // Прямой ход: L·y = b. / Forward: L·y = b.
        for j in 0..n {
            let cj = idx_at(&self.values, poff.saturating_add(j));
            let d = val_at(&self.values, diagoff.saturating_add(j));
            if let Some(slot) = b.get_mut(cj) {
                *slot /= d;
            }
            let bc = b.get(cj).copied().unwrap_or(0.0);
            let s = idx_at(&self.values, colptr.saturating_add(j));
            let e = idx_at(&self.values, colptr.saturating_add(j).saturating_add(1));
            for t in s..e {
                let ri = idx_at(&self.values, rowidx.saturating_add(t));
                let v = val_at(&self.values, nzoff.saturating_add(t));
                if let Some(slot) = b.get_mut(ri) {
                    *slot -= v * bc;
                }
            }
        }
        // Обратный ход: Lᵀ·x = y. / Back: Lᵀ·x = y.
        for j in (0..n).rev() {
            let cj = idx_at(&self.values, poff.saturating_add(j));
            let s = idx_at(&self.values, colptr.saturating_add(j));
            let e = idx_at(&self.values, colptr.saturating_add(j).saturating_add(1));
            for t in s..e {
                let ri = idx_at(&self.values, rowidx.saturating_add(t));
                let v = val_at(&self.values, nzoff.saturating_add(t));
                let bi = b.get(ri).copied().unwrap_or(0.0);
                if let Some(slot) = b.get_mut(cj) {
                    *slot -= v * bi;
                }
            }
            let d = val_at(&self.values, diagoff.saturating_add(j));
            if let Some(slot) = b.get_mut(cj) {
                *slot /= d;
            }
        }
    }

    /// Диагональ фактора `L` (масштабирование Марквардта).
    /// Diagonal of the factor `L` (Marquardt scaling).
    ///
    /// # Единицы / Units
    /// Безразмерные внутренние величины. / Dimensionless internal quantities.
    pub fn diag(&self) -> &[f64] {
        let n = idx_at(&self.values, H_N);
        let off = idx_at(&self.values, H_DIAG);
        self.values.get(off..off.saturating_add(n)).unwrap_or(&[])
    }

    /// Число внедиагональных элементов фактора `L` (из заголовка).
    /// Number of off-diagonal entries of the factor `L` (from the header).
    ///
    /// # Единицы / Units
    /// Счётчик безразмерный. / The count is dimensionless.
    pub fn nnz(&self) -> usize {
        idx_at(&self.values, H_NNZ)
    }

    /// Обратная перестановка `pinv[old] = new` (точная в `f64`).
    /// The inverse permutation `pinv[old] = new` (exact in `f64`).
    ///
    /// # Математика / Math
    /// `MATH.md` §10: `pinv` обратна `p` (`p[new] = old`); используется
    /// потребителем для перевода индексов исходной нумерации в переставленную.
    /// `MATH.md` §10: `pinv` is the inverse of `p` (`p[new] = old`); a consumer
    /// uses it to map original-numbering indices into the permuted numbering.
    ///
    /// # Единицы / Units
    /// Индексы безразмерные. / Indices are dimensionless.
    pub fn pinv(&self) -> &[f64] {
        let n = idx_at(&self.values, H_N);
        let off = idx_at(&self.values, H_PINV);
        self.values.get(off..off.saturating_add(n)).unwrap_or(&[])
    }
}

#[cfg(test)]
mod tests {
    use super::{symbolic, NumericChol};
    use crate::pattern::Pattern;
    use crate::triplet::Coo;
    use ogcs_core::{Error, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn spd() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0usize, 0usize, 4.0),
            (0, 1, 1.0),
            (1, 0, 1.0),
            (1, 1, 3.0),
            (1, 2, 1.0),
            (2, 1, 1.0),
            (2, 2, 4.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    #[test]
    fn symbolic_of_empty_pattern_is_ok() {
        let s = symbolic(&Pattern::default());
        assert!(s.is_ok());
        if let Ok(s) = s {
            assert_eq!(s.n(), 0);
            assert!(s.etree().is_empty());
        }
    }

    #[test]
    fn symbolic_builds_permutation_and_etree() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a));
        assert!(s.is_ok());
        if let Ok(s) = s {
            assert_eq!(s.n(), 3);
            assert_eq!(s.etree().len(), 3);
            assert_eq!(s.perm.p.len(), 3);
        }
    }

    #[test]
    fn factor_solve_reconstructs_right_hand_side() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let x_true = [1.0, -2.0, 0.5];
        let mut b = [0.0; 3];
        a.spmv(&x_true, &mut b);
        let f = s.factor(&a, 0.0);
        assert!(f.is_ok());
        if let Ok(f) = f {
            f.solve(&mut b);
            for k in 0..3 {
                assert!(close(b[k], x_true[k]));
            }
        }
    }

    #[test]
    fn factor_diag_is_positive_for_spd() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f = s.factor(&a, 0.0).unwrap();
        assert_eq!(f.diag().len(), 3);
        for &d in f.diag() {
            assert!(d > 0.0);
        }
    }

    #[test]
    fn factor_nnz_of_diagonal_matrix_is_zero() {
        let mut coo = Coo::default();
        coo.push(0, 0, 2.0);
        coo.push(1, 1, 3.0);
        coo.push(2, 2, 4.0);
        let a = coo.to_csr();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f = s.factor(&a, 0.0).unwrap();
        assert_eq!(f.nnz(), 0);
    }

    #[test]
    fn factor_nnz_counts_off_diagonal_entries() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f = s.factor(&a, 0.0).unwrap();
        // Трёхдиагональная 3×3 даёт хотя бы один внедиагональный элемент L.
        // The 3×3 tridiagonal yields at least one off-diagonal entry of L.
        assert!(f.nnz() >= 1);
    }

    #[test]
    fn factor_pinv_inverts_the_permutation() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f = s.factor(&a, 0.0).unwrap();
        let pinv = f.pinv();
        assert_eq!(pinv.len(), s.perm.p.len());
        // `p[new] = old` ⇒ `pinv[old] = new`.
        for (new, &old) in s.perm.p.iter().enumerate() {
            assert_eq!(pinv[old as usize] as usize, new);
        }
    }

    #[test]
    fn factor_zero_matrix_without_damping_is_numerical_error() {
        let mut coo = Coo::default();
        coo.push(0, 0, 0.0);
        coo.push(1, 1, 0.0);
        let a = coo.to_csr();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        assert!(matches!(s.factor(&a, 0.0), Err(Error::Numerical { .. })));
    }

    #[test]
    fn factor_zero_matrix_with_damping_is_solvable() {
        let mut coo = Coo::default();
        coo.push(0, 0, 0.0);
        coo.push(1, 1, 0.0);
        let a = coo.to_csr();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f = s.factor(&a, 1.0);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut b = [2.0, 3.0];
            f.solve(&mut b);
            assert!(close(b[0], 2.0));
            assert!(close(b[1], 3.0));
        }
    }

    #[test]
    fn factor_rejects_negative_damping() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        assert!(matches!(s.factor(&a, -1.0), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn factor_rejects_oversized_matrix() {
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        let s = symbolic(&Pattern::of(&coo.to_csr())).unwrap();
        let big = spd();
        assert!(matches!(s.factor(&big, 0.0), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn solve_with_wrong_length_keeps_rhs() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f = s.factor(&a, 0.0).unwrap();
        let mut b = [1.0, 2.0];
        f.solve(&mut b);
        assert_eq!(b, [1.0, 2.0]);
    }

    #[test]
    fn numeric_default_has_empty_diag() {
        let f = NumericChol::default();
        assert!(f.diag().is_empty());
        let mut b = [1.0];
        f.solve(&mut b);
        assert_eq!(b, [1.0]);
    }

    #[test]
    fn symbolic_is_reused_for_two_numeric_phases() {
        let a = spd();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f1 = s.factor(&a, 0.0).unwrap();
        let f2 = s.factor(&a, 0.0).unwrap();
        assert_eq!(f1.diag(), f2.diag());
    }

    #[test]
    fn factor_of_diagonal_matrix_solves_exactly() {
        let mut coo = Coo::default();
        coo.push(0, 0, 4.0);
        coo.push(1, 1, 9.0);
        let a = coo.to_csr();
        let s = symbolic(&Pattern::of(&a)).unwrap();
        let f = s.factor(&a, 0.0).unwrap();
        let mut b = [4.0, 9.0];
        f.solve(&mut b);
        assert!(close(b[0], 1.0));
        assert!(close(b[1], 1.0));
    }
}
