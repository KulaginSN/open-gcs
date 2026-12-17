// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/factor/sparse_qr.rs
// Назначение: разреженный QR вращениями Гивенса с выбором столбцов, ранг и min-norm.
// Purpose   : sparse QR by Givens rotations with column pivoting, rank and min-norm.
//
// Математика: MATH.md §10 (разреженный QR, выбор столбцов → ранг), §9 (RRQR:
//             ранг = #{|R_kk| > τ_rank·|R₁₁|}), §12.6 (min-norm), §20 (TAU_RANK, DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::{at, Csr};
use crate::pattern::Pattern;
use ogcs_core::{Error, Result, SmallVec, EPS_GUARD, TAU_RANK};
use ogcs_math::NeumaierSum;

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT) — inline-ёмкость рабочих буферов.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT) — inline capacity of work buffers.
const DENSE_LIMIT: usize = 64;

/// Разреженный элемент: индекс и значение. / Sparse entry: index and value.
#[derive(Clone, Copy, Debug)]
struct Entry {
    /// Индекс (столбец или строка). / Index (column or row).
    idx: u32,
    /// Значение. / Value.
    val: f64,
}

/// Вращение Гивенса на строках `(i, k)`: `G = [[c, s], [−s, c]]`.
/// Givens rotation on rows `(i, k)`: `G = [[c, s], [−s, c]]`.
#[derive(Clone, Copy, Debug)]
struct Rotation {
    /// Ведущая строка. / Pivot row.
    i: u32,
    /// Обнуляемая строка. / Eliminated row.
    k: u32,
    /// Косинус. / Cosine.
    c: f64,
    /// Синус. / Sine.
    s: f64,
}

/// Разреженный QR: ранг, min-norm решение, основа нуль-пространства.
/// Sparse QR: rank, min-norm solution, nullspace basis.
///
/// # Математика / Math
/// `MATH.md` §10: разреженный QR с выбором столбцов; `MATH.md` §9: ранг по
/// `|R_kk| > τ·|R₁₁|`. Консервативная реализация — вращения Гивенса вместо
/// многофронтального Хаусхолдера; при `rows < cols` факторизуется `Aᵀ`, что
/// даёт истинное решение минимальной нормы (`MATH.md` §12.6).
/// `MATH.md` §10: sparse QR with column pivoting; `MATH.md` §9: rank from
/// `|R_kk| > τ·|R₁₁|`. The conservative implementation uses Givens rotations
/// instead of multifrontal Householder; when `rows < cols` the factorization is
/// applied to `Aᵀ`, which yields the true minimum-norm solution (`MATH.md` §12.6).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// O(k·nnz) на факторизацию (нормы столбцов пересчитываются на каждом шаге);
/// итеративно, без рекурсии. Аллокации — на факторизацию, не в горячем цикле сборки.
/// O(k·nnz) per factorization (column norms are recomputed each step); iterative,
/// non-recursive. Allocations belong to the factorization, not the assembly hot loop.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размеров или отсутствие факторизации;
/// `Numerical` — вырожденный ведущий элемент рангового блока.
/// `InvalidModel` — size mismatch or missing factorization;
/// `Numerical` — a degenerate pivot inside the rank block.
#[derive(Clone, Debug, Default)]
pub struct SparseQr {
    /// Строки исходной матрицы. / Rows of the original matrix.
    m: usize,
    /// Столбцы исходной матрицы. / Columns of the original matrix.
    n: usize,
    /// Факторизуется `Aᵀ`. / Whether `Aᵀ` is factorized.
    transposed: bool,
    /// Строки факторизуемой матрицы. / Rows of the factorized matrix.
    fm: usize,
    /// Столбцы факторизуемой матрицы. / Columns of the factorized matrix.
    fc: usize,
    /// Перестановка столбцов факторизуемой матрицы.
    /// Column permutation of the factorized matrix.
    perm: Vec<u32>,
    /// Исходная строка каждого ряда `R`. / Original row of each `R` row.
    pivot_row: Vec<u32>,
    /// Ряды `R` в переставленном базисе столбцов.
    /// `R` rows in the permuted column basis.
    r_rows: Vec<Vec<Entry>>,
    /// Вращения в порядке применения. / Rotations in application order.
    rots: Vec<Rotation>,
    /// Диагональ `R`. / Diagonal of `R`.
    diag: Vec<f64>,
    /// Численная фаза выполнена. / The numeric phase has run.
    factored: bool,
}

/// Значение элемента в отсортированном ряду.
/// Value of an entry in a sorted row.
fn entry_val(row: &[Entry], idx: u32) -> f64 {
    match row.binary_search_by(|e| e.idx.cmp(&idx)) {
        Ok(k) => row.get(k).map(|e| e.val).unwrap_or(0.0),
        Err(_) => 0.0,
    }
}

/// Смешивает две строки вращением; обнуляемый столбец обрабатывается точно.
/// Mixes two rows by a rotation; the eliminated column is handled exactly.
fn rotate_rows(active: &mut [Vec<Entry>], p: usize, q: usize, c: f64, s: f64, j: u32, r: f64) {
    if p >= active.len() || q >= active.len() || p == q {
        return;
    }
    let rp = std::mem::take(&mut active[p]);
    let rq = std::mem::take(&mut active[q]);
    let mut np: Vec<Entry> = Vec::with_capacity(rp.len().saturating_add(rq.len()));
    let mut nq: Vec<Entry> = Vec::with_capacity(rp.len().saturating_add(rq.len()));
    let (mut i, mut k) = (0usize, 0usize);
    while i < rp.len() || k < rq.len() {
        let ci = rp.get(i).map(|e| e.idx).unwrap_or(u32::MAX);
        let ck = rq.get(k).map(|e| e.idx).unwrap_or(u32::MAX);
        let (idx, a, b) = if ci < ck {
            let e = rp.get(i).copied().unwrap_or(Entry { idx: 0, val: 0.0 });
            i = i.saturating_add(1);
            (e.idx, e.val, 0.0)
        } else if ck < ci {
            let e = rq.get(k).copied().unwrap_or(Entry { idx: 0, val: 0.0 });
            k = k.saturating_add(1);
            (e.idx, 0.0, e.val)
        } else {
            let e = rp.get(i).copied().unwrap_or(Entry { idx: 0, val: 0.0 });
            let f = rq.get(k).copied().unwrap_or(Entry { idx: 0, val: 0.0 });
            i = i.saturating_add(1);
            k = k.saturating_add(1);
            (e.idx, e.val, f.val)
        };
        if idx == j {
            np.push(Entry { idx, val: r });
            continue;
        }
        let vp = c * a + s * b;
        let vq = -s * a + c * b;
        if vp != 0.0 {
            np.push(Entry { idx, val: vp });
        }
        if vq != 0.0 {
            nq.push(Entry { idx, val: vq });
        }
    }
    if let Some(slot) = active.get_mut(p) {
        *slot = np;
    }
    if let Some(slot) = active.get_mut(q) {
        *slot = nq;
    }
}

/// Применяет `Qᵀ` к вектору: вращения в прямом порядке.
/// Applies `Qᵀ` to a vector: rotations in forward order.
fn apply_qt(rots: &[Rotation], v: &mut [f64]) {
    for r in rots {
        let i = r.i as usize;
        let k = r.k as usize;
        let a = v.get(i).copied().unwrap_or(0.0);
        let b = v.get(k).copied().unwrap_or(0.0);
        if let Some(slot) = v.get_mut(i) {
            *slot = r.c * a + r.s * b;
        }
        if let Some(slot) = v.get_mut(k) {
            *slot = -r.s * a + r.c * b;
        }
    }
}

/// Применяет `Q` к вектору: transposed rotations в обратном порядке.
/// Applies `Q` to a vector: transposed rotations in reverse order.
fn apply_q(rots: &[Rotation], v: &mut [f64]) {
    for r in rots.iter().rev() {
        let i = r.i as usize;
        let k = r.k as usize;
        let a = v.get(i).copied().unwrap_or(0.0);
        let b = v.get(k).copied().unwrap_or(0.0);
        if let Some(slot) = v.get_mut(i) {
            *slot = r.c * a - r.s * b;
        }
        if let Some(slot) = v.get_mut(k) {
            *slot = r.s * a + r.c * b;
        }
    }
}

impl SparseQr {
    /// Символьная фаза: запоминает размеры и готовит буферы.
    /// Symbolic phase: records sizes and prepares buffers.
    ///
    /// # Математика / Math
    /// `MATH.md` §10: символьный анализ выполняется один раз на структуру;
    /// заполнение при вращениях динамическое, поэтому фаза хранит размеры.
    /// `MATH.md` §10: the symbolic analysis runs once per structure; the fill
    /// under rotations is dynamic, so this phase stores the sizes.
    ///
    /// # Ошибки / Errors
    /// Паник нет; пустой паттерн допустим. / No panics; an empty pattern is allowed.
    pub fn symbolic(p: &Pattern) -> Result<Self> {
        let m = p.rows();
        let n = p.cols();
        let transposed = m < n;
        Ok(Self {
            m,
            n,
            transposed,
            fm: if transposed { n } else { m },
            fc: if transposed { m } else { n },
            perm: Vec::new(),
            pivot_row: Vec::new(),
            r_rows: Vec::new(),
            rots: Vec::new(),
            diag: Vec::new(),
            factored: false,
        })
    }

    /// Численная факторизация с выбором столбцов по остаточной норме.
    /// Numeric factorization with column pivoting by residual norm.
    ///
    /// # Математика / Math
    /// `MATH.md` §9 (Businger–Golub): на шаге выбирается столбец с максимальной
    /// остаточной нормой; вращения Гивенса обнуляют поддиагональ.
    /// `MATH.md` §9 (Businger–Golub): each step picks the column with the largest
    /// residual norm; Givens rotations zero the subdiagonal.
    ///
    /// # Сложность / Complexity
    /// O(k·nnz), итеративно, без рекурсии. / O(k·nnz), iterative, non-recursive.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неконечные значения во входе.
    /// `InvalidModel` — non-finite input values.
    pub fn factor(&mut self, a: &Csr) -> Result<()> {
        for &v in &a.vals {
            if !v.is_finite() {
                return Err(Error::InvalidModel("sparse QR: non-finite input"));
            }
        }
        self.m = a.rows();
        self.n = a.cols();
        self.transposed = self.m < self.n;
        self.fm = if self.transposed { self.n } else { self.m };
        self.fc = if self.transposed { self.m } else { self.n };
        self.perm.clear();
        self.pivot_row.clear();
        self.r_rows.clear();
        self.rots.clear();
        self.diag.clear();
        self.factored = true;

        let fm = self.fm;
        let fc = self.fc;
        let mut active: Vec<Vec<Entry>> = Vec::with_capacity(fm);
        for _ in 0..fm {
            active.push(Vec::new());
        }
        if self.transposed {
            for i in 0..a.rows() {
                let s = at(&a.row_ptr, i);
                let e = at(&a.row_ptr, i.saturating_add(1));
                for k in s..e.min(a.vals.len()) {
                    let c = at(&a.col_idx, k);
                    let v = a.vals.get(k).copied().unwrap_or(0.0);
                    if v == 0.0 {
                        continue;
                    }
                    if let Some(row) = active.get_mut(c) {
                        row.push(Entry {
                            idx: u32::try_from(i).unwrap_or(u32::MAX),
                            val: v,
                        });
                    }
                }
            }
            for row in active.iter_mut() {
                row.sort_by(|x, y| x.idx.cmp(&y.idx));
            }
        } else {
            for i in 0..fm.min(a.rows()) {
                let s = at(&a.row_ptr, i);
                let e = at(&a.row_ptr, i.saturating_add(1));
                let mut row: Vec<Entry> = Vec::new();
                for k in s..e.min(a.vals.len()) {
                    let v = a.vals.get(k).copied().unwrap_or(0.0);
                    if v != 0.0 {
                        row.push(Entry {
                            idx: at(&a.col_idx, k) as u32,
                            val: v,
                        });
                    }
                }
                if let Some(slot) = active.get_mut(i) {
                    *slot = row;
                }
            }
        }

        let mut chosen = vec![false; fc];
        let mut accs: Vec<NeumaierSum> = Vec::with_capacity(fc);
        for _ in 0..fc {
            accs.push(NeumaierSum::new());
        }
        let mut cand: Vec<u32> = Vec::with_capacity(fm);
        let kmax = fm.min(fc);
        for _ in 0..kmax {
            for acc in accs.iter_mut() {
                *acc = NeumaierSum::new();
            }
            for row in active.iter() {
                for e in row {
                    if let Some(acc) = accs.get_mut(e.idx as usize) {
                        acc.add(e.val * e.val);
                    }
                }
            }
            let mut best = -1.0f64;
            let mut bj = usize::MAX;
            for j in 0..fc {
                if chosen.get(j).copied().unwrap_or(true) {
                    continue;
                }
                let nrm = accs.get(j).map(|s| s.total()).unwrap_or(0.0).sqrt();
                if nrm > best {
                    best = nrm;
                    bj = j;
                }
            }
            if bj == usize::MAX || !(best > EPS_GUARD) {
                break;
            }
            if let Some(slot) = chosen.get_mut(bj) {
                *slot = true;
            }
            let ju = u32::try_from(bj).unwrap_or(u32::MAX);
            self.perm.push(ju);
            cand.clear();
            for (ri, row) in active.iter().enumerate() {
                if entry_val(row, ju) != 0.0 {
                    cand.push(u32::try_from(ri).unwrap_or(u32::MAX));
                }
            }
            let Some(&p0) = cand.first() else { break };
            let p = p0 as usize;
            for t in 1..cand.len() {
                let q = cand.get(t).copied().unwrap_or(0) as usize;
                let av = entry_val(active.get(p).map(Vec::as_slice).unwrap_or(&[]), ju);
                let bv = entry_val(active.get(q).map(Vec::as_slice).unwrap_or(&[]), ju);
                let r = av.hypot(bv);
                if !(r > EPS_GUARD) {
                    continue;
                }
                let c = av / r;
                let s = bv / r;
                rotate_rows(&mut active, p, q, c, s, ju, r);
                self.rots.push(Rotation {
                    i: u32::try_from(p).unwrap_or(u32::MAX),
                    k: u32::try_from(q).unwrap_or(u32::MAX),
                    c,
                    s,
                });
            }
            let row = active.get_mut(p).map(std::mem::take).unwrap_or_default();
            self.r_rows.push(row);
            self.pivot_row.push(p0);
        }

        // Позиции остальных столбцов — по возрастанию индекса.
        // Positions of the remaining columns — by ascending index.
        for j in 0..fc {
            if !chosen.get(j).copied().unwrap_or(true) {
                self.perm.push(u32::try_from(j).unwrap_or(u32::MAX));
            }
        }
        let mut pos = vec![0u32; fc];
        for (t, &c) in self.perm.iter().enumerate() {
            if let Some(slot) = pos.get_mut(c as usize) {
                *slot = u32::try_from(t).unwrap_or(u32::MAX);
            }
        }
        for row in self.r_rows.iter_mut() {
            for e in row.iter_mut() {
                e.idx = pos.get(e.idx as usize).copied().unwrap_or(0);
            }
            row.sort_by(|x, y| x.idx.cmp(&y.idx));
        }
        for (t, row) in self.r_rows.iter().enumerate() {
            let d = entry_val(row, u32::try_from(t).unwrap_or(u32::MAX));
            self.diag.push(d);
        }
        Ok(())
    }

    /// Численный ранг: `#{|R_kk| > tol·|R₁₁|}`.
    /// Numerical rank: `#{|R_kk| > tol·|R₁₁|}`.
    ///
    /// # Математика / Math
    /// `MATH.md` §9–§10: ранг только по QR/SVD, не по LU.
    /// `MATH.md` §9–§10: rank via QR/SVD only, never via LU.
    pub fn rank(&self, tol: f64) -> usize {
        let t = if tol.is_finite() && tol > 0.0 {
            tol
        } else {
            TAU_RANK
        };
        let r11 = self.diag.first().copied().unwrap_or(0.0).abs();
        if !(r11 > EPS_GUARD) {
            return 0;
        }
        let thr = t * r11;
        let mut r = 0usize;
        for &d in &self.diag {
            if d.abs() > thr {
                r = r.saturating_add(1);
            }
        }
        r
    }

    /// Решение минимальной нормы (недоопределённые) либо МНК (переопределённые).
    /// Minimum-norm solution (underdetermined) or least squares (overdetermined).
    ///
    /// # Математика / Math
    /// `MATH.md` §12.6: при `rows < cols` факторизуется `Aᵀ`, и `x = Q·w` даёт
    /// истинное решение минимальной нормы; иначе базисное МНК-решение с нулевыми
    /// свободными переменными. Порог ранга — `TAU_RANK`.
    /// `MATH.md` §12.6: for `rows < cols` the factorization of `Aᵀ` gives the true
    /// minimum-norm solution `x = Q·w`; otherwise a basic least-squares solution
    /// with zero free variables. The rank threshold is `TAU_RANK`.
    ///
    /// # Сложность / Complexity
    /// O(nnz(R) + число вращений); рабочие буферы inline до `DENSE_LIMIT`.
    /// O(nnz(R) + number of rotations); work buffers are inline up to `DENSE_LIMIT`.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — нет факторизации или несовпадение размеров;
    /// `Numerical` — вырожденный ведущий элемент.
    /// `InvalidModel` — no factorization or a size mismatch;
    /// `Numerical` — a degenerate pivot.
    pub fn solve_min_norm(&self, b: &[f64], x: &mut [f64]) -> Result<()> {
        if !self.factored {
            return Err(Error::InvalidModel("sparse QR: not factored"));
        }
        if b.len() != self.m || x.len() != self.n {
            return Err(Error::InvalidModel("sparse QR: dimension mismatch"));
        }
        for slot in x.iter_mut() {
            *slot = 0.0;
        }
        let rank = self.rank(TAU_RANK);
        if rank == 0 {
            return Ok(());
        }
        if self.transposed {
            // M = Aᵀ: Rᵀ w = Pᵀ b, затем x = Q w.
            // M = Aᵀ: Rᵀ w = Pᵀ b, then x = Q w.
            let mut w: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
            for _ in 0..rank {
                w.push(0.0);
            }
            for i in 0..rank {
                let yi = b
                    .get(self.perm.get(i).copied().unwrap_or(0) as usize)
                    .copied()
                    .unwrap_or(0.0);
                let mut s = yi;
                for t in 0..i {
                    let v = entry_val(
                        self.r_rows.get(t).map(Vec::as_slice).unwrap_or(&[]),
                        u32::try_from(i).unwrap_or(u32::MAX),
                    );
                    s -= v * w.get(t).copied().unwrap_or(0.0);
                }
                let d = self.diag.get(i).copied().unwrap_or(0.0);
                if !(d.abs() > EPS_GUARD) {
                    return Err(Error::Numerical {
                        block: 0,
                        reason: "sparse QR: zero pivot",
                    });
                }
                if let Some(slot) = w.get_mut(i) {
                    *slot = s / d;
                }
            }
            let mut v: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
            for _ in 0..self.fm {
                v.push(0.0);
            }
            for t in 0..rank {
                let pr = self.pivot_row.get(t).copied().unwrap_or(0) as usize;
                let wt = w.get(t).copied().unwrap_or(0.0);
                if let Some(slot) = v.get_mut(pr) {
                    *slot = wt;
                }
            }
            let mut tmp = v.to_vec();
            apply_q(&self.rots, &mut tmp);
            for (i, slot) in x.iter_mut().enumerate() {
                *slot = tmp.get(i).copied().unwrap_or(0.0);
            }
        } else {
            let mut y = b.to_vec();
            apply_qt(&self.rots, &mut y);
            let mut z: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
            for _ in 0..self.fc {
                z.push(0.0);
            }
            for i in (0..rank).rev() {
                let pr = self.pivot_row.get(i).copied().unwrap_or(0) as usize;
                let mut s = y.get(pr).copied().unwrap_or(0.0);
                for e in self.r_rows.get(i).map(Vec::as_slice).unwrap_or(&[]) {
                    let u = e.idx as usize;
                    if u <= i || u >= rank {
                        continue;
                    }
                    s -= e.val * z.get(u).copied().unwrap_or(0.0);
                }
                let d = self.diag.get(i).copied().unwrap_or(0.0);
                if !(d.abs() > EPS_GUARD) {
                    return Err(Error::Numerical {
                        block: 0,
                        reason: "sparse QR: zero pivot",
                    });
                }
                if let Some(slot) = z.get_mut(i) {
                    *slot = s / d;
                }
            }
            for t in 0..rank {
                let orig = self.perm.get(t).copied().unwrap_or(0) as usize;
                let v = z.get(t).copied().unwrap_or(0.0);
                if let Some(slot) = x.get_mut(orig) {
                    *slot = v;
                }
            }
        }
        Ok(())
    }

    /// Диагональ `R` (внутри крейта). / Diagonal of `R` (crate-internal).
    pub(crate) fn diag_values(&self) -> &[f64] {
        &self.diag
    }

    /// Число столбцов исходной матрицы (внутри крейта).
    /// Number of columns of the original matrix (crate-internal).
    pub(crate) fn ncols(&self) -> usize {
        self.n
    }

    /// Базис нуль-пространства `A` (внутри крейта).
    /// Nullspace basis of `A` (crate-internal).
    ///
    /// При факторизации `Aᵀ` базис ортонормирован (столбцы `Q` вне строчного
    /// пространства); иначе — обратная подстановка по свободным столбцам `R`.
    /// With `Aᵀ` factorized the basis is orthonormal (columns of `Q` outside the
    /// row space); otherwise it comes from back substitution over free `R` columns.
    pub(crate) fn nullspace_columns(&self, tol: f64) -> Vec<Vec<f64>> {
        let mut out: Vec<Vec<f64>> = Vec::new();
        if !self.factored {
            return out;
        }
        let rank = self.rank(tol);
        if self.transposed {
            let mut used = vec![false; self.fm];
            for t in 0..rank {
                let pr = self.pivot_row.get(t).copied().unwrap_or(0) as usize;
                if let Some(slot) = used.get_mut(pr) {
                    *slot = true;
                }
            }
            for i in 0..self.fm {
                if used.get(i).copied().unwrap_or(true) {
                    continue;
                }
                let mut v = vec![0.0f64; self.fm];
                if let Some(slot) = v.get_mut(i) {
                    *slot = 1.0;
                }
                apply_q(&self.rots, &mut v);
                out.push(v);
            }
        } else {
            let mut z = vec![0.0f64; self.fc];
            for f in rank..self.fc {
                for slot in z.iter_mut() {
                    *slot = 0.0;
                }
                if let Some(slot) = z.get_mut(f) {
                    *slot = 1.0;
                }
                for i in (0..rank).rev() {
                    let d = self.diag.get(i).copied().unwrap_or(0.0);
                    if !(d.abs() > EPS_GUARD) {
                        continue;
                    }
                    let row = self.r_rows.get(i).map(Vec::as_slice).unwrap_or(&[]);
                    let mut s = -entry_val(row, u32::try_from(f).unwrap_or(u32::MAX));
                    for e in row {
                        let u = e.idx as usize;
                        if u <= i || u >= rank {
                            continue;
                        }
                        s -= e.val * z.get(u).copied().unwrap_or(0.0);
                    }
                    if let Some(slot) = z.get_mut(i) {
                        *slot = s / d;
                    }
                }
                let mut v = vec![0.0f64; self.n];
                for t in 0..self.fc {
                    let orig = self.perm.get(t).copied().unwrap_or(0) as usize;
                    let val = z.get(t).copied().unwrap_or(0.0);
                    if let Some(slot) = v.get_mut(orig) {
                        *slot = val;
                    }
                }
                out.push(v);
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::SparseQr;
    use crate::pattern::Pattern;
    use crate::triplet::Coo;
    use ogcs_core::{Error, TAU_RANK, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn tall() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (1, 0, 3.0),
            (1, 1, 4.0),
            (2, 0, 5.0),
            (2, 1, 6.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    fn wide() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (0, 2, 3.0),
            (1, 0, 4.0),
            (1, 1, 5.0),
            (1, 2, 6.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    fn deficient() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (0, 2, 3.0),
            (1, 0, 2.0),
            (1, 1, 1.0),
            (1, 2, 3.0),
            (2, 0, 3.0),
            (2, 1, 0.0),
            (2, 2, 3.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    #[test]
    fn symbolic_of_pattern_is_ok() {
        let a = tall();
        let q = SparseQr::symbolic(&Pattern::of(&a));
        assert!(q.is_ok());
    }

    #[test]
    fn factor_then_rank_of_full_rank_matrix() {
        let a = tall();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        assert!(q.factor(&a).is_ok());
        assert_eq!(q.rank(TAU_RANK), 2);
    }

    #[test]
    fn rank_of_degenerate_matrix_is_deficient() {
        let a = deficient();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        assert!(q.factor(&a).is_ok());
        assert_eq!(q.rank(TAU_RANK), 2);
    }

    #[test]
    fn rank_of_zero_matrix_is_zero() {
        let a = crate::csr::Csr::default();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        assert!(q.factor(&a).is_ok());
        assert_eq!(q.rank(TAU_RANK), 0);
    }

    #[test]
    fn solve_min_norm_of_wide_system_reproduces_rhs() {
        let a = wide();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        q.factor(&a).unwrap();
        let b = [1.0, 2.0];
        let mut x = [0.0; 3];
        assert!(q.solve_min_norm(&b, &mut x).is_ok());
        let mut back = [0.0; 2];
        a.spmv(&x, &mut back);
        for k in 0..2 {
            assert!(close(back[k], b[k]));
        }
    }

    #[test]
    fn solve_least_squares_of_tall_system_reproduces_solution() {
        let a = tall();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        q.factor(&a).unwrap();
        let x_true = [1.0, -1.0];
        let mut b = [0.0; 3];
        a.spmv(&x_true, &mut b);
        let mut x = [0.0; 2];
        assert!(q.solve_min_norm(&b, &mut x).is_ok());
        for k in 0..2 {
            assert!(close(x[k], x_true[k]));
        }
    }

    #[test]
    fn solve_without_factorization_is_invalid_model() {
        let a = tall();
        let q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        let b = [0.0; 3];
        let mut x = [0.0; 2];
        assert!(matches!(
            q.solve_min_norm(&b, &mut x),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn solve_with_wrong_dimensions_is_invalid_model() {
        let a = tall();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        q.factor(&a).unwrap();
        let b = [0.0; 2];
        let mut x = [0.0; 2];
        assert!(matches!(
            q.solve_min_norm(&b, &mut x),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn factor_rejects_non_finite_values() {
        let mut coo = Coo::default();
        coo.push(0, 0, f64::NAN);
        let a = coo.to_csr();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        assert!(matches!(q.factor(&a), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn nullspace_columns_annihilate_wide_matrix() {
        let a = wide();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        q.factor(&a).unwrap();
        let cols = q.nullspace_columns(TAU_RANK);
        assert_eq!(cols.len(), 1);
        for v in &cols {
            let mut y = [0.0; 2];
            a.spmv(v, &mut y);
            for t in 0..2 {
                assert!(close(y[t], 0.0));
            }
        }
    }

    #[test]
    fn nullspace_columns_annihilate_deficient_matrix() {
        let a = deficient();
        let mut q = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        q.factor(&a).unwrap();
        let cols = q.nullspace_columns(TAU_RANK);
        assert_eq!(cols.len(), 1);
        for v in &cols {
            let mut y = [0.0; 3];
            a.spmv(v, &mut y);
            for t in 0..3 {
                assert!(close(y[t], 0.0));
            }
        }
    }

    #[test]
    fn factor_is_deterministic() {
        let a = tall();
        let mut q1 = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        let mut q2 = SparseQr::symbolic(&Pattern::of(&a)).unwrap();
        q1.factor(&a).unwrap();
        q2.factor(&a).unwrap();
        assert_eq!(q1.diag_values(), q2.diag_values());
    }
}
