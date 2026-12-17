// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/factor/sparse_lu.rs
// Назначение: разреженный LU с частичным выбором ведущего для квадратных блоков.
// Purpose   : sparse LU with partial pivoting for square blocks.
//
// Математика: MATH.md §10 (Sparse LU: частичный выбор ведущего, несимметричные
//             квадратные), §9 (PA = LU, прямая/обратная подстановка), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::{at, Csr};
use crate::pattern::Pattern;
use ogcs_core::{Error, Result, EPS_GUARD};

/// Разреженный элемент: индекс и значение. / Sparse entry: index and value.
#[derive(Clone, Copy, Debug)]
struct Entry {
    /// Индекс строки или столбца. / Row or column index.
    idx: u32,
    /// Значение. / Value.
    val: f64,
}

/// Вычитает `k·src` из отсортированного столбца `dst`.
/// Subtracts `k·src` from the sorted column `dst`.
fn axpy_column(dst: &mut Vec<Entry>, src: &[Entry], k: f64) {
    let mut out: Vec<Entry> = Vec::with_capacity(dst.len().saturating_add(src.len()));
    let (mut i, mut j) = (0usize, 0usize);
    while i < dst.len() || j < src.len() {
        let di = dst.get(i).map(|e| e.idx).unwrap_or(u32::MAX);
        let sj = src.get(j).map(|e| e.idx).unwrap_or(u32::MAX);
        if di < sj {
            if let Some(e) = dst.get(i).copied() {
                out.push(e);
            }
            i = i.saturating_add(1);
        } else if sj < di {
            if let Some(e) = src.get(j) {
                let v = -k * e.val;
                if v != 0.0 {
                    out.push(Entry { idx: e.idx, val: v });
                }
            }
            j = j.saturating_add(1);
        } else {
            let a = dst.get(i).map(|e| e.val).unwrap_or(0.0);
            let b = src.get(j).map(|e| e.val).unwrap_or(0.0);
            let v = a - k * b;
            if v != 0.0 {
                out.push(Entry { idx: di, val: v });
            }
            i = i.saturating_add(1);
            j = j.saturating_add(1);
        }
    }
    *dst = out;
}

/// Удаляет элемент с индексом `idx`, возвращая его значение.
/// Removes the entry with index `idx`, returning its value.
fn take_entry(col: &mut Vec<Entry>, idx: u32) -> Option<f64> {
    match col.binary_search_by(|e| e.idx.cmp(&idx)) {
        Ok(k) => {
            let e = col.remove(k);
            Some(e.val)
        }
        Err(_) => None,
    }
}

/// Разреженный LU: `PA = LU` с частичным выбором ведущего.
/// Sparse LU: `PA = LU` with partial pivoting.
///
/// # Математика / Math
/// `MATH.md` §10: разреженный LU для несимметричных квадратных блоков;
/// `MATH.md` §9: частичный выбор ведущего, прямая и обратная подстановка.
/// Ранг этим методом не определяется (`MATH.md` §9–§10).
/// `MATH.md` §10: sparse LU for non-symmetric square blocks; `MATH.md` §9:
/// partial pivoting, forward and back substitution. Rank is never determined
/// by this method (`MATH.md` §9–§10).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// Право-смотрящая схема: O(n·nnz) в худшем случае с динамическим заполнением;
/// итеративно, без рекурсии. `solve` — O(nnz(L)+nnz(U)), без аллокаций.
/// Right-looking scheme: O(n·nnz) worst case with dynamic fill; iterative,
/// non-recursive. `solve` is O(nnz(L)+nnz(U)), allocation-free.
///
/// # Ошибки / Errors
/// `InvalidModel` — неквадратная матрица или несовпадение размеров;
/// `Numerical` — вырожденный ведущий элемент.
/// `InvalidModel` — a non-square matrix or a size mismatch;
/// `Numerical` — a degenerate pivot.
#[derive(Clone, Debug, Default)]
pub struct SparseLu {
    /// Размер задачи. / Problem size.
    n: usize,
    /// Указатели столбцов `L`. / Column pointers of `L`.
    l_ptr: Vec<u32>,
    /// Индексы строк `L` (единичная диагональ не хранится).
    /// Row indices of `L` (the unit diagonal is not stored).
    l_row: Vec<u32>,
    /// Значения `L`. / Values of `L`.
    l_val: Vec<f64>,
    /// Указатели строк `U` (строго верхняя часть).
    /// Row pointers of `U` (strictly upper part).
    u_ptr: Vec<u32>,
    /// Индексы столбцов `U`. / Column indices of `U`.
    u_col: Vec<u32>,
    /// Значения `U`. / Values of `U`.
    u_val: Vec<f64>,
    /// Диагональ `U`. / Diagonal of `U`.
    u_diag: Vec<f64>,
    /// Перестановки строк (соглашение LAPACK ipiv).
    /// Row swaps (the LAPACK ipiv convention).
    ipiv: Vec<u32>,
}

impl SparseLu {
    /// Факторизует квадратную матрицу с частичным выбором ведущего.
    /// Factorizes a square matrix with partial pivoting.
    ///
    /// Паттерн задаёт ожидаемую структуру и размер; численная фаза использует
    /// фактические значения и динамическое заполнение.
    /// The pattern gives the expected structure and size; the numeric phase uses
    /// the actual values and dynamic fill.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `rows != cols`, неконечные значения или размер больше
    /// паттерна; `Numerical` — вырожденный ведущий элемент.
    /// `InvalidModel` — `rows != cols`, non-finite values or a size beyond the
    /// pattern; `Numerical` — a degenerate pivot.
    pub fn factor(p: &Pattern, a: &Csr) -> Result<Self> {
        let n = a.rows();
        if n != a.cols() {
            return Err(Error::InvalidModel("sparse LU requires a square matrix"));
        }
        let pn = p.rows().max(p.cols());
        if pn != 0 && n > pn {
            return Err(Error::InvalidModel(
                "sparse LU: matrix exceeds pattern size",
            ));
        }
        for &v in &a.vals {
            if !v.is_finite() {
                return Err(Error::InvalidModel("sparse LU: non-finite input"));
            }
        }
        let mut active: Vec<Vec<Entry>> = Vec::with_capacity(n);
        for i in 0..n {
            let s = at(&a.row_ptr, i);
            let e = at(&a.row_ptr, i.saturating_add(1));
            let mut col: Vec<Entry> = Vec::new();
            for k in s..e.min(a.vals.len()) {
                let v = a.vals.get(k).copied().unwrap_or(0.0);
                if v != 0.0 {
                    col.push(Entry {
                        idx: u32::try_from(i).unwrap_or(u32::MAX),
                        val: v,
                    });
                }
            }
            active.push(col);
        }
        // active хранит СТОЛБЦЫ: собираем их из строк CSR.
        // active stores COLUMNS: build them from the CSR rows.
        let mut cols: Vec<Vec<Entry>> = Vec::with_capacity(n);
        for _ in 0..n {
            cols.push(Vec::new());
        }
        for i in 0..n {
            let s = at(&a.row_ptr, i);
            let e = at(&a.row_ptr, i.saturating_add(1));
            for k in s..e.min(a.vals.len()) {
                let c = at(&a.col_idx, k);
                let v = a.vals.get(k).copied().unwrap_or(0.0);
                if v == 0.0 {
                    continue;
                }
                if let Some(col) = cols.get_mut(c) {
                    col.push(Entry {
                        idx: u32::try_from(i).unwrap_or(u32::MAX),
                        val: v,
                    });
                }
            }
        }
        for col in cols.iter_mut() {
            col.sort_by(|x, y| x.idx.cmp(&y.idx));
        }
        drop(active);

        let mut perm: Vec<u32> = Vec::with_capacity(n);
        let mut iperm: Vec<u32> = Vec::with_capacity(n);
        for i in 0..n {
            let u = u32::try_from(i).unwrap_or(u32::MAX);
            perm.push(u);
            iperm.push(u);
        }
        let mut ipiv: Vec<u32> = Vec::with_capacity(n);
        let mut l_cols: Vec<Vec<Entry>> = Vec::with_capacity(n);
        let mut u_rows: Vec<Vec<Entry>> = Vec::with_capacity(n);
        let mut u_diag: Vec<f64> = Vec::with_capacity(n);

        for k in 0..n {
            let mut best = -1.0f64;
            let mut best_logical = usize::MAX;
            for e in cols.get(k).map(Vec::as_slice).unwrap_or(&[]) {
                let lg = iperm.get(e.idx as usize).copied().unwrap_or(0) as usize;
                if lg < k {
                    continue;
                }
                if e.val.abs() > best {
                    best = e.val.abs();
                    best_logical = lg;
                }
            }
            if best_logical == usize::MAX || !(best > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "sparse LU: singular pivot",
                });
            }
            let ku = u32::try_from(k).unwrap_or(u32::MAX);
            let lu = u32::try_from(best_logical).unwrap_or(u32::MAX);
            ipiv.push(lu);
            if best_logical != k {
                let a_phys = perm.get(k).copied().unwrap_or(0);
                let b_phys = perm.get(best_logical).copied().unwrap_or(0);
                if let Some(slot) = perm.get_mut(k) {
                    *slot = b_phys;
                }
                if let Some(slot) = perm.get_mut(best_logical) {
                    *slot = a_phys;
                }
                if let Some(slot) = iperm.get_mut(a_phys as usize) {
                    *slot = lu;
                }
                if let Some(slot) = iperm.get_mut(b_phys as usize) {
                    *slot = ku;
                }
            }
            let pivot_phys = perm.get(k).copied().unwrap_or(0);
            let mut u_row: Vec<Entry> = Vec::new();
            let mut pivot_val = 0.0;
            for j in k..n {
                let Some(col) = cols.get_mut(j) else { continue };
                if let Some(v) = take_entry(col, pivot_phys) {
                    if j == k {
                        pivot_val = v;
                    } else if v != 0.0 {
                        u_row.push(Entry {
                            idx: u32::try_from(j).unwrap_or(u32::MAX),
                            val: v,
                        });
                    }
                }
            }
            if !(pivot_val.abs() > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "sparse LU: singular pivot",
                });
            }
            let mut l_col: Vec<Entry> = Vec::new();
            if let Some(col) = cols.get_mut(k) {
                for e in col.iter() {
                    l_col.push(Entry {
                        idx: e.idx,
                        val: e.val / pivot_val,
                    });
                }
                col.clear();
            }
            for e in &u_row {
                let j = e.idx as usize;
                if let Some(col) = cols.get_mut(j) {
                    axpy_column(col, &l_col, e.val);
                }
            }
            l_cols.push(l_col);
            u_rows.push(u_row);
            u_diag.push(pivot_val);
        }

        // Перенумерация физических строк в итоговые логические.
        // Relabel physical rows into the final logical numbering.
        let mut out = Self {
            n,
            l_ptr: Vec::with_capacity(n.saturating_add(1)),
            l_row: Vec::new(),
            l_val: Vec::new(),
            u_ptr: Vec::with_capacity(n.saturating_add(1)),
            u_col: Vec::new(),
            u_val: Vec::new(),
            u_diag,
            ipiv,
        };
        out.l_ptr.push(0u32);
        for col in l_cols.iter_mut() {
            for e in col.iter_mut() {
                e.idx = iperm.get(e.idx as usize).copied().unwrap_or(0);
            }
            col.sort_by(|x, y| x.idx.cmp(&y.idx));
            for e in col.iter() {
                out.l_row.push(e.idx);
                out.l_val.push(e.val);
            }
            out.l_ptr
                .push(u32::try_from(out.l_val.len()).unwrap_or(u32::MAX));
        }
        out.u_ptr.push(0u32);
        for row in &u_rows {
            for e in row {
                out.u_col.push(e.idx);
                out.u_val.push(e.val);
            }
            out.u_ptr
                .push(u32::try_from(out.u_val.len()).unwrap_or(u32::MAX));
        }
        Ok(out)
    }

    /// Решает `A·x = b` на месте: перестановки, `L`, затем `U`.
    /// Solves `A·x = b` in place: swaps, then `L`, then `U`.
    ///
    /// # Сложность / Complexity
    /// O(nnz(L) + nnz(U)), без аллокаций. / O(nnz(L) + nnz(U)), allocation-free.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `b.len() != n`; `Numerical` — нулевая диагональ `U`.
    /// `InvalidModel` — `b.len() != n`; `Numerical` — a zero diagonal of `U`.
    pub fn solve(&self, b: &mut [f64]) -> Result<()> {
        if b.len() != self.n {
            return Err(Error::InvalidModel("sparse LU solve: dimension mismatch"));
        }
        for k in 0..self.n {
            let p = self.ipiv.get(k).copied().unwrap_or(0) as usize;
            if p != k && p < self.n {
                b.swap(k, p);
            }
        }
        // Прямой ход: L с единичной диагональю. / Forward: L has a unit diagonal.
        for j in 0..self.n {
            let bj = b.get(j).copied().unwrap_or(0.0);
            let s = at(&self.l_ptr, j);
            let e = at(&self.l_ptr, j.saturating_add(1));
            for t in s..e.min(self.l_val.len()) {
                let i = at(&self.l_row, t);
                let v = self.l_val.get(t).copied().unwrap_or(0.0);
                if let Some(slot) = b.get_mut(i) {
                    *slot -= v * bj;
                }
            }
        }
        // Обратный ход: U. / Back substitution: U.
        for i in (0..self.n).rev() {
            let d = self.u_diag.get(i).copied().unwrap_or(0.0);
            if !(d.abs() > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "sparse LU: zero diagonal",
                });
            }
            let mut s = b.get(i).copied().unwrap_or(0.0);
            let start = at(&self.u_ptr, i);
            let end = at(&self.u_ptr, i.saturating_add(1));
            for t in start..end.min(self.u_val.len()) {
                let j = at(&self.u_col, t);
                let v = self.u_val.get(t).copied().unwrap_or(0.0);
                s -= v * b.get(j).copied().unwrap_or(0.0);
            }
            if let Some(slot) = b.get_mut(i) {
                *slot = s / d;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::SparseLu;
    use crate::pattern::Pattern;
    use crate::triplet::Coo;
    use ogcs_core::{Error, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [(0, 0, 2.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    #[test]
    fn factor_non_square_returns_invalid_model() {
        let mut coo = Coo::default();
        coo.push(0, 1, 1.0);
        let a = coo.to_csr();
        assert!(matches!(
            SparseLu::factor(&Pattern::of(&a), &a),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn solve_reconstructs_right_hand_side() {
        let a = sample();
        let f = SparseLu::factor(&Pattern::of(&a), &a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let x_true = [1.0, -2.0];
            let mut b = [0.0; 2];
            a.spmv(&x_true, &mut b);
            assert!(f.solve(&mut b).is_ok());
            for k in 0..2 {
                assert!(close(b[k], x_true[k]));
            }
        }
    }

    #[test]
    fn solve_with_zero_first_pivot_uses_row_swap() {
        let mut coo = Coo::default();
        for (i, j, v) in [(0, 0, 0.0), (0, 1, 2.0), (1, 0, 1.0), (1, 1, 1.0)] {
            coo.push(i, j, v);
        }
        let a = coo.to_csr();
        let f = SparseLu::factor(&Pattern::of(&a), &a).unwrap();
        let mut b = [4.0, 3.0];
        assert!(f.solve(&mut b).is_ok());
        assert!(close(b[0], 1.0));
        assert!(close(b[1], 2.0));
    }

    #[test]
    fn factor_singular_returns_numerical() {
        let mut coo = Coo::default();
        for (i, j, v) in [(0, 0, 1.0), (0, 1, 2.0), (1, 0, 2.0), (1, 1, 4.0)] {
            coo.push(i, j, v);
        }
        let a = coo.to_csr();
        assert!(matches!(
            SparseLu::factor(&Pattern::of(&a), &a),
            Err(Error::Numerical { .. })
        ));
    }

    #[test]
    fn solve_dimension_mismatch_returns_invalid_model() {
        let a = sample();
        let f = SparseLu::factor(&Pattern::of(&a), &a).unwrap();
        let mut b = [0.0; 3];
        assert!(matches!(f.solve(&mut b), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn factor_of_identity_keeps_rhs() {
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        coo.push(1, 1, 1.0);
        let a = coo.to_csr();
        let f = SparseLu::factor(&Pattern::of(&a), &a).unwrap();
        let mut b = [5.0, -3.0];
        assert!(f.solve(&mut b).is_ok());
        assert!(close(b[0], 5.0));
        assert!(close(b[1], -3.0));
    }

    #[test]
    fn factor_rejects_non_finite_values() {
        let mut coo = Coo::default();
        coo.push(0, 0, f64::INFINITY);
        let a = coo.to_csr();
        assert!(matches!(
            SparseLu::factor(&Pattern::of(&a), &a),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn factor_of_empty_matrix_is_ok() {
        let a = crate::csr::Csr::default();
        let f = SparseLu::factor(&Pattern::of(&a), &a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut b: [f64; 0] = [];
            assert!(f.solve(&mut b).is_ok());
        }
    }

    #[test]
    fn solve_three_by_three_reconstructs_solution() {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 4.0),
            (0, 1, 1.0),
            (0, 2, 0.0),
            (1, 0, 1.0),
            (1, 1, 3.0),
            (1, 2, 1.0),
            (2, 0, 0.0),
            (2, 1, 1.0),
            (2, 2, 4.0),
        ] {
            coo.push(i, j, v);
        }
        let a = coo.to_csr();
        let f = SparseLu::factor(&Pattern::of(&a), &a).unwrap();
        let x_true = [1.0, -2.0, 0.5];
        let mut b = [0.0; 3];
        a.spmv(&x_true, &mut b);
        assert!(f.solve(&mut b).is_ok());
        for k in 0..3 {
            assert!(close(b[k], x_true[k]));
        }
    }
}
