// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/csr.rs
// Назначение: разреженное хранение по строкам (CSR), SpMV, масштабирование, транспонирование.
// Purpose   : compressed sparse row storage (CSR), SpMV, scaling, transpose.
//
// Математика: MATH.md §10 (SpMV y[i] = Σ_j A[i,j]·x[j]), §12.11 (D_r A D_c),
//             §8 (компенсированное суммирование)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csc::Csc;
use ogcs_math::NeumaierSum;

/// Читает индекс как `usize`; вне границ — 0 (паник нет).
/// Reads an index as `usize`; out of range yields 0 (no panics).
#[inline]
pub(crate) fn at(v: &[u32], i: usize) -> usize {
    v.get(i).copied().unwrap_or(0) as usize
}

/// Приводит длину к `u32` с насыщением. / Converts a length to `u32` with saturation.
#[inline]
pub(crate) fn len_u32(v: &[u32]) -> u32 {
    u32::try_from(v.len()).unwrap_or(u32::MAX)
}

/// Разреженная матрица в формате CSR (по строкам).
/// Sparse matrix in CSR (row-major) format.
///
/// # Математика / Math
/// `MATH.md` §10: `y[i] = Σ_j A[i,j]·x[j]`; `MATH.md` §12.11: эквилибрация
/// `D_r A D_c` выполняется `scale_rows`/`scale_cols` (D-007).
/// `MATH.md` §10: `y[i] = Σ_j A[i,j]·x[j]`; `MATH.md` §12.11: equilibration
/// `D_r A D_c` is done by `scale_rows`/`scale_cols` (D-007).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Инварианты / Invariants
/// `row_ptr.len() == rows + 1`, индексы столбцов внутри строки возрастают.
/// `row_ptr.len() == rows + 1`, column indices inside a row are ascending.
///
/// # Ошибки / Errors
/// Паник нет: вне границ `spmv` пропускает слагаемые, масштабирование — no-op.
/// Число столбцов выводится из максимального индекса: пустые хвостовые столбцы
/// не представимы (состав полей контракта заморожен).
/// No panics: out of range `spmv` skips terms and scaling is a no-op. The column
/// count is derived from the largest index: trailing empty columns cannot be
/// represented (the contract freezes the field layout).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Csr {
    /// Указатели строк, длина `rows + 1`. / Row pointers, length `rows + 1`.
    pub row_ptr: Vec<u32>,
    /// Индексы столбцов по строкам. / Column indices by rows.
    pub col_idx: Vec<u32>,
    /// Значения по строкам. / Values by rows.
    pub vals: Vec<f64>,
}

impl Csr {
    /// Произведение матрицы на вектор: `y ← A·x`.
    /// Matrix–vector product: `y ← A·x`.
    ///
    /// # Математика / Math
    /// `MATH.md` §10: `y[i] = Σ_j A[i,j]·x[j]`, накопление по Неймайеру (§8).
    /// `MATH.md` §10: `y[i] = Σ_j A[i,j]·x[j]`, Neumaier accumulation (§8).
    ///
    /// # Сложность / Complexity
    /// O(nnz), без аллокаций; лишние строки `y` не трогаются.
    /// O(nnz), allocation-free; extra entries of `y` are left untouched.
    pub fn spmv(&self, x: &[f64], y: &mut [f64]) {
        for (i, out) in y.iter_mut().enumerate().take(self.rows()) {
            let start = at(&self.row_ptr, i);
            let end = at(&self.row_ptr, i.saturating_add(1));
            let mut acc = NeumaierSum::new();
            for k in start..end.min(self.vals.len()) {
                let c = at(&self.col_idx, k);
                if let (Some(&v), Some(&xc)) = (self.vals.get(k), x.get(c)) {
                    acc.add(v * xc);
                }
            }
            *out = acc.total();
        }
    }

    /// Число строк. / Number of rows.
    #[inline]
    pub fn rows(&self) -> usize {
        self.row_ptr.len().saturating_sub(1)
    }

    /// Число столбцов: максимальный индекс + 1.
    /// Number of columns: the largest index + 1.
    #[inline]
    pub fn cols(&self) -> usize {
        let mut max_col = 0usize;
        let mut any = false;
        for &c in &self.col_idx {
            any = true;
            let cu = c as usize;
            if cu > max_col {
                max_col = cu;
            }
        }
        if any {
            max_col.saturating_add(1)
        } else {
            0
        }
    }

    /// Число ненулевых элементов (включая явные нули).
    /// Number of stored entries (including explicit zeros).
    #[inline]
    pub fn nnz(&self) -> usize {
        self.vals.len()
    }

    /// Транспонирование в CSC подсчётом (устойчиво по строкам).
    /// Transpose into CSC by counting sort (stable within rows).
    ///
    /// # Сложность / Complexity
    /// O(nnz + cols), без рекурсии. / O(nnz + cols), non-recursive.
    pub fn transpose(&self) -> Csc {
        let ncols = self.cols();
        let nnz = self.nnz();
        let mut col_ptr = vec![0u32; ncols.saturating_add(1)];
        for &c in &self.col_idx {
            let slot = (c as usize).saturating_add(1);
            if let Some(p) = col_ptr.get_mut(slot) {
                *p = p.saturating_add(1);
            }
        }
        for i in 1..col_ptr.len() {
            let prev = col_ptr.get(i.saturating_sub(1)).copied().unwrap_or(0);
            if let Some(p) = col_ptr.get_mut(i) {
                *p = p.saturating_add(prev);
            }
        }
        let mut cursor = col_ptr.clone();
        let mut row_idx = vec![0u32; nnz];
        let mut vals = vec![0.0f64; nnz];
        for r in 0..self.rows() {
            let start = at(&self.row_ptr, r);
            let end = at(&self.row_ptr, r.saturating_add(1));
            for k in start..end.min(nnz) {
                let c = at(&self.col_idx, k);
                let Some(pos) = cursor.get_mut(c) else {
                    continue;
                };
                let p = *pos as usize;
                if let Some(slot) = row_idx.get_mut(p) {
                    *slot = u32::try_from(r).unwrap_or(u32::MAX);
                }
                if let Some(slot) = vals.get_mut(p) {
                    *slot = self.vals.get(k).copied().unwrap_or(0.0);
                }
                *pos = pos.saturating_add(1);
            }
        }
        Csc {
            col_ptr,
            row_idx,
            vals,
        }
    }

    /// Масштабирование строк: `A ← D_r·A`. / Row scaling: `A ← D_r·A`.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.11, D-007: разреженная эквилибрация живёт здесь.
    /// `MATH.md` §12.11, D-007: sparse equilibration lives here.
    ///
    /// # Сложность / Complexity
    /// O(nnz), без аллокаций; отсутствующие множители трактуются как 1.
    /// O(nnz), allocation-free; missing factors are treated as 1.
    pub fn scale_rows(&mut self, d: &[f64]) {
        for i in 0..self.rows() {
            let f = d.get(i).copied().unwrap_or(1.0);
            let start = at(&self.row_ptr, i);
            let end = at(&self.row_ptr, i.saturating_add(1));
            for k in start..end.min(self.vals.len()) {
                if let Some(v) = self.vals.get_mut(k) {
                    *v *= f;
                }
            }
        }
    }

    /// Масштабирование столбцов: `A ← A·D_c`. / Column scaling: `A ← A·D_c`.
    ///
    /// # Сложность / Complexity
    /// O(nnz), без аллокаций. / O(nnz), allocation-free.
    pub fn scale_cols(&mut self, d: &[f64]) {
        for k in 0..self.vals.len() {
            let c = at(&self.col_idx, k);
            let f = d.get(c).copied().unwrap_or(1.0);
            if let Some(v) = self.vals.get_mut(k) {
                *v *= f;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Csr;
    use crate::triplet::Coo;
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::DenseMat;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> Csr {
        // A = [[1, 0, 2], [0, 3, 0]]
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        coo.push(0, 2, 2.0);
        coo.push(1, 1, 3.0);
        coo.to_csr()
    }

    fn dense_of(a: &Csr) -> DenseMat {
        let mut d = DenseMat::new(a.rows(), a.cols());
        for i in 0..a.rows() {
            let s = a.row_ptr[i] as usize;
            let e = a.row_ptr[i + 1] as usize;
            for k in s..e {
                d.set(i, a.col_idx[k] as usize, a.vals[k]);
            }
        }
        d
    }

    #[test]
    fn csr_dims_and_nnz_match_data() {
        let a = sample();
        assert_eq!(a.rows(), 2);
        assert_eq!(a.cols(), 3);
        assert_eq!(a.nnz(), 3);
    }

    #[test]
    fn csr_spmv_matches_dense_product() {
        let a = sample();
        let x = [1.0, -2.0, 0.5];
        let mut y = [0.0; 2];
        a.spmv(&x, &mut y);
        let d = dense_of(&a);
        let mut want = [0.0; 2];
        d.mul_vec(&x, &mut want);
        for i in 0..2 {
            assert!(close(y[i], want[i]));
        }
    }

    #[test]
    fn csr_spmv_with_short_input_skips_missing() {
        let a = sample();
        let x = [1.0];
        let mut y = [0.0; 2];
        a.spmv(&x, &mut y);
        assert!(close(y[0], 1.0));
        assert!(close(y[1], 0.0));
    }

    #[test]
    fn csr_spmv_with_short_output_writes_prefix() {
        let a = sample();
        let x = [1.0, 1.0, 1.0];
        let mut y = [0.0; 1];
        a.spmv(&x, &mut y);
        assert!(close(y[0], 3.0));
    }

    #[test]
    fn csr_transpose_roundtrips_values() {
        let a = sample();
        let t = a.transpose();
        assert_eq!(t.col_ptr.len(), a.cols() + 1);
        assert_eq!(t.vals.len(), a.nnz());
        let mut sum = 0.0;
        for v in &t.vals {
            sum += v;
        }
        assert!(close(sum, 6.0));
    }

    #[test]
    fn csr_scale_rows_multiplies_each_row() {
        let mut a = sample();
        a.scale_rows(&[2.0, 3.0]);
        let x = [1.0, 1.0, 1.0];
        let mut y = [0.0; 2];
        a.spmv(&x, &mut y);
        assert!(close(y[0], 6.0));
        assert!(close(y[1], 9.0));
    }

    #[test]
    fn csr_scale_cols_multiplies_each_column() {
        let mut a = sample();
        a.scale_cols(&[2.0, 3.0, 4.0]);
        let x = [1.0, 1.0, 1.0];
        let mut y = [0.0; 2];
        a.spmv(&x, &mut y);
        assert!(close(y[0], 10.0));
        assert!(close(y[1], 9.0));
    }

    #[test]
    fn csr_scale_with_short_factor_slice_keeps_rest() {
        let mut a = sample();
        a.scale_rows(&[2.0]);
        a.scale_cols(&[2.0]);
        let x = [1.0, 1.0, 1.0];
        let mut y = [0.0; 2];
        a.spmv(&x, &mut y);
        // row0: (1·2)·2 + (2·1)·1 = 8; row1: 3·1·1 = 3.
        assert!(close(y[0], 8.0));
        assert!(close(y[1], 3.0));
    }

    #[test]
    fn csr_default_is_empty() {
        let a = Csr::default();
        assert_eq!(a.rows(), 0);
        assert_eq!(a.cols(), 0);
        assert_eq!(a.nnz(), 0);
        let mut y: [f64; 0] = [];
        a.spmv(&[], &mut y);
    }
}
