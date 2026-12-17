// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/matrix/dense.rs
// Назначение: динамическая плотная матрица блока — доступ, SpMV, произведение JᵀJ.
// Purpose   : dynamic dense block matrix — access, SpMV, the JᵀJ product.
//
// Математика: MATH.md §8 (компенсированное суммирование), §9 (плотные блоки),
//             §12.2 (JᵀJ), §19 (O(k³) при k ≤ DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc.

use crate::robust::summation::NeumaierSum;
use alloc::vec::Vec;

/// Нулевой буфер без паники при невозможности резервирования.
/// Zero-filled buffer without panicking when reservation fails.
fn zero_vec(len: usize) -> Vec<f64> {
    let mut v = Vec::new();
    if v.try_reserve_exact(len).is_ok() {
        v.resize(len, 0.0);
    }
    v
}

/// Плотная матрица блока решателя, построчное хранение.
/// Dense solver-block matrix, row-major storage.
///
/// # Математика / Math
/// `MATH.md` §9: плотные разложения применяются к блокам `k ≤ DENSE_LIMIT`;
/// `MATH.md` §12.2: `jtj` строит нормальную матрицу `JᵀJ`.
/// `MATH.md` §9: dense decompositions apply to blocks `k ≤ DENSE_LIMIT`;
/// `MATH.md` §12.2: `jtj` builds the normal matrix `JᵀJ`.
///
/// # Единицы / Units
/// Безразмерные внутренние (масштабированные) величины.
/// Dimensionless internal (scaled) quantities.
///
/// # Ошибки / Errors
/// Паник нет: вне границ `get` даёт `0.0`, `set` — no-op; при несовпадении
/// длин в `mul_vec` берётся пересечение индексов.
/// No panics: out of range `get` gives `0.0`, `set` is a no-op; on length
/// mismatch `mul_vec` uses the index intersection.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DenseMat {
    /// Число строк. / Number of rows.
    rows: usize,
    /// Число столбцов. / Number of columns.
    cols: usize,
    /// Значения по строкам. / Row-major values.
    data: Vec<f64>,
}

impl DenseMat {
    /// Нулевая матрица `rows × cols`; буфер выделяется один раз, вне горячего цикла.
    /// Zero matrix `rows × cols`; the buffer is allocated once, outside hot loops.
    ///
    /// # Ошибки / Errors
    /// При невозможности выделения данных матрица остаётся пустой: `get` даёт
    /// `0.0`, `set` — no-op (паник нет).
    /// If the allocation fails the matrix stays empty: `get` gives `0.0`,
    /// `set` is a no-op (no panics).
    pub fn new(rows: usize, cols: usize) -> Self {
        let len = rows.checked_mul(cols).unwrap_or(0);
        Self {
            rows,
            cols,
            data: zero_vec(len),
        }
    }

    /// Число строк. / Number of rows.
    #[inline]
    pub fn rows(&self) -> usize {
        self.rows
    }

    /// Число столбцов. / Number of columns.
    #[inline]
    pub fn cols(&self) -> usize {
        self.cols
    }

    /// Элемент `(r, c)`; вне границ — `0.0`.
    /// Element `(r, c)`; out of range — `0.0`.
    #[inline]
    pub fn get(&self, r: usize, c: usize) -> f64 {
        if r >= self.rows || c >= self.cols {
            return 0.0;
        }
        let idx = r.saturating_mul(self.cols).saturating_add(c);
        self.data.get(idx).copied().unwrap_or(0.0)
    }

    /// Записывает элемент `(r, c)`; вне границ — no-op.
    /// Writes element `(r, c)`; out of range — no-op.
    #[inline]
    pub fn set(&mut self, r: usize, c: usize, v: f64) {
        if r >= self.rows || c >= self.cols {
            return;
        }
        let idx = r.saturating_mul(self.cols).saturating_add(c);
        if let Some(slot) = self.data.get_mut(idx) {
            *slot = v;
        }
    }

    /// `y ← A·x` с компенсированным накоплением по строке.
    /// `y ← A·x` with compensated per-row accumulation.
    ///
    /// # Сложность / Complexity
    /// O(rows·cols), без аллокаций. / O(rows·cols), allocation-free.
    pub fn mul_vec(&self, x: &[f64], y: &mut [f64]) {
        for (r, out) in y.iter_mut().enumerate().take(self.rows) {
            let row = self.row(r);
            let mut acc = NeumaierSum::new();
            for (&a, &xi) in row.iter().zip(x.iter()) {
                acc.add(a * xi);
            }
            *out = acc.total();
        }
    }

    /// `out ← AᵀA` (симметричная, `cols × cols`), верхний треугольник зеркалится.
    /// `out ← AᵀA` (symmetric, `cols × cols`), the upper triangle is mirrored.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.2: нормальная матрица Гаусса–Ньютона.
    /// `MATH.md` §12.2: the Gauss–Newton normal matrix.
    ///
    /// # Сложность / Complexity
    /// O(rows·cols²); буфер `out` переиспользуется при совпадении размеров.
    /// O(rows·cols²); the `out` buffer is reused when the sizes match.
    pub fn jtj(&self, out: &mut DenseMat) {
        let n = self.cols;
        out.resize(n, n);
        for i in 0..n {
            for j in i..n {
                let mut acc = NeumaierSum::new();
                for r in 0..self.rows {
                    acc.add(self.get(r, i) * self.get(r, j));
                }
                let v = acc.total();
                out.set(i, j, v);
                out.set(j, i, v);
            }
        }
    }

    /// Сборка из буфера (внутри крейта): длина приводится к `rows·cols`.
    /// Builds from a buffer (crate-internal): the length is fit to `rows·cols`.
    pub(crate) fn from_data(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        let want = rows.checked_mul(cols).unwrap_or(0);
        if data.len() == want {
            return Self { rows, cols, data };
        }
        let mut buf = zero_vec(want);
        for (dst, &src) in buf.iter_mut().zip(data.iter()) {
            *dst = src;
        }
        Self {
            rows,
            cols,
            data: buf,
        }
    }

    /// Меняет размеры; при совпадении буфер сохраняется (переиспользование).
    /// Resizes; the buffer is kept when the sizes match (reuse).
    pub(crate) fn resize(&mut self, rows: usize, cols: usize) {
        if self.rows == rows && self.cols == cols {
            return;
        }
        self.rows = rows;
        self.cols = cols;
        self.data = zero_vec(rows.checked_mul(cols).unwrap_or(0));
    }

    /// Строка `r` как срез; вне границ — пустой срез.
    /// Row `r` as a slice; out of range — an empty slice.
    pub fn row(&self, r: usize) -> &[f64] {
        if r >= self.rows {
            return &[];
        }
        let base = r.saturating_mul(self.cols);
        let end = base.saturating_add(self.cols);
        self.data.get(base..end).unwrap_or(&[])
    }

    /// Строка `r` как изменяемый срез; вне границ — пустой срез.
    /// Row `r` as a mutable slice; out of range — an empty slice.
    pub fn row_mut(&mut self, r: usize) -> &mut [f64] {
        if r >= self.rows {
            return &mut [];
        }
        let base = r.saturating_mul(self.cols);
        let end = base.saturating_add(self.cols);
        self.data.get_mut(base..end).unwrap_or(&mut [])
    }

    /// Единичная матрица `n × n` (внутри крейта).
    /// Identity matrix `n × n` (crate-internal).
    pub(crate) fn identity(n: usize) -> Self {
        let mut m = Self::new(n, n);
        for i in 0..n {
            m.set(i, i, 1.0);
        }
        m
    }

    /// Сырые данные по строкам (внутри крейта).
    /// Raw row-major data (crate-internal).
    pub(crate) fn data(&self) -> &[f64] {
        &self.data
    }
}

#[cfg(test)]
mod tests {
    use super::DenseMat;
    use alloc::vec;
    use alloc::vec::Vec;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> DenseMat {
        // A = [[1, 2], [3, 4], [5, 6]]
        let mut a = DenseMat::new(3, 2);
        let vals = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        for (k, v) in vals.iter().enumerate() {
            a.set(k / 2, k % 2, *v);
        }
        a
    }

    #[test]
    fn dense_new_is_zero_with_requested_dims() {
        let a = DenseMat::new(2, 3);
        assert_eq!(a.rows(), 2);
        assert_eq!(a.cols(), 3);
        assert!(close(a.get(1, 2), 0.0));
    }

    #[test]
    fn dense_set_and_get_roundtrip() {
        let mut a = DenseMat::new(2, 2);
        a.set(1, 0, -7.5);
        assert!(close(a.get(1, 0), -7.5));
        assert!(close(a.get(0, 1), 0.0));
    }

    #[test]
    fn dense_out_of_range_get_is_zero_and_set_is_noop() {
        let mut a = DenseMat::new(1, 1);
        a.set(5, 5, 1.0);
        assert!(close(a.get(5, 5), 0.0));
        assert!(close(a.get(0, 0), 0.0));
    }

    #[test]
    fn dense_mul_vec_matches_manual_product() {
        let a = sample();
        let x = [1.0, -1.0];
        let mut y = [0.0; 3];
        a.mul_vec(&x, &mut y);
        assert!(close(y[0], -1.0));
        assert!(close(y[1], -1.0));
        assert!(close(y[2], -1.0));
    }

    #[test]
    fn dense_mul_vec_with_short_input_uses_intersection() {
        let a = sample();
        let x = [2.0];
        let mut y = [0.0; 3];
        a.mul_vec(&x, &mut y);
        assert!(close(y[0], 2.0));
        assert!(close(y[1], 6.0));
        assert!(close(y[2], 10.0));
    }

    #[test]
    fn dense_mul_vec_with_short_output_writes_prefix() {
        let a = sample();
        let x = [1.0, 1.0];
        let mut y = [0.0; 1];
        a.mul_vec(&x, &mut y);
        assert!(close(y[0], 3.0));
    }

    #[test]
    fn dense_jtj_is_symmetric_and_matches_manual() {
        let a = sample();
        let mut out = DenseMat::default();
        a.jtj(&mut out);
        assert_eq!(out.rows(), 2);
        assert_eq!(out.cols(), 2);
        // AᵀA = [[35, 44], [44, 56]]
        assert!(close(out.get(0, 0), 35.0));
        assert!(close(out.get(0, 1), 44.0));
        assert!(close(out.get(1, 0), 44.0));
        assert!(close(out.get(1, 1), 56.0));
    }

    #[test]
    fn dense_jtj_reuses_matching_buffer() {
        let a = sample();
        let mut out = DenseMat::new(2, 2);
        a.jtj(&mut out);
        let ptr: *const f64 = out.data().as_ptr();
        a.jtj(&mut out);
        assert_eq!(ptr, out.data().as_ptr());
    }

    #[test]
    fn dense_from_data_normalizes_length() {
        let a = DenseMat::from_data(2, 2, vec![1.0, 2.0]);
        assert!(close(a.get(0, 0), 1.0));
        assert!(close(a.get(1, 1), 0.0));
        let b = DenseMat::from_data(1, 1, vec![9.0, 8.0]);
        assert!(close(b.get(0, 0), 9.0));
    }

    #[test]
    fn dense_identity_has_unit_diagonal() {
        let i = DenseMat::identity(3);
        let x = [1.0, -2.0, 3.0];
        let mut y = [0.0; 3];
        i.mul_vec(&x, &mut y);
        assert_eq!(y, x);
    }

    #[test]
    fn dense_row_helpers_are_bounds_safe() {
        let mut a = sample();
        assert_eq!(a.row(0).len(), 2);
        assert!(a.row(100).is_empty());
        assert!(a.row_mut(100).is_empty());
        let row = a.row_mut(1);
        let collected: Vec<f64> = row.to_vec();
        assert_eq!(collected, vec![3.0, 4.0]);
    }

    #[test]
    fn dense_resize_keeps_dims_and_clears_data() {
        let mut a = sample();
        a.resize(2, 2);
        assert_eq!(a.rows(), 2);
        assert!(close(a.get(0, 0), 0.0));
        a.resize(2, 2);
        assert_eq!(a.cols(), 2);
    }
}
