// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/triplet.rs
// Назначение: COO-сборка якобиана и превращение в CSR с суммированием дубликатов.
// Purpose   : COO Jacobian assembly and conversion to CSR with duplicate summation.
//
// Математика: MATH.md §10 (COO → CSR: сортировка по (row, col), суммирование дубликатов),
//             §8 (компенсированное суммирование)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::{len_u32, Csr};
use ogcs_math::NeumaierSum;

/// Триплетное (COO) представление: буфер сборки якобиана.
/// Triplet (COO) representation: the Jacobian assembly buffer.
///
/// # Математика / Math
/// `MATH.md` §10: COO→CSR — сортировка по `(row, col)` и суммирование дубликатов.
/// `MATH.md` §10: COO→CSR sorts by `(row, col)` and sums duplicates.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Память / Memory
/// `clear` сохраняет ёмкость — буфер переиспользуется в горячем цикле (A8).
/// `clear` keeps the capacity — the buffer is reused in the hot loop (A8).
///
/// # Ошибки / Errors
/// Паник нет: индексы вне `u32` отбрасываются; значения не валидируются —
/// NaN обнаружится при факторизации (`InvalidModel`/`Numerical`).
/// No panics: indices beyond `u32` are dropped; values are not validated — a NaN
/// surfaces during factorization (`InvalidModel`/`Numerical`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Coo {
    /// Индексы строк. / Row indices.
    pub rows: Vec<u32>,
    /// Индексы столбцов. / Column indices.
    pub cols: Vec<u32>,
    /// Значения. / Values.
    pub vals: Vec<f64>,
}

impl Coo {
    /// Добавляет триплет; индексы вне `u32` отбрасываются.
    /// Pushes a triplet; indices beyond `u32` are dropped.
    ///
    /// # Сложность / Complexity
    /// O(1) амортизированно, без аллокаций при достаточной ёмкости.
    /// Amortised O(1), allocation-free with sufficient capacity.
    pub fn push(&mut self, r: usize, c: usize, v: f64) {
        let (Ok(r32), Ok(c32)) = (u32::try_from(r), u32::try_from(c)) else {
            return;
        };
        self.rows.push(r32);
        self.cols.push(c32);
        self.vals.push(v);
    }

    /// Очищает буфер, сохраняя ёмкость. / Clears the buffer, keeping the capacity.
    pub fn clear(&mut self) {
        self.rows.clear();
        self.cols.clear();
        self.vals.clear();
    }

    /// Собирает CSR: стабильная сортировка по `(row, col)`, дубликаты суммируются.
    /// Builds a CSR: stable sort by `(row, col)`, duplicates are summed.
    ///
    /// # Математика / Math
    /// `MATH.md` §10: сортировка по `(row, col)` + суммирование; накопление
    /// дубликатов — по Неймайеру (`MATH.md` §8). Явные нули сохраняются, чтобы
    /// `Pattern` не зависел от значений.
    /// `MATH.md` §10: sort by `(row, col)` plus summation; duplicates accumulate
    /// via Neumaier (`MATH.md` §8). Explicit zeros are kept so that `Pattern`
    /// does not depend on values.
    ///
    /// # Сложность / Complexity
    /// O(k log k) по числу триплетов, итеративно; аллокации — вне горячего цикла.
    /// O(k log k) in the number of triplets, iterative; allocations are outside
    /// the hot loop.
    pub fn to_csr(&self) -> Csr {
        let n = self.rows.len().min(self.cols.len()).min(self.vals.len());
        let mut order: Vec<u32> = Vec::with_capacity(n);
        for i in 0..n {
            order.push(u32::try_from(i).unwrap_or(u32::MAX));
        }
        // Полный ключ (row, col); устойчивость сохраняет порядок дубликатов.
        // Total key (row, col); stability preserves the order of duplicates.
        order.sort_by(|&a, &b| {
            let ra = self.rows.get(a as usize).copied().unwrap_or(0);
            let rb = self.rows.get(b as usize).copied().unwrap_or(0);
            let ca = self.cols.get(a as usize).copied().unwrap_or(0);
            let cb = self.cols.get(b as usize).copied().unwrap_or(0);
            ra.cmp(&rb).then(ca.cmp(&cb))
        });

        let mut row_ptr: Vec<u32> = Vec::new();
        let mut col_idx: Vec<u32> = Vec::new();
        let mut vals: Vec<f64> = Vec::new();
        row_ptr.push(0u32);
        if n == 0 {
            return Csr {
                row_ptr,
                col_idx,
                vals,
            };
        }

        let max_row = self
            .rows
            .get(order[n.saturating_sub(1)] as usize)
            .copied()
            .unwrap_or(0) as usize;
        let mut cur_row = 0usize;
        let mut i = 0usize;
        while i < n {
            let k = order.get(i).copied().unwrap_or(0) as usize;
            let r = self.rows.get(k).copied().unwrap_or(0) as usize;
            let c = self.cols.get(k).copied().unwrap_or(0);
            while cur_row < r {
                row_ptr.push(len_u32(&col_idx));
                cur_row = cur_row.saturating_add(1);
            }
            let mut acc = NeumaierSum::new();
            acc.add(self.vals.get(k).copied().unwrap_or(0.0));
            let mut j = i.saturating_add(1);
            while j < n {
                let k2 = order.get(j).copied().unwrap_or(0) as usize;
                let r2 = self.rows.get(k2).copied().unwrap_or(0) as usize;
                let c2 = self.cols.get(k2).copied().unwrap_or(0);
                if r2 != r || c2 != c {
                    break;
                }
                acc.add(self.vals.get(k2).copied().unwrap_or(0.0));
                j = j.saturating_add(1);
            }
            col_idx.push(c);
            vals.push(acc.total());
            i = j;
        }
        while cur_row <= max_row {
            row_ptr.push(len_u32(&col_idx));
            cur_row = cur_row.saturating_add(1);
        }
        Csr {
            row_ptr,
            col_idx,
            vals,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Coo;
    use ogcs_core::TAU_RELATIVE;
    use proptest::prelude::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn coo_push_appends_triplets() {
        let mut c = Coo::default();
        c.push(1, 2, 3.0);
        assert_eq!(c.rows, vec![1u32]);
        assert_eq!(c.cols, vec![2u32]);
        assert_eq!(c.vals, vec![3.0]);
    }

    #[test]
    fn coo_to_csr_sums_duplicates() {
        let mut c = Coo::default();
        c.push(0, 0, 1.0);
        c.push(0, 0, 2.0);
        c.push(0, 1, 5.0);
        let a = c.to_csr();
        assert_eq!(a.row_ptr, vec![0u32, 2]);
        assert_eq!(a.col_idx, vec![0u32, 1]);
        assert!(close(a.vals[0], 3.0));
        assert!(close(a.vals[1], 5.0));
    }

    #[test]
    fn coo_to_csr_sorts_unordered_input() {
        let mut c = Coo::default();
        c.push(1, 0, 4.0);
        c.push(0, 1, 2.0);
        c.push(0, 0, 1.0);
        let a = c.to_csr();
        assert_eq!(a.row_ptr, vec![0u32, 2, 3]);
        assert_eq!(a.col_idx, vec![0u32, 1, 0]);
        assert_eq!(a.vals, vec![1.0, 2.0, 4.0]);
    }

    #[test]
    fn coo_to_csr_fills_empty_rows() {
        let mut c = Coo::default();
        c.push(2, 1, 7.0);
        let a = c.to_csr();
        assert_eq!(a.row_ptr, vec![0u32, 0, 0, 1]);
        assert_eq!(a.rows(), 3);
    }

    #[test]
    fn coo_to_csr_keeps_explicit_zeros() {
        let mut c = Coo::default();
        c.push(0, 0, 0.0);
        let a = c.to_csr();
        assert_eq!(a.nnz(), 1);
        assert_eq!(a.vals, vec![0.0]);
    }

    #[test]
    fn coo_clear_keeps_capacity() {
        let mut c = Coo::default();
        c.push(0, 0, 1.0);
        let cap = c.vals.capacity();
        c.clear();
        assert!(c.vals.is_empty());
        assert_eq!(c.vals.capacity(), cap);
    }

    #[test]
    fn coo_empty_to_csr_has_single_pointer() {
        let a = Coo::default().to_csr();
        assert_eq!(a.row_ptr, vec![0u32]);
        assert_eq!(a.nnz(), 0);
    }

    #[test]
    fn coo_push_out_of_range_index_is_dropped() {
        let mut c = Coo::default();
        c.push(usize::MAX, 0, 1.0);
        assert!(c.vals.is_empty());
    }

    proptest! {
        #[test]
        fn coo_to_csr_row_sums_equal_triplet_sums(seed in 0u64..256) {
            // Детерминированный локальный генератор / deterministic local generator.
            let mut c = Coo::default();
            let mut want = [0.0f64; 3];
            let mut state = seed.wrapping_add(1);
            for k in 0..40usize {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let r = (state >> 33) as usize % 3;
                let cc = (state >> 41) as usize % 4;
                let v = ((state >> 20) & 0xFF) as f64 * 0.01 - 1.0;
                c.push(r, cc, v);
                want[r] += v;
                let _ = k;
            }
            let a = c.to_csr();
            let x = [1.0f64; 4];
            let mut y = [0.0f64; 3];
            a.spmv(&x, &mut y);
            for r in 0..3 {
                prop_assert!(close(y[r], want[r]));
            }
        }
    }
}
