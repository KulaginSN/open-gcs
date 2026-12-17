// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/pattern.rs
// Назначение: символьная структура разреженной матрицы, её хеш и паттерн AᵀA.
// Purpose   : symbolic structure of a sparse matrix, its hash and the AᵀA pattern.
//
// Математика: MATH.md §10 (Pattern: только индексы; hash структуры — ключ кэша;
//             AᵀA — символьное произведение паттернов), §9 (кэш символьной фазы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::{at, Csr};
use ogcs_core::hash_bytes;

/// Символьный паттерн: только индексы, без значений.
/// Symbolic pattern: indices only, no values.
///
/// # Математика / Math
/// `MATH.md` §10: `Pattern` — ключ кэша символьной факторизации; `jtj_pattern`
/// строит символьное произведение `AᵀA` без значений.
/// `MATH.md` §10: `Pattern` is the symbolic-factorization cache key;
/// `jtj_pattern` builds the symbolic `AᵀA` product without values.
///
/// # Детерминизм / Determinism
/// Хеш зависит только от индексов: изменение значений его не меняет.
/// The hash depends on indices only: changing values does not change it.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Pattern {
    /// Указатели строк, длина `rows + 1`. / Row pointers, length `rows + 1`.
    pub row_ptr: Vec<u32>,
    /// Индексы столбцов по строкам. / Column indices by rows.
    pub col_idx: Vec<u32>,
}

impl Pattern {
    /// Извлекает паттерн из CSR (значения отбрасываются).
    /// Extracts the pattern from a CSR (values are dropped).
    ///
    /// # Сложность / Complexity
    /// O(nnz), одна копия индексов. / O(nnz), one copy of the indices.
    pub fn of(csr: &Csr) -> Self {
        Self {
            row_ptr: csr.row_ptr.clone(),
            col_idx: csr.col_idx.clone(),
        }
    }

    /// Хеш структуры (FNV-1a с фиксированным seed из ядра).
    /// Structure hash (FNV-1a with the core's fixed seed).
    ///
    /// # Детерминизм / Determinism
    /// Байты индексов в little-endian, порядок фиксирован; значения не участвуют.
    /// Index bytes in little-endian, fixed order; values do not participate.
    ///
    /// # Сложность / Complexity
    /// O(nnz); вызывается при смене структуры, не в горячем цикле.
    /// O(nnz); called on structure changes, not in a hot loop.
    pub fn hash(&self) -> u64 {
        let mut bytes = Vec::with_capacity(
            self.row_ptr
                .len()
                .saturating_add(self.col_idx.len())
                .saturating_mul(4),
        );
        for &v in &self.row_ptr {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        for &v in &self.col_idx {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        hash_bytes(&bytes)
    }

    /// Символьный паттерн `AᵀA` (без значений).
    /// Symbolic pattern of `AᵀA` (no values).
    ///
    /// # Математика / Math
    /// `MATH.md` §10: `(AᵀA)[a,b] ≠ 0`, если существует строка `i` с ненулевыми
    /// `A[i,a]` и `A[i,b]`; строки результата упорядочены по возрастанию.
    /// `MATH.md` §10: `(AᵀA)[a,b] ≠ 0` if some row `i` has non-zero `A[i,a]` and
    /// `A[i,b]`; result rows are sorted ascending.
    ///
    /// # Сложность / Complexity
    /// O(Σ_i nnz(row_i)²), итеративно, без рекурсии.
    /// O(Σ_i nnz(row_i)²), iterative, non-recursive.
    pub fn jtj_pattern(&self) -> Pattern {
        let n = self.cols();
        let rows_of_col = self.rows_of_col(n);
        let mut row_ptr = Vec::with_capacity(n.saturating_add(1));
        let mut col_idx: Vec<u32> = Vec::new();
        let mut mark = vec![u32::MAX; n];
        row_ptr.push(0u32);
        for a in 0..n {
            let stamp = u32::try_from(a).unwrap_or(u32::MAX);
            let mut row: Vec<u32> = Vec::new();
            for &i in rows_of_col.get(a).map(Vec::as_slice).unwrap_or(&[]) {
                let s = at(&self.row_ptr, i as usize);
                let e = at(&self.row_ptr, (i as usize).saturating_add(1));
                for k in s..e.min(self.col_idx.len()) {
                    let b = at(&self.col_idx, k);
                    if let Some(m) = mark.get_mut(b) {
                        if *m != stamp {
                            *m = stamp;
                            row.push(u32::try_from(b).unwrap_or(u32::MAX));
                        }
                    }
                }
            }
            row.sort_unstable();
            col_idx.extend_from_slice(&row);
            row_ptr.push(u32::try_from(col_idx.len()).unwrap_or(u32::MAX));
        }
        Pattern { row_ptr, col_idx }
    }

    /// Число строк паттерна. / Number of pattern rows.
    pub(crate) fn rows(&self) -> usize {
        self.row_ptr.len().saturating_sub(1)
    }

    /// Число столбцов: максимальный индекс + 1.
    /// Number of columns: the largest index + 1.
    pub(crate) fn cols(&self) -> usize {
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

    /// Списки строк для каждого столбца (транспонированный индекс).
    /// Row lists per column (the transposed index).
    pub(crate) fn rows_of_col(&self, n: usize) -> Vec<Vec<u32>> {
        let mut out: Vec<Vec<u32>> = Vec::with_capacity(n);
        for _ in 0..n {
            out.push(Vec::new());
        }
        for i in 0..self.rows() {
            let s = at(&self.row_ptr, i);
            let e = at(&self.row_ptr, i.saturating_add(1));
            for k in s..e.min(self.col_idx.len()) {
                let c = at(&self.col_idx, k);
                if let Some(list) = out.get_mut(c) {
                    list.push(u32::try_from(i).unwrap_or(u32::MAX));
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::Pattern;
    use crate::triplet::Coo;

    fn sample() -> crate::csr::Csr {
        // A = [[1, 0, 2], [0, 3, 0]]
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        coo.push(0, 2, 2.0);
        coo.push(1, 1, 3.0);
        coo.to_csr()
    }

    #[test]
    fn pattern_of_drops_values() {
        let a = sample();
        let p = Pattern::of(&a);
        assert_eq!(p.row_ptr, a.row_ptr);
        assert_eq!(p.col_idx, a.col_idx);
    }

    #[test]
    fn pattern_hash_is_independent_of_values() {
        let a = sample();
        let mut b = a.clone();
        for v in b.vals.iter_mut() {
            *v *= -7.5;
        }
        assert_eq!(Pattern::of(&a).hash(), Pattern::of(&b).hash());
    }

    #[test]
    fn pattern_hash_changes_with_structure() {
        let a = sample();
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        coo.push(0, 1, 2.0);
        coo.push(1, 1, 3.0);
        let b = coo.to_csr();
        assert_ne!(Pattern::of(&a).hash(), Pattern::of(&b).hash());
    }

    #[test]
    fn pattern_hash_is_repeatable() {
        let p = Pattern::of(&sample());
        assert_eq!(p.hash(), p.hash());
    }

    #[test]
    fn jtj_pattern_matches_manual_product() {
        // AᵀA = [[1,0,2],[0,9,0],[2,0,4]] → паттерн: row0={0,2}, row1={1}, row2={0,2}
        let p = Pattern::of(&sample()).jtj_pattern();
        assert_eq!(p.row_ptr, vec![0u32, 2, 3, 5]);
        assert_eq!(p.col_idx, vec![0u32, 2, 1, 0, 2]);
    }

    #[test]
    fn jtj_pattern_of_empty_is_empty() {
        let p = Pattern::default().jtj_pattern();
        assert_eq!(p.row_ptr, vec![0u32]);
        assert!(p.col_idx.is_empty());
    }

    #[test]
    fn pattern_rows_of_col_lists_are_ascending() {
        let p = Pattern::of(&sample());
        let lists = p.rows_of_col(3);
        assert_eq!(lists[0], vec![0u32]);
        assert_eq!(lists[1], vec![1u32]);
        assert_eq!(lists[2], vec![0u32]);
    }
}
