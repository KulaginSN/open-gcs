// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/ordering/colamd.rs
// Назначение: упорядочение столбцов для QR и нормальных уравнений.
// Purpose   : column ordering for QR and normal equations.
//
// Математика: MATH.md §10 (COLAMD для QR / нормальных уравнений; AᵀA — символьное
//             произведение паттернов), §9 (RRQR)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::ordering::amd::{minimum_degree_order, symmetric_graph, Perm};
use crate::pattern::Pattern;

pub use crate::ordering::amd::Perm as ColumnPerm;

/// Упорядочение столбцов: минимальный степень на графе `AᵀA`.
/// Column ordering: minimum degree on the `AᵀA` graph.
///
/// # Математика / Math
/// `MATH.md` §10: COLAMD для QR/нормальных уравнений; граф столбцов — символьное
/// произведение `AᵀA` (`Pattern::jtj_pattern`), затем минимальный степень.
/// `MATH.md` §10: COLAMD for QR/normal equations; the column graph is the
/// symbolic `AᵀA` product (`Pattern::jtj_pattern`), then minimum degree.
///
/// # Детерминизм / Determinism
/// Тай-брейк по индексу столбца, обход по возрастанию.
/// Ties break by column index, traversal is ascending.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Сложность / Complexity
/// O(Σ_i nnz(row_i)²) на построение `AᵀA` плюс O(n²) упорядочения; итеративно.
/// O(Σ_i nnz(row_i)²) to build `AᵀA` plus O(n²) for the ordering; iterative.
///
/// # Вырождения / Degeneracies
/// Нет столбцов → пустая перестановка; пустые столбцы получают степень 0 и
/// исключаются первыми.
/// No columns yields an empty permutation; empty columns get degree 0 and are
/// eliminated first.
pub fn colamd(p: &Pattern) -> Perm {
    let n = p.cols();
    if n == 0 {
        return Perm::identity(0);
    }
    let sym = p.jtj_pattern();
    let mut adj = symmetric_graph(&sym);
    if adj.len() < n {
        adj.resize_with(n, Vec::new);
    }
    let order = minimum_degree_order(&mut adj);
    Perm::new(order)
}

#[cfg(test)]
mod tests {
    use super::colamd;
    use crate::ordering::amd::Perm;
    use crate::pattern::Pattern;
    use crate::triplet::Coo;

    fn chain_pattern() -> Pattern {
        // A = [[1, 1, 0], [0, 1, 1]] → граф столбцов — путь 0–1–2.
        // A = [[1, 1, 0], [0, 1, 1]] → the column graph is the path 0–1–2.
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        coo.push(0, 1, 1.0);
        coo.push(1, 1, 1.0);
        coo.push(1, 2, 1.0);
        Pattern::of(&coo.to_csr())
    }

    fn check_perm(perm: &Perm, n: usize) {
        assert_eq!(perm.p.len(), n);
        assert_eq!(perm.pinv.len(), n);
        let mut seen = vec![false; n];
        for (new, &old) in perm.p.iter().enumerate() {
            let o = old as usize;
            assert!(o < n);
            assert!(!seen[o]);
            seen[o] = true;
            assert_eq!(perm.pinv[o] as usize, new);
        }
    }

    #[test]
    fn colamd_empty_pattern_gives_empty_perm() {
        check_perm(&colamd(&Pattern::default()), 0);
    }

    #[test]
    fn colamd_orders_all_columns() {
        let perm = colamd(&chain_pattern());
        check_perm(&perm, 3);
    }

    #[test]
    fn colamd_chain_eliminates_endpoint_first() {
        // Степени: 0 → 1, 1 → 2, 2 → 1; минимальная с наименьшим индексом — 0.
        // Degrees: 0 → 1, 1 → 2, 2 → 1; the smallest index among minima is 0.
        let perm = colamd(&chain_pattern());
        assert_eq!(perm.p[0], 0u32);
    }

    #[test]
    fn colamd_is_deterministic() {
        let p = chain_pattern();
        assert_eq!(colamd(&p), colamd(&p));
    }

    #[test]
    fn colamd_handles_empty_columns() {
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        coo.push(0, 3, 1.0);
        let perm = colamd(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 4);
        assert_eq!(perm.p[0], 1u32);
    }

    #[test]
    fn colamd_single_column_gives_identity() {
        let mut coo = Coo::default();
        coo.push(0, 0, 2.0);
        let perm = colamd(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 1);
        assert_eq!(perm.p, vec![0u32]);
    }
}
