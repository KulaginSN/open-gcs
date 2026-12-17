// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/ordering/amd.rs
// Назначение: приближённый минимальный степень для Холецкого; тип перестановки Perm.
// Purpose   : approximate minimum degree for Cholesky; the Perm permutation type.
//
// Математика: MATH.md §10 (AMD: приближённый минимальный степень, для Холецкого),
//             §9 (символьная фаза один раз), §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::at;
use crate::pattern::Pattern;

/// Перестановка индексов: `p[new] = old`, `pinv[old] = new`.
/// Index permutation: `p[new] = old`, `pinv[old] = new`.
///
/// # Математика / Math
/// `MATH.md` §10: упорядочение уменьшает заполнение фактора; применение к
/// матрице — `A_perm[i][j] = A[p[i]][p[j]]`.
/// `MATH.md` §10: ordering reduces factor fill; applying it to a matrix gives
/// `A_perm[i][j] = A[p[i]][p[j]]`.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Инварианты / Invariants
/// `p` — биекция `0..n`, `pinv[p[i]] == i`.
/// `p` is a bijection on `0..n`, `pinv[p[i]] == i`.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Perm {
    /// Прямая перестановка: новый индекс → старый.
    /// Forward permutation: new index → old index.
    pub p: Vec<u32>,
    /// Обратная перестановка: старый индекс → новый.
    /// Inverse permutation: old index → new index.
    pub pinv: Vec<u32>,
}

impl Perm {
    /// Собирает перестановку и обратную к ней (внутри крейта).
    /// Builds the permutation and its inverse (crate-internal).
    pub(crate) fn new(p: Vec<u32>) -> Self {
        let n = p.len();
        let mut pinv = vec![u32::MAX; n];
        for (new, &old) in p.iter().enumerate() {
            if let Some(slot) = pinv.get_mut(old as usize) {
                *slot = u32::try_from(new).unwrap_or(u32::MAX);
            }
        }
        Self { p, pinv }
    }

    /// Тождественная перестановка `0..n` (внутри крейта).
    /// The identity permutation `0..n` (crate-internal).
    pub(crate) fn identity(n: usize) -> Self {
        let mut p = Vec::with_capacity(n);
        for i in 0..n {
            p.push(u32::try_from(i).unwrap_or(u32::MAX));
        }
        Self::new(p)
    }
}

/// Симметричный граф паттерна: соседи по возрастанию, без петель и дубликатов.
/// Symmetric pattern graph: ascending neighbours, no loops, no duplicates.
///
/// Граф — объединение `A` и `Aᵀ`; размер `max(rows, cols)`.
/// The graph is the union of `A` and `Aᵀ`; its size is `max(rows, cols)`.
pub(crate) fn symmetric_graph(p: &Pattern) -> Vec<Vec<u32>> {
    let n = p.rows().max(p.cols());
    let mut adj: Vec<Vec<u32>> = Vec::with_capacity(n);
    for _ in 0..n {
        adj.push(Vec::new());
    }
    for i in 0..p.rows() {
        let s = at(&p.row_ptr, i);
        let e = at(&p.row_ptr, i.saturating_add(1));
        for k in s..e.min(p.col_idx.len()) {
            let j = at(&p.col_idx, k);
            if i == j || i >= n || j >= n {
                continue;
            }
            let iu = u32::try_from(i).unwrap_or(u32::MAX);
            let ju = u32::try_from(j).unwrap_or(u32::MAX);
            if let Some(list) = adj.get_mut(i) {
                list.push(ju);
            }
            if let Some(list) = adj.get_mut(j) {
                list.push(iu);
            }
        }
    }
    for list in adj.iter_mut() {
        list.sort();
        list.dedup();
    }
    adj
}

/// Вставка в отсортированный список без дубликатов.
/// Inserts into a sorted list without duplicates.
fn insert_sorted(list: &mut Vec<u32>, v: u32) {
    if let Err(pos) = list.binary_search(&v) {
        list.insert(pos, v);
    }
}

/// Упорядочение минимального степени на графе исключения.
/// Minimum-degree ordering on the elimination graph.
///
/// Точный минимальный степень (упрощённый AMD без quotient-graph): после
/// исключения вершины её живые соседи образуют клику. Тай-брейк — по индексу.
/// Exact minimum degree (a simplified AMD without a quotient graph): after a
/// vertex is eliminated its live neighbours form a clique. Ties break by index.
///
/// # Сложность / Complexity
/// O(n²) на поиск минимума плюс стоимость заполнения; итеративно, без рекурсии.
/// O(n²) for the minimum search plus the fill cost; iterative, non-recursive.
pub(crate) fn minimum_degree_order(adj: &mut [Vec<u32>]) -> Vec<u32> {
    let n = adj.len();
    let mut order: Vec<u32> = Vec::with_capacity(n);
    let mut eliminated = vec![false; n];
    // Буфер соседей переиспользуется: без аллокаций на шаг.
    // The neighbour buffer is reused: no per-step allocations.
    let mut nbrs: Vec<u32> = Vec::with_capacity(n);
    for _ in 0..n {
        let mut best = usize::MAX;
        let mut best_deg = usize::MAX;
        for (v, list) in adj.iter().enumerate() {
            if eliminated.get(v).copied().unwrap_or(true) {
                continue;
            }
            let d = list.len();
            if d < best_deg {
                best_deg = d;
                best = v;
            }
        }
        if best == usize::MAX {
            break;
        }
        let best_u32 = u32::try_from(best).unwrap_or(u32::MAX);
        order.push(best_u32);
        if let Some(slot) = eliminated.get_mut(best) {
            *slot = true;
        }
        nbrs.clear();
        for &u in adj.get(best).map(Vec::as_slice).unwrap_or(&[]) {
            if !eliminated.get(u as usize).copied().unwrap_or(true) {
                nbrs.push(u);
            }
        }
        // Заполнение: клика на живых соседях / fill: clique on live neighbours.
        for (i, &u) in nbrs.iter().enumerate() {
            for (j, &w) in nbrs.iter().enumerate() {
                if i == j {
                    continue;
                }
                if let Some(list) = adj.get_mut(u as usize) {
                    insert_sorted(list, w);
                }
            }
        }
        for &u in &nbrs {
            if let Some(list) = adj.get_mut(u as usize) {
                list.retain(|&x| x != best_u32);
            }
        }
        if let Some(list) = adj.get_mut(best) {
            list.clear();
        }
    }
    order
}

/// Приближённый минимальный степень: упорядочение для разреженного Холецкого.
/// Approximate minimum degree: the ordering for sparse Cholesky.
///
/// # Математика / Math
/// `MATH.md` §10: AMD для Холецкого. Вход симметризуется объединением `A` и `Aᵀ`,
/// диагональ отбрасывается; далее — минимальный степень на графе исключения.
/// `MATH.md` §10: AMD for Cholesky. The input is symmetrised as the union of `A`
/// and `Aᵀ`, the diagonal is dropped, then minimum degree runs on the
/// elimination graph.
///
/// # Детерминизм / Determinism
/// Обход по возрастанию индексов, тай-брейк по индексу; результат не зависит
/// от числа потоков.
/// Ascending-index traversal, index tie-break; the result is thread-count independent.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Сложность / Complexity
/// O(n²) плюс заполнение; итеративно, без рекурсии. Символьная фаза — один раз
/// на структуру, аллокации допустимы.
/// O(n²) plus fill; iterative, non-recursive. The symbolic phase runs once per
/// structure, so allocations are acceptable.
///
/// # Вырождения / Degeneracies
/// Пустой паттерн → пустая перестановка; изолированные вершины исключаются
/// первыми (степень 0).
/// An empty pattern yields an empty permutation; isolated vertices are
/// eliminated first (degree 0).
pub fn amd(p: &Pattern) -> Perm {
    let mut adj = symmetric_graph(p);
    if adj.is_empty() {
        return Perm::identity(0);
    }
    let order = minimum_degree_order(&mut adj);
    Perm::new(order)
}

#[cfg(test)]
mod tests {
    use super::{amd, Perm};
    use crate::pattern::Pattern;
    use crate::triplet::Coo;

    fn path_pattern(n: usize) -> Pattern {
        let mut coo = Coo::default();
        for i in 0..n.saturating_sub(1) {
            coo.push(i, i.saturating_add(1), 1.0);
        }
        Pattern::of(&coo.to_csr())
    }

    fn star_pattern(leaves: usize) -> Pattern {
        let mut coo = Coo::default();
        for i in 1..=leaves {
            coo.push(0, i, 1.0);
        }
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
    fn amd_empty_pattern_gives_empty_perm() {
        let perm = amd(&Pattern::default());
        check_perm(&perm, 0);
    }

    #[test]
    fn amd_path_pattern_gives_valid_perm() {
        let perm = amd(&path_pattern(12));
        check_perm(&perm, 12);
    }

    #[test]
    fn amd_star_eliminates_leaf_first() {
        // Центр 0 имеет степень 4, листья 1..4 — степень 1; тай-брейк по индексу.
        // Centre 0 has degree 4, leaves 1..4 have degree 1; ties break by index.
        let perm = amd(&star_pattern(4));
        check_perm(&perm, 5);
        assert_eq!(perm.p[0], 1u32);
    }

    #[test]
    fn amd_is_deterministic() {
        let p = path_pattern(20);
        assert_eq!(amd(&p), amd(&p));
    }

    #[test]
    fn amd_ignores_diagonal_entries() {
        let mut coo = Coo::default();
        coo.push(0, 0, 5.0);
        coo.push(1, 1, 7.0);
        let perm = amd(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 2);
        assert_eq!(perm.p, vec![0u32, 1]);
    }

    #[test]
    fn amd_covers_disconnected_components() {
        let mut coo = Coo::default();
        coo.push(0, 1, 1.0);
        coo.push(2, 3, 1.0);
        let perm = amd(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 4);
    }

    #[test]
    fn perm_identity_is_consistent() {
        let perm = Perm::identity(3);
        check_perm(&perm, 3);
        assert_eq!(perm.p, vec![0u32, 1, 2]);
    }

    #[test]
    fn perm_new_inverts_mapping() {
        let perm = Perm::new(vec![2u32, 0, 1]);
        check_perm(&perm, 3);
        assert_eq!(perm.pinv, vec![1u32, 2, 0]);
    }
}
