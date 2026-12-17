// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/traversal.rs
// Назначение: итеративные обходы графа — BFS и DFS.
// Purpose   : iterative graph traversals — BFS and DFS.
//
// Математика: MATH.md §13 (обходы графа структурного анализа)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::constraint_graph::{adjacency_csr, ConstraintGraph};

/// Обход в ширину из стартовой вершины.
/// A breadth-first traversal from the start vertex.
///
/// # Математика / Math
/// `MATH.md` §13: обходы графа. Каждая вершина посещается один раз; соседи
/// обрабатываются по возрастанию индексов.
/// `MATH.md` §13: graph traversals. Each vertex is visited once; neighbours are
/// processed in ascending index order.
///
/// # Сложность / Complexity
/// O(V + E) плюс построение КСР-смежности; итеративно, без рекурсии (A9).
/// O(V + E) plus the CSR adjacency build; iterative, non-recursive (A9).
///
/// # Ошибки / Errors
/// Паник нет; старт вне диапазона — обход не выполняется.
/// No panics; an out-of-range start performs no traversal.
pub fn bfs(g: &ConstraintGraph, start: u32, mut visit: impl FnMut(u32)) {
    let (ptr, adj) = adjacency_csr(g);
    let su = start as usize;
    if su >= g.n {
        return;
    }
    let mut seen = vec![false; g.n];
    let mut queue: Vec<u32> = Vec::with_capacity(g.n);
    queue.push(start);
    if let Some(slot) = seen.get_mut(su) {
        *slot = true;
    }
    let mut head = 0usize;
    while head < queue.len() {
        let v = queue.get(head).copied().unwrap_or(0);
        head = head.saturating_add(1);
        visit(v);
        let vu = v as usize;
        let s = ptr.get(vu).copied().unwrap_or(0);
        let e = ptr.get(vu.saturating_add(1)).copied().unwrap_or(s);
        for &w in adj.get(s..e).unwrap_or(&[]) {
            let wu = w as usize;
            if seen.get(wu).copied().unwrap_or(true) {
                continue;
            }
            if let Some(slot) = seen.get_mut(wu) {
                *slot = true;
            }
            queue.push(w);
        }
    }
}

/// Итеративный обход в глубину из стартовой вершины.
/// Ан итеративный depth-first traversal from the start vertex.
///
/// # Математика / Math
/// `MATH.md` §13: обходы графа; стек явный, рекурсия запрещена (A9).
/// `MATH.md` §13: graph traversals; the stack is explicit, recursion is
/// forbidden (A9).
///
/// # Детерминизм / Determinism
/// Соседи кладутся в стек в обратном порядке, поэтому посещаются по
/// возрастанию индексов.
/// Neighbours are pushed onto the stack in reverse order, so they are visited in
/// ascending index order.
///
/// # Сложность / Complexity
/// O(V + E); итеративно, без рекурсии. / O(V + E); iterative, non-recursive.
///
/// # Ошибки / Errors
/// Паник нет; старт вне диапазона — обход не выполняется.
/// No panics; an out-of-range start performs no traversal.
pub fn dfs_iterative(g: &ConstraintGraph, start: u32, mut visit: impl FnMut(u32)) {
    let (ptr, adj) = adjacency_csr(g);
    let su = start as usize;
    if su >= g.n {
        return;
    }
    let mut seen = vec![false; g.n];
    let mut stack: Vec<u32> = Vec::with_capacity(g.n);
    stack.push(start);
    while let Some(v) = stack.pop() {
        let vu = v as usize;
        if seen.get(vu).copied().unwrap_or(true) {
            continue;
        }
        if let Some(slot) = seen.get_mut(vu) {
            *slot = true;
        }
        visit(v);
        let s = ptr.get(vu).copied().unwrap_or(0);
        let e = ptr.get(vu.saturating_add(1)).copied().unwrap_or(s);
        let Some(row) = adj.get(s..e) else { continue };
        // Обратный порядок: вершина с меньшим индексом посещается раньше.
        // Reverse order: the smaller-index vertex is visited first.
        for &w in row.iter().rev() {
            let wu = w as usize;
            if !seen.get(wu).copied().unwrap_or(true) {
                stack.push(w);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{bfs, dfs_iterative};
    use crate::constraint_graph::ConstraintGraph;

    fn path_graph() -> ConstraintGraph {
        ConstraintGraph {
            n: 4,
            edges: vec![(0, 1, 1), (1, 2, 1), (2, 3, 1)],
        }
    }

    #[test]
    fn bfs_visits_component_in_level_order() {
        let mut got = Vec::new();
        bfs(&path_graph(), 1, |v| got.push(v));
        assert_eq!(got, vec![1u32, 0, 2, 3]);
    }

    #[test]
    fn dfs_visits_component_in_depth_order() {
        let mut got = Vec::new();
        dfs_iterative(&path_graph(), 0, |v| got.push(v));
        assert_eq!(got, vec![0u32, 1, 2, 3]);
    }

    #[test]
    fn traversals_skip_other_components() {
        let g = ConstraintGraph {
            n: 4,
            edges: vec![(0, 1, 1), (2, 3, 1)],
        };
        let mut got = Vec::new();
        bfs(&g, 0, |v| got.push(v));
        assert_eq!(got, vec![0u32, 1]);
        got.clear();
        dfs_iterative(&g, 2, |v| got.push(v));
        assert_eq!(got, vec![2u32, 3]);
    }

    #[test]
    fn traversals_out_of_range_start_visit_nothing() {
        let mut got = Vec::new();
        bfs(&path_graph(), 99, |v| got.push(v));
        dfs_iterative(&path_graph(), 99, |v| got.push(v));
        assert!(got.is_empty());
    }

    #[test]
    fn traversals_are_deterministic() {
        let g = ConstraintGraph {
            n: 5,
            edges: vec![(0, 2, 1), (0, 1, 1), (1, 3, 1), (2, 4, 1)],
        };
        let mut a = Vec::new();
        let mut b = Vec::new();
        bfs(&g, 0, |v| a.push(v));
        bfs(&g, 0, |v| b.push(v));
        assert_eq!(a, b);
        let mut c = Vec::new();
        let mut d = Vec::new();
        dfs_iterative(&g, 0, |v| c.push(v));
        dfs_iterative(&g, 0, |v| d.push(v));
        assert_eq!(c, d);
    }
}
