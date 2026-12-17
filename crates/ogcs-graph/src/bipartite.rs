// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/bipartite.rs
// Назначение: двудольный граф «уравнения ↔ переменные», ребро — ненулевой элемент J.
// Purpose   : the equations↔variables bipartite graph; an edge is a nonzero of J.
//
// Математика: MATH.md §13 (двудольный граф: уравнения ↔ переменные)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::SmallVec;

/// Двудольный граф: `n_eq` уравнений слева, `n_var` переменных справа;
/// `adj[eq]` — отсортированный список смежных переменных.
/// A bipartite graph: `n_eq` equations on the left, `n_var` variables on the
/// right; `adj[eq]` is the sorted list of adjacent variables.
///
/// # Математика / Math
/// `MATH.md` §13: двудольный граф «уравнения ↔ переменные», ребро соответствует
/// ненулевому элементу якобиана.
/// `MATH.md` §13: the equations↔variables bipartite graph; an edge corresponds
/// to a nonzero Jacobian entry.
///
/// # Детерминизм / Determinism
/// Рёбра каждой строки хранятся отсортированными и без дубликатов, поэтому
/// структура не зависит от порядка добавления.
/// Each row's edges are kept sorted and deduplicated, so the structure does not
/// depend on the insertion order.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// Паник нет: индексы вне диапазона игнорируются.
/// No panics: out-of-range indices are ignored.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Bipartite {
    /// Число уравнений. / Number of equations.
    pub n_eq: usize,
    /// Число переменных. / Number of variables.
    pub n_var: usize,
    /// Списки смежности по уравнениям. / Adjacency lists by equation.
    pub adj: Vec<SmallVec<u32, 4>>,
}

impl Bipartite {
    /// Добавляет ребро `eq — var` (идемпотентно, с сохранением сортировки).
    /// Adds the edge `eq — var` (idempotent, keeping the order sorted).
    ///
    /// # Сложность / Complexity
    /// O(deg) на вставку в отсортированный список.
    /// O(deg) for the insertion into the sorted list.
    pub fn add_edge(&mut self, eq: u32, var: u32) {
        let e = eq as usize;
        let v = var as usize;
        if e >= self.n_eq || v >= self.n_var {
            return;
        }
        let Some(row) = self.adj.get_mut(e) else {
            return;
        };
        match row.binary_search(&var) {
            Ok(_) => {}
            Err(pos) => row.insert(pos, var),
        }
    }

    /// Строит граф из списка рёбер. / Builds a graph from an edge list.
    ///
    /// # Сложность / Complexity
    /// O(E·deg) с сохранением сортировки; итеративно.
    /// O(E·deg) while keeping the order sorted; iterative.
    pub fn from_edges(n_eq: usize, n_var: usize, edges: &[(u32, u32)]) -> Self {
        let mut g = Self {
            n_eq,
            n_var,
            adj: (0..n_eq).map(|_| SmallVec::new()).collect(),
        };
        for &(e, v) in edges {
            g.add_edge(e, v);
        }
        g
    }
}

#[cfg(test)]
mod tests {
    use super::Bipartite;

    #[test]
    fn add_edge_keeps_sorted_and_deduplicated() {
        let mut g = Bipartite::from_edges(2, 4, &[]);
        g.add_edge(0, 3);
        g.add_edge(0, 1);
        g.add_edge(0, 1);
        g.add_edge(0, 2);
        assert_eq!(g.adj[0].to_vec(), vec![1u32, 2, 3]);
    }

    #[test]
    fn add_edge_ignores_out_of_range() {
        let mut g = Bipartite {
            n_eq: 1,
            n_var: 1,
            adj: vec![Default::default()],
        };
        g.add_edge(5, 0);
        g.add_edge(0, 5);
        assert!(g.adj[0].is_empty());
    }

    #[test]
    fn from_edges_builds_structure() {
        let g = Bipartite::from_edges(3, 3, &[(0, 0), (0, 1), (2, 2), (0, 0)]);
        assert_eq!(g.n_eq, 3);
        assert_eq!(g.n_var, 3);
        assert_eq!(g.adj[0].to_vec(), vec![0u32, 1]);
        assert_eq!(g.adj[2].to_vec(), vec![2u32]);
        assert!(g.adj[1].is_empty());
    }

    #[test]
    fn from_edges_is_insertion_order_independent() {
        let a = Bipartite::from_edges(2, 3, &[(0, 2), (0, 0), (1, 1)]);
        let b = Bipartite::from_edges(2, 3, &[(1, 1), (0, 0), (0, 2)]);
        assert_eq!(a, b);
    }

    #[test]
    fn default_graph_is_empty() {
        let g = Bipartite::default();
        assert_eq!(g.n_eq, 0);
        assert_eq!(g.n_var, 0);
        assert!(g.adj.is_empty());
    }
}
