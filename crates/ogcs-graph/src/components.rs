// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/components.rs
// Назначение: система непересекающихся множеств и компоненты связности.
// Purpose   : a disjoint-set union structure and connected components.
//
// Математика: MATH.md §13 (компоненты: union-find), §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::constraint_graph::{adjacency_csr, ConstraintGraph};

/// Система непересекающихся множеств: сжатие путей и объединение по рангу.
/// Итеративная реализация без рекурсии.
/// A disjoint-set union: path compression and union by rank. An iterative,
/// recursion-free implementation.
///
/// # Сложность / Complexity
/// Почти O(1) амортизированно на операцию (обратная функция Аккермана).
/// Nearly O(1) amortized per operation (inverse Ackermann).
///
/// # Ошибки / Errors
/// Паник нет: индексы вне диапазона возвращаются как есть и не объединяются.
/// No panics: out-of-range indices are returned as-is and never unioned.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct UnionFind {
    /// Родитель вершины. / The parent of each vertex.
    parent: Vec<u32>,
    /// Ранг дерева. / The tree rank.
    rank: Vec<u8>,
}

impl UnionFind {
    /// Создаёт структуру из `n` одиночных множеств.
    /// Creates a structure of `n` singleton sets.
    pub fn new(n: usize) -> Self {
        Self {
            parent: (0..n).map(|i| i as u32).collect(),
            rank: vec![0u8; n],
        }
    }

    /// Находит корень множества со сжатием путей.
    /// Finds the set root with path compression.
    ///
    /// # Сложность / Complexity
    /// Итеративно, без рекурсии. / Iterative, non-recursive.
    pub fn find(&mut self, x: u32) -> u32 {
        let xu = x as usize;
        if xu >= self.parent.len() {
            return x;
        }
        let mut root = xu;
        loop {
            let p = self.parent.get(root).copied().unwrap_or(root as u32) as usize;
            if p == root {
                break;
            }
            root = p;
        }
        // Сжатие пути. / Path compression.
        let mut cur = xu;
        while cur != root {
            let next = self.parent.get(cur).copied().unwrap_or(cur as u32) as usize;
            if let Some(slot) = self.parent.get_mut(cur) {
                *slot = root as u32;
            }
            cur = next;
        }
        root as u32
    }

    /// Объединяет два множества по рангу.
    /// Unions two sets by rank.
    pub fn union(&mut self, a: u32, b: u32) {
        let ra = self.find(a) as usize;
        let rb = self.find(b) as usize;
        if ra == rb || ra >= self.parent.len() || rb >= self.parent.len() {
            return;
        }
        let rka = self.rank.get(ra).copied().unwrap_or(0);
        let rkb = self.rank.get(rb).copied().unwrap_or(0);
        match rka.cmp(&rkb) {
            std::cmp::Ordering::Less => {
                if let Some(slot) = self.parent.get_mut(ra) {
                    *slot = rb as u32;
                }
            }
            std::cmp::Ordering::Greater => {
                if let Some(slot) = self.parent.get_mut(rb) {
                    *slot = ra as u32;
                }
            }
            std::cmp::Ordering::Equal => {
                if let Some(slot) = self.parent.get_mut(rb) {
                    *slot = ra as u32;
                }
                if let Some(slot) = self.rank.get_mut(ra) {
                    *slot = rka.saturating_add(1);
                }
            }
        }
    }
}

/// Метки компонент связности и их число.
/// Connected-component labels and their count.
///
/// # Инварианты / Invariants
/// `labels.len() == n`; метки — `0..count`; компонента с наименьшим индексом
/// вершины получает наименьшую метку.
/// `labels.len() == n`; labels are `0..count`; the component containing the
/// smallest vertex index gets the smallest label.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Components {
    /// Метка компоненты для каждой вершины. / The component label of each vertex.
    pub labels: Vec<u32>,
    /// Число компонент. / Number of components.
    pub count: usize,
}

/// Компоненты связности графа ограничений.
/// Connected components of the constraint graph.
///
/// # Математика / Math
/// `MATH.md` §13: порядок решения — сначала компоненты связности.
/// `MATH.md` §13: the solution order starts with the connected components.
///
/// # Детерминизм / Determinism
/// Обход вершин по возрастанию; порядок соседей отсортирован.
/// Vertices are traversed in ascending order; neighbour order is sorted.
///
/// # Сложность / Complexity
/// O(V + E), итеративно, без рекурсии. / O(V + E), iterative, non-recursive.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
pub fn connected_components(g: &ConstraintGraph) -> Components {
    let (ptr, adj) = adjacency_csr(g);
    let n = g.n;
    let mut labels = vec![u32::MAX; n];
    let mut count = 0usize;
    let mut queue: Vec<u32> = Vec::with_capacity(n);
    for start in 0..n {
        if labels.get(start).copied().unwrap_or(u32::MAX) != u32::MAX {
            continue;
        }
        let label = count as u32;
        count = count.saturating_add(1);
        queue.clear();
        queue.push(start as u32);
        if let Some(slot) = labels.get_mut(start) {
            *slot = label;
        }
        let mut head = 0usize;
        while head < queue.len() {
            let v = queue.get(head).copied().unwrap_or(0) as usize;
            head = head.saturating_add(1);
            let s = ptr.get(v).copied().unwrap_or(0);
            let e = ptr.get(v.saturating_add(1)).copied().unwrap_or(s);
            for &w in adj.get(s..e).unwrap_or(&[]) {
                let wu = w as usize;
                if labels.get(wu).copied().unwrap_or(u32::MAX) != u32::MAX {
                    continue;
                }
                if let Some(slot) = labels.get_mut(wu) {
                    *slot = label;
                }
                queue.push(w);
            }
        }
    }
    Components { labels, count }
}

#[cfg(test)]
mod tests {
    use super::{connected_components, UnionFind};
    use crate::constraint_graph::ConstraintGraph;

    #[test]
    fn union_find_merges_and_compresses() {
        let mut uf = UnionFind::new(5);
        uf.union(0, 1);
        uf.union(2, 3);
        uf.union(1, 3);
        assert_eq!(uf.find(0), uf.find(2));
        assert_ne!(uf.find(0), uf.find(4));
    }

    #[test]
    fn union_find_out_of_range_is_identity() {
        let mut uf = UnionFind::new(2);
        assert_eq!(uf.find(9), 9);
        uf.union(9, 0);
        assert_eq!(uf.find(0), 0);
    }

    #[test]
    fn connected_components_labels_two_clusters() {
        let g = ConstraintGraph {
            n: 5,
            edges: vec![(0, 1, 1), (1, 2, 1), (3, 4, 1)],
        };
        let c = connected_components(&g);
        assert_eq!(c.count, 2);
        assert_eq!(c.labels[0], c.labels[1]);
        assert_eq!(c.labels[1], c.labels[2]);
        assert_eq!(c.labels[3], c.labels[4]);
        assert_ne!(c.labels[0], c.labels[3]);
        assert_eq!(c.labels[0], 0);
        assert_eq!(c.labels[3], 1);
    }

    #[test]
    fn connected_components_of_isolated_vertices() {
        let g = ConstraintGraph {
            n: 3,
            edges: Vec::new(),
        };
        let c = connected_components(&g);
        assert_eq!(c.count, 3);
        assert_eq!(c.labels, vec![0u32, 1, 2]);
    }

    #[test]
    fn connected_components_is_deterministic() {
        let g1 = ConstraintGraph {
            n: 4,
            edges: vec![(0, 1, 1), (2, 3, 1)],
        };
        let g2 = ConstraintGraph {
            n: 4,
            edges: vec![(2, 3, 1), (0, 1, 1)],
        };
        assert_eq!(connected_components(&g1), connected_components(&g2));
    }
}
