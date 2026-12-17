// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/constraint_graph.rs
// Назначение: граф «сущности ↔ ограничения» с весами рёбер (снятые DOF).
// Purpose   : the entities↔constraints graph with edge weights (removed DOF).
//
// Математика: MATH.md §13 (структурный анализ), §14 (слияние кластеров)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

/// Граф сущностей: неориентированные взвешенные рёбра.
/// Вес — число связей (например, DOF, снимаемые ограничением).
/// An entity graph: undirected weighted edges. The weight is the number of
/// relations (e.g. the DOF removed by a constraint).
///
/// # Математика / Math
/// `MATH.md` §14: слияние кластеров по общим сущностям; рёбра несут кратности
/// (3D body-bar).
/// `MATH.md` §14: cluster merging over shared entities; edges carry
/// multiplicities (3D body-bar).
///
/// # Единицы / Units
/// Индексы безразмерные; вес — целое число связей.
/// Indices are dimensionless; the weight is an integer relation count.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ConstraintGraph {
    /// Число вершин. / Number of vertices.
    pub n: usize,
    /// Рёбра `(a, b, weight)`. / The edges `(a, b, weight)`.
    pub edges: Vec<(u32, u32, u16)>,
}

impl ConstraintGraph {
    /// Итератор соседей вершины с весами (рёбра просматриваются линейно).
    /// An iterator over the vertex neighbours with weights (linear edge scan).
    ///
    /// # Сложность / Complexity
    /// O(E) на вызов; для массовых обходов используйте `adjacency_csr`.
    /// O(E) per call; use `adjacency_csr` for bulk traversals.
    pub fn neighbors(&self, v: u32) -> impl Iterator<Item = (u32, u16)> + '_ {
        self.edges.iter().filter_map(move |&(a, b, w)| {
            if a == v {
                Some((b, w))
            } else if b == v {
                Some((a, w))
            } else {
                None
            }
        })
    }
}

/// Симметричная КСР-смежность простого графа (петли и дубликаты убираются,
/// соседи отсортированы). Используется обходами и точками сочленения.
/// Symmetric CSR adjacency of the simple graph (loops and duplicates removed,
/// neighbours sorted). Used by traversals and articulation-point code.
///
/// # Сложность / Complexity
/// O(V + E log E) на построение (стабильная сортировка по полному ключу).
/// Вызывается один раз до обходов, вне горячего цикла.
/// O(V + E log E) to build (stable sort with a total key). Called once before
/// the traversals, outside the hot loop.
pub(crate) fn adjacency_csr(g: &ConstraintGraph) -> (Vec<usize>, Vec<u32>) {
    let n = g.n;
    let mut deg = vec![0usize; n];
    for &(a, b, _w) in &g.edges {
        let au = a as usize;
        let bu = b as usize;
        if au >= n || bu >= n || au == bu {
            continue;
        }
        if let Some(slot) = deg.get_mut(au) {
            *slot = slot.saturating_add(1);
        }
        if let Some(slot) = deg.get_mut(bu) {
            *slot = slot.saturating_add(1);
        }
    }
    let mut ptr = vec![0usize; n.saturating_add(1)];
    for i in 0..n {
        let d = deg.get(i).copied().unwrap_or(0);
        let prev = ptr.get(i).copied().unwrap_or(0);
        if let Some(slot) = ptr.get_mut(i.saturating_add(1)) {
            *slot = prev.saturating_add(d);
        }
    }
    let total = ptr.get(n).copied().unwrap_or(0);
    let mut adj = vec![0u32; total];
    let mut cur = ptr.clone();
    for &(a, b, _w) in &g.edges {
        let au = a as usize;
        let bu = b as usize;
        if au >= n || bu >= n || au == bu {
            continue;
        }
        if let Some(pos) = cur.get_mut(au) {
            if let Some(slot) = adj.get_mut(*pos) {
                *slot = b;
            }
            *pos = pos.saturating_add(1);
        }
        if let Some(pos) = cur.get_mut(bu) {
            if let Some(slot) = adj.get_mut(*pos) {
                *slot = a;
            }
            *pos = pos.saturating_add(1);
        }
    }
    // Сортировка и удаление дубликатов построчно.
    // Per-row sort and deduplication.
    let mut compact: Vec<u32> = Vec::with_capacity(total);
    let mut out_ptr = vec![0usize; n.saturating_add(1)];
    for i in 0..n {
        let s = ptr.get(i).copied().unwrap_or(0);
        let e = ptr.get(i.saturating_add(1)).copied().unwrap_or(s);
        let Some(row) = adj.get(s..e) else { continue };
        let mut tmp = row.to_vec();
        tmp.sort_unstable();
        tmp.dedup();
        compact.extend_from_slice(&tmp);
        if let Some(slot) = out_ptr.get_mut(i.saturating_add(1)) {
            *slot = compact.len();
        }
    }
    (out_ptr, compact)
}

#[cfg(test)]
mod tests {
    use super::{adjacency_csr, ConstraintGraph};

    fn triangle_with_tail() -> ConstraintGraph {
        ConstraintGraph {
            n: 4,
            edges: vec![(0, 1, 1), (1, 2, 1), (2, 0, 1), (2, 3, 2)],
        }
    }

    #[test]
    fn neighbors_lists_both_directions() {
        let g = triangle_with_tail();
        let mut got: Vec<(u32, u16)> = g.neighbors(2).collect();
        got.sort();
        assert_eq!(got, vec![(0u32, 1u16), (1, 1), (3, 2)]);
    }

    #[test]
    fn neighbors_of_isolated_vertex_is_empty() {
        let g = ConstraintGraph {
            n: 3,
            edges: vec![(0, 1, 1)],
        };
        assert_eq!(g.neighbors(2).count(), 0);
    }

    #[test]
    fn adjacency_csr_is_sorted_and_simple() {
        let g = ConstraintGraph {
            n: 3,
            edges: vec![(0, 1, 1), (1, 0, 1), (0, 0, 1), (1, 2, 1)],
        };
        let (ptr, adj) = adjacency_csr(&g);
        assert_eq!(ptr, vec![0usize, 1, 3, 4]);
        assert_eq!(adj, vec![1u32, 0, 2, 1]);
    }

    #[test]
    fn adjacency_csr_of_empty_graph_is_empty() {
        let g = ConstraintGraph::default();
        let (ptr, adj) = adjacency_csr(&g);
        assert_eq!(ptr, vec![0usize]);
        assert!(adj.is_empty());
    }
}
