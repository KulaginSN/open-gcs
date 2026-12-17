// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/hypergraph.rs
// Назначение: гиперграф для ограничений арности больше двух.
// Purpose   : a hypergraph for constraints of arity greater than two.
//
// Математика: MATH.md §13 (структурный анализ; ограничения арности > 2)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::SmallVec;

/// Гиперребро: множество вершин и вес (число связей).
/// A hyperedge: a set of vertices and a weight (the relation count).
///
/// # Математика / Math
/// `MATH.md` §13: ограничения арности больше двух представляются гиперрёбрами.
/// `MATH.md` §13: constraints of arity greater than two are represented by
/// hyperedges.
///
/// # Единицы / Units
/// Индексы безразмерные; вес — целое число связей.
/// Indices are dimensionless; the weight is an integer relation count.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HyperEdge {
    /// Вершины гиперребра. / The vertices of the hyperedge.
    pub nodes: SmallVec<u32, 8>,
    /// Вес (число связей). / The weight (relation count).
    pub weight: u16,
}

/// Гиперграф. / A hypergraph.
///
/// # Детерминизм / Determinism
/// Порядок гиперрёбер сохраняется как заданный; обход вершин внутри ребра —
/// в порядке добавления.
/// The hyperedge order is preserved as given; vertices inside an edge are
/// traversed in insertion order.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HyperGraph {
    /// Гиперрёбра. / The hyperedges.
    pub edges: Vec<HyperEdge>,
}

#[cfg(test)]
mod tests {
    use super::{HyperEdge, HyperGraph};

    #[test]
    fn hyperedge_stores_nodes_and_weight() {
        let mut e = HyperEdge::default();
        e.nodes.push(0);
        e.nodes.push(1);
        e.nodes.push(2);
        e.weight = 3;
        assert_eq!(e.nodes.len(), 3);
        assert_eq!(e.weight, 3);
    }

    #[test]
    fn hypergraph_stores_edges_in_order() {
        let mut g = HyperGraph::default();
        let mut e1 = HyperEdge::default();
        e1.nodes.push(0);
        e1.weight = 1;
        let mut e2 = HyperEdge::default();
        e2.nodes.push(1);
        e2.weight = 2;
        g.edges.push(e1);
        g.edges.push(e2);
        assert_eq!(g.edges.len(), 2);
        assert_eq!(g.edges[0].weight, 1);
        assert_eq!(g.edges[1].weight, 2);
    }
}
