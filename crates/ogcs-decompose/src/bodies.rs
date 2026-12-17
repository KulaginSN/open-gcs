// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/bodies.rs
// Назначение: граф тел сборки: тела — узлы с 6 DOF, сопряжения — рёбра.
// Purpose   : assembly body graph: bodies are 6-DOF nodes, mates are edges.
//
// Математика: MATH.md §14 (Tay–Whiteley), §2 (Body: 0 собственных DOF), §17 (подвижность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{BodyId, ConstraintId, DetMap};
use ogcs_model::Assembly;

/// Граф тел: узлы и рёбра-сопряжения. / Body graph: nodes and mate edges.
///
/// # Математика / Math
/// `MATH.md` §14: тело = 6 DOF, сопряжение даёт `k` связей (штанга кратности `k`).
/// `MATH.md` §14: a body = 6 DOF, a mate gives `k` constraints (bar of multiplicity `k`).
///
/// # Единицы / Units
/// Безразмерные идентификаторы. / Dimensionless identifiers.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BodyGraph {
    /// Тела в порядке предъявления сборкой. / Bodies in assembly order.
    pub nodes: Vec<BodyId>,
    /// Рёбра (тело A, тело B, ограничение). / Edges (body A, body B, constraint).
    pub edges: Vec<(BodyId, BodyId, ConstraintId)>,
}

/// Построить граф тел сборки. / Build the assembly body graph.
///
/// # Математика / Math
/// `MATH.md` §14: мультиграф для (6,6)-игры; петли (тело само с собой) отбрасываются.
/// `MATH.md` §14: a multigraph for the (6,6) game; self-loops are discarded.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: сопряжения с неизвестными телами пропускаются.
/// Returns no errors: mates with unknown bodies are skipped.
///
/// # Сложность / Complexity
/// O(B + M log M), сортировка стабильная. / O(B + M log M), stable sorting.
pub fn body_graph(a: &Assembly) -> BodyGraph {
    let mut nodes: Vec<BodyId> = Vec::new();
    let mut index: DetMap<BodyId, u32> = DetMap::new();
    for b in a.body_ids() {
        if !index.contains_key(&b) {
            index.insert(b, nodes.len() as u32);
            nodes.push(b);
        }
    }
    let mut edges: Vec<(BodyId, BodyId, ConstraintId)> = Vec::new();
    for (x, y, cid) in a.mates() {
        if x == y {
            continue;
        }
        let ix = match index.get(&x) {
            Some(&i) => i,
            None => continue,
        };
        let iy = match index.get(&y) {
            Some(&i) => i,
            None => continue,
        };
        let (lo, hi) = if ix <= iy { (x, y) } else { (y, x) };
        edges.push((lo, hi, cid));
    }
    edges.sort_by(|p, q| {
        let kp = (
            index.get(&p.0).copied().unwrap_or(u32::MAX),
            index.get(&p.1).copied().unwrap_or(u32::MAX),
        );
        let kq = (
            index.get(&q.0).copied().unwrap_or(u32::MAX),
            index.get(&q.1).copied().unwrap_or(u32::MAX),
        );
        kp.cmp(&kq)
    });
    BodyGraph { nodes, edges }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_graph_has_no_nodes_or_edges() {
        let g = BodyGraph {
            nodes: Vec::new(),
            edges: Vec::new(),
        };
        assert!(g.nodes.is_empty());
        assert!(g.edges.is_empty());
        assert_eq!(g.clone(), g);
    }
}
