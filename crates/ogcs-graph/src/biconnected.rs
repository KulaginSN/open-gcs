// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/biconnected.rs
// Назначение: точки сочленения и двусвязные блоки — итеративный DFS со стеком рёбер.
// Purpose   : articulation points and biconnected blocks — an iterative DFS with
//             an edge stack.
//
// Математика: MATH.md §13 (точки сочленения: итеративный DFS), §14 (слияние кластеров)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::constraint_graph::{adjacency_csr, ConstraintGraph};

/// Пометка непосещённой вершины. / The unvisited-vertex marker.
const UNVISITED: u32 = u32::MAX;

/// Двусвязный блок как множество рёбер.
/// Тип не определён контрактом явно — минимальное работоспособное определение.
/// A biconnected block as a set of edges. The type is not defined by the
/// contract explicitly — a minimal workable definition.
///
/// # Единицы / Units
/// Индексы вершин безразмерные. / Vertex indices are dimensionless.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BiconnectedBlock {
    /// Рёбра блока `(a, b)` в порядке обхода.
    /// The block edges `(a, b)` in traversal order.
    pub edges: Vec<(u32, u32)>,
}

/// Кадр итеративного DFS. / An iterative-DFS frame.
#[derive(Clone, Copy, Debug)]
struct DfsFrame {
    /// Вершина. / The vertex.
    v: u32,
    /// Следующий индекс в списке смежности. / The next adjacency-list position.
    next: usize,
}

/// Общий итеративный DFS: номера, низкие ссылки, точки сочленения и блоки.
/// A shared iterative DFS: discovery numbers, low links, articulation points
/// and blocks.
fn biconn_dfs(ptr: &[usize], adj: &[u32], n: usize) -> (Vec<bool>, Vec<BiconnectedBlock>) {
    let mut art = vec![false; n];
    let mut blocks: Vec<BiconnectedBlock> = Vec::new();
    let mut dfn = vec![UNVISITED; n];
    let mut low = vec![0u32; n];
    let mut time = 0u32;
    let mut frames: Vec<DfsFrame> = Vec::new();
    let mut edge_stack: Vec<(u32, u32)> = Vec::new();

    for root in 0..n {
        if dfn.get(root).copied().unwrap_or(0) != UNVISITED {
            continue;
        }
        if let Some(slot) = dfn.get_mut(root) {
            *slot = time;
        }
        if let Some(slot) = low.get_mut(root) {
            *slot = time;
        }
        time = time.saturating_add(1);
        let mut root_children = 0usize;
        frames.clear();
        frames.push(DfsFrame {
            v: root as u32,
            next: ptr.get(root).copied().unwrap_or(0),
        });

        while let Some(top_idx) = frames.len().checked_sub(1) {
            let (v, next) = match frames.get(top_idx) {
                Some(f) => (f.v, f.next),
                None => break,
            };
            let vu = v as usize;
            let parent = if top_idx >= 1 {
                frames
                    .get(top_idx.saturating_sub(1))
                    .map(|f| f.v)
                    .unwrap_or(UNVISITED)
            } else {
                UNVISITED
            };
            let row_end = ptr.get(vu.saturating_add(1)).copied().unwrap_or(next);
            if next < row_end {
                let w = adj.get(next).copied().unwrap_or(0);
                if let Some(fr) = frames.get_mut(top_idx) {
                    fr.next = fr.next.saturating_add(1);
                }
                let wu = w as usize;
                if wu >= n || w == parent {
                    continue;
                }
                if dfn.get(wu).copied().unwrap_or(0) == UNVISITED {
                    if top_idx == 0 {
                        root_children = root_children.saturating_add(1);
                    }
                    edge_stack.push((v, w));
                    if let Some(slot) = dfn.get_mut(wu) {
                        *slot = time;
                    }
                    if let Some(slot) = low.get_mut(wu) {
                        *slot = time;
                    }
                    time = time.saturating_add(1);
                    frames.push(DfsFrame {
                        v: w,
                        next: ptr.get(wu).copied().unwrap_or(0),
                    });
                } else if dfn.get(wu).copied().unwrap_or(0) < dfn.get(vu).copied().unwrap_or(0) {
                    // Обратное ребро к предку. / A back edge to an ancestor.
                    edge_stack.push((v, w));
                    let dw = dfn.get(wu).copied().unwrap_or(0);
                    if dw < low.get(vu).copied().unwrap_or(0) {
                        if let Some(slot) = low.get_mut(vu) {
                            *slot = dw;
                        }
                    }
                }
            } else {
                let lv = low.get(vu).copied().unwrap_or(0);
                frames.pop();
                if let Some(pf) = frames.last() {
                    let pu = pf.v as usize;
                    if lv < low.get(pu).copied().unwrap_or(UNVISITED) {
                        if let Some(slot) = low.get_mut(pu) {
                            *slot = lv;
                        }
                    }
                    let dp = dfn.get(pu).copied().unwrap_or(0);
                    if lv >= dp {
                        // Родитель — точка сочленения, кроме корня; корень
                        // проверяется числом детей. Завершается блок.
                        // The parent is an articulation point unless it is the
                        // root; the root is checked by its child count. A block ends.
                        if frames.len() > 1 {
                            if let Some(slot) = art.get_mut(pu) {
                                *slot = true;
                            }
                        }
                        let mut edges: Vec<(u32, u32)> = Vec::new();
                        loop {
                            let Some(e) = edge_stack.pop() else { break };
                            edges.push(e);
                            if e.0 == pf.v && e.1 == v {
                                break;
                            }
                        }
                        edges.reverse();
                        if !edges.is_empty() {
                            blocks.push(BiconnectedBlock { edges });
                        }
                    }
                }
            }
        }
        if root_children >= 2 {
            if let Some(slot) = art.get_mut(root) {
                *slot = true;
            }
        }
    }
    (art, blocks)
}

/// Точки сочленения графа, по возрастанию индекса.
/// The articulation points of the graph, in ascending index order.
///
/// # Математика / Math
/// `MATH.md` §13: точки сочленения — итеративный DFS с низкими ссылками.
/// `MATH.md` §13: articulation points via an iterative DFS with low links.
///
/// # Сложность / Complexity
/// O(V + E); итеративно, без рекурсии. / O(V + E); iterative, non-recursive.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
pub fn articulation_points(g: &ConstraintGraph) -> Vec<u32> {
    let (ptr, adj) = adjacency_csr(g);
    let (art, _blocks) = biconn_dfs(&ptr, &adj, g.n);
    let mut out: Vec<u32> = Vec::new();
    for (i, &a) in art.iter().enumerate() {
        if a {
            out.push(i as u32);
        }
    }
    out
}

/// Двусвязные блоки графа (множества рёбер) в порядке обхода.
/// The biconnected blocks of the graph (edge sets) in traversal order.
///
/// # Математика / Math
/// `MATH.md` §13: блоки выделяются стеком рёбер при условии `low[w] ≥ dfn[v]`.
/// `MATH.md` §13: blocks are cut from the edge stack when `low[w] ≥ dfn[v]`.
///
/// # Сложность / Complexity
/// O(V + E); итеративно, без рекурсии. / O(V + E); iterative, non-recursive.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
pub fn biconnected_blocks(g: &ConstraintGraph) -> Vec<BiconnectedBlock> {
    let (ptr, adj) = adjacency_csr(g);
    let (_art, blocks) = biconn_dfs(&ptr, &adj, g.n);
    blocks
}

#[cfg(test)]
mod tests {
    use super::{articulation_points, biconnected_blocks};
    use crate::constraint_graph::ConstraintGraph;

    fn two_triangles_sharing_vertex() -> ConstraintGraph {
        ConstraintGraph {
            n: 5,
            edges: vec![
                (0, 1, 1),
                (1, 2, 1),
                (2, 0, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 2, 1),
            ],
        }
    }

    #[test]
    fn articulation_points_of_two_triangles() {
        let got = articulation_points(&two_triangles_sharing_vertex());
        assert_eq!(got, vec![2u32]);
    }

    #[test]
    fn articulation_points_of_path_graph() {
        let g = ConstraintGraph {
            n: 3,
            edges: vec![(0, 1, 1), (1, 2, 1)],
        };
        assert_eq!(articulation_points(&g), vec![1u32]);
    }

    #[test]
    fn articulation_points_of_cycle_is_empty() {
        let g = ConstraintGraph {
            n: 3,
            edges: vec![(0, 1, 1), (1, 2, 1), (2, 0, 1)],
        };
        assert!(articulation_points(&g).is_empty());
    }

    #[test]
    fn biconnected_blocks_of_two_triangles() {
        let blocks = biconnected_blocks(&two_triangles_sharing_vertex());
        assert_eq!(blocks.len(), 2);
        for b in &blocks {
            assert_eq!(b.edges.len(), 3);
        }
    }

    #[test]
    fn biconnected_blocks_of_path_are_single_edges() {
        let g = ConstraintGraph {
            n: 3,
            edges: vec![(0, 1, 1), (1, 2, 1)],
        };
        let blocks = biconnected_blocks(&g);
        assert_eq!(blocks.len(), 2);
        assert_eq!(blocks[0].edges.len(), 1);
        assert_eq!(blocks[1].edges.len(), 1);
    }

    #[test]
    fn biconnected_blocks_of_isolated_vertices_is_empty() {
        let g = ConstraintGraph {
            n: 4,
            edges: Vec::new(),
        };
        assert!(biconnected_blocks(&g).is_empty());
        assert!(articulation_points(&g).is_empty());
    }

    #[test]
    fn biconnected_blocks_cover_every_edge_once() {
        let g = two_triangles_sharing_vertex();
        let blocks = biconnected_blocks(&g);
        let mut total = 0usize;
        for b in &blocks {
            total += b.edges.len();
        }
        assert_eq!(total, g.edges.len());
    }
}
