// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/scc.rs
// Назначение: сильные компоненты связности — итеративный алгоритм Тарьяна.
// Purpose   : strongly connected components — an iterative Tarjan algorithm.
//
// Математика: MATH.md §13 (SCC: Тарьян итеративный; компоненты: union-find)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::SmallVec;

/// Пометка непосещённой вершины. / The unvisited-vertex marker.
const UNVISITED: u32 = u32::MAX;

/// Ориентированный граф: списки исходящих соседей.
/// Тип не определён контрактом явно — минимальное работоспособное определение.
/// A directed graph: outgoing-neighbour lists. The type is not defined by the
/// contract explicitly — a minimal workable definition.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DiGraph {
    /// Число вершин. / Number of vertices.
    pub n: usize,
    /// Исходящие соседи каждой вершины. / Outgoing neighbours of each vertex.
    pub adj: Vec<SmallVec<u32, 4>>,
}

/// Сильные компоненты связности. / Strongly connected components.
///
/// # Инварианты / Invariants
/// `labels.len() == n`; номера компонент назначаются в порядке обнаружения
/// Тарьяном (детерминированно при фиксированном обходе).
/// `labels.len() == n`; component numbers are assigned in Tarjan discovery
/// order (deterministic for a fixed traversal).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Scc {
    /// Метка компоненты для каждой вершины. / The component label of each vertex.
    pub labels: Vec<u32>,
    /// Число компонент. / Number of components.
    pub count: usize,
}

/// Итеративный алгоритм Тарьяна для сильных компонент связности.
/// The iterative Tarjan algorithm for strongly connected components.
///
/// # Математика / Math
/// `MATH.md` §13: SCC — Тарьян итеративный; сложность `O(V + E)` (`MATH.md` §19).
/// `MATH.md` §13: SCC by iterative Tarjan; complexity `O(V + E)` (`MATH.md` §19).
///
/// # Детерминизм / Determinism
/// Стартовые вершины и соседи обходятся по возрастанию индексов.
/// Start vertices and neighbours are traversed in ascending index order.
///
/// # Сложность / Complexity
/// O(V + E); итеративно, без рекурсии (явный стек кадров).
/// O(V + E); iterative, non-recursive (an explicit frame stack).
///
/// # Ошибки / Errors
/// Паник нет; рёбра к несуществующим вершинам пропускаются.
/// No panics; edges to nonexistent vertices are skipped.
pub fn tarjan_iterative(g: &DiGraph) -> Scc {
    let n = g.n;
    let mut index = vec![UNVISITED; n];
    let mut low = vec![0u32; n];
    let mut on_stack = vec![false; n];
    let mut st: Vec<u32> = Vec::with_capacity(n);
    let mut frames: Vec<(u32, usize)> = Vec::with_capacity(n);
    let mut labels = vec![UNVISITED; n];
    let mut count = 0u32;
    let mut time = 0u32;

    for v0 in 0..n {
        if index.get(v0).copied().unwrap_or(0) != UNVISITED {
            continue;
        }
        if let Some(slot) = index.get_mut(v0) {
            *slot = time;
        }
        if let Some(slot) = low.get_mut(v0) {
            *slot = time;
        }
        time = time.saturating_add(1);
        st.push(v0 as u32);
        if let Some(slot) = on_stack.get_mut(v0) {
            *slot = true;
        }
        frames.clear();
        frames.push((v0 as u32, 0));

        while let Some(fr) = frames.last_mut() {
            let v = fr.0 as usize;
            let deg = g.adj.get(v).map(SmallVec::len).unwrap_or(0);
            if fr.1 < deg {
                let w = g.adj.get(v).and_then(|l| l.get(fr.1)).copied().unwrap_or(0) as usize;
                fr.1 = fr.1.saturating_add(1);
                if w >= n {
                    continue;
                }
                if index.get(w).copied().unwrap_or(0) == UNVISITED {
                    if let Some(slot) = index.get_mut(w) {
                        *slot = time;
                    }
                    if let Some(slot) = low.get_mut(w) {
                        *slot = time;
                    }
                    time = time.saturating_add(1);
                    st.push(w as u32);
                    if let Some(slot) = on_stack.get_mut(w) {
                        *slot = true;
                    }
                    frames.push((w as u32, 0));
                } else if on_stack.get(w).copied().unwrap_or(false) {
                    let iw = index.get(w).copied().unwrap_or(UNVISITED);
                    if iw < low.get(v).copied().unwrap_or(UNVISITED) {
                        if let Some(slot) = low.get_mut(v) {
                            *slot = iw;
                        }
                    }
                }
            } else {
                let lv = low.get(v).copied().unwrap_or(0);
                let iv = index.get(v).copied().unwrap_or(0);
                frames.pop();
                if let Some(&(p, _)) = frames.last() {
                    let pu = p as usize;
                    if lv < low.get(pu).copied().unwrap_or(UNVISITED) {
                        if let Some(slot) = low.get_mut(pu) {
                            *slot = lv;
                        }
                    }
                }
                if lv == iv {
                    // Корень компоненты: снимаем вершины со стека.
                    // A component root: pop its vertices from the stack.
                    loop {
                        let Some(w) = st.pop() else { break };
                        let wu = w as usize;
                        if let Some(slot) = on_stack.get_mut(wu) {
                            *slot = false;
                        }
                        if let Some(slot) = labels.get_mut(wu) {
                            *slot = count;
                        }
                        if wu == v {
                            break;
                        }
                    }
                    count = count.saturating_add(1);
                }
            }
        }
    }

    Scc {
        labels,
        count: count as usize,
    }
}

#[cfg(test)]
mod tests {
    use super::{tarjan_iterative, DiGraph, Scc};

    fn cycle3() -> DiGraph {
        DiGraph {
            n: 3,
            adj: vec![
                [1u32].iter().copied().collect(),
                [2u32].iter().copied().collect(),
                [0u32].iter().copied().collect(),
            ],
        }
    }

    #[test]
    fn tarjan_of_cycle_gives_one_component() {
        let scc = tarjan_iterative(&cycle3());
        assert_eq!(scc.count, 1);
        assert_eq!(scc.labels, vec![0u32, 0, 0]);
    }

    #[test]
    fn tarjan_of_chain_gives_singleton_components() {
        let g = DiGraph {
            n: 4,
            adj: vec![
                [1u32].iter().copied().collect(),
                [2u32].iter().copied().collect(),
                [3u32].iter().copied().collect(),
                [].iter().copied().collect(),
            ],
        };
        let scc = tarjan_iterative(&g);
        assert_eq!(scc.count, 4);
        // Компоненты нумеруются в порядке снятия со стека (завершения), а не по вершинам.
        // Components are numbered in stack-pop (completion) order, not by vertex index.
        assert_eq!(scc.labels, vec![3u32, 2, 1, 0]);
    }

    #[test]
    fn tarjan_is_deterministic() {
        let g = cycle3();
        let Scc {
            labels: a,
            count: ca,
        } = tarjan_iterative(&g);
        let Scc {
            labels: b,
            count: cb,
        } = tarjan_iterative(&g);
        assert_eq!(a, b);
        assert_eq!(ca, cb);
    }

    #[test]
    fn tarjan_ignores_edges_out_of_range() {
        let g = DiGraph {
            n: 2,
            adj: vec![
                [1u32, 9u32].iter().copied().collect(),
                [].iter().copied().collect(),
            ],
        };
        let scc = tarjan_iterative(&g);
        assert_eq!(scc.count, 2);
    }

    #[test]
    #[ignore]
    // Запуск: `cargo test -p ogcs-graph -- --ignored tarjan_long_chain`.
    // Run: `cargo test -p ogcs-graph -- --ignored tarjan_long_chain`.
    fn tarjan_handles_100k_chain_without_recursion() {
        let n = 100_000usize;
        let mut adj: Vec<ogcs_core::SmallVec<u32, 4>> = Vec::with_capacity(n);
        for i in 0..n {
            let mut row = ogcs_core::SmallVec::new();
            if i + 1 < n {
                row.push((i + 1) as u32);
            }
            adj.push(row);
        }
        let g = DiGraph { n, adj };
        let scc = tarjan_iterative(&g);
        assert_eq!(scc.count, n);
    }
}
