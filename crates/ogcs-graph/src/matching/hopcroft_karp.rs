// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/matching/hopcroft_karp.rs
// Назначение: максимальное паросочетание в двудольном графе — Хопкрофт–Карп.
// Purpose   : maximum bipartite matching — Hopcroft–Karp.
//
// Математика: MATH.md §13 (максимальное паросочетание: Хопкрофт–Карп, O(E√V)),
//             §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::bipartite::Bipartite;
use ogcs_core::SmallVec;

/// Пометка отсутствия пары. / The "unmatched" marker.
const UNMATCHED: i32 = -1;

/// Максимальное паросочетание: пары «уравнение ↔ переменная».
/// A maximum matching: equation↔variable pairs.
///
/// # Инварианты / Invariants
/// `eq_to_var.len() == n_eq`, `var_to_eq.len() == n_var`; значения — индексы
/// либо `−1`; `size` — число пар; отображения взаимно обратны.
/// `eq_to_var.len() == n_eq`, `var_to_eq.len() == n_var`; entries are indices
/// or `−1`; `size` is the number of pairs; the two maps are mutual inverses.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Matching {
    /// Пара уравнения: индекс переменной или `−1`.
    /// The equation's mate: a variable index or `−1`.
    pub eq_to_var: Vec<i32>,
    /// Пара переменной: индекс уравнения или `−1`.
    /// The variable's mate: an equation index or `−1`.
    pub var_to_eq: Vec<i32>,
    /// Число пар. / Number of pairs.
    pub size: usize,
}

/// Кадр итеративного обхода дополняющего пути.
/// A frame of the iterative augmenting-path traversal.
#[derive(Clone, Copy, Debug)]
struct DfsFrame {
    /// Текущее уравнение. / The current equation.
    u: u32,
    /// Следующий кандидат среди соседей. / The next candidate neighbour.
    next: usize,
    /// Переменная, приведшая в кадр (для корня не используется).
    /// The variable that entered the frame (unused for the root).
    in_var: u32,
}

/// Фаза обхода в ширину: расстояния до свободных переменных.
/// A BFS phase: distances toward free variables.
fn bfs_phase(g: &Bipartite, m: &Matching, dist: &mut [u32], queue: &mut Vec<u32>) -> bool {
    let mut dist_nil = u32::MAX;
    queue.clear();
    for u in 0..g.n_eq {
        let free = m.eq_to_var.get(u).copied().unwrap_or(UNMATCHED) < 0;
        if let Some(slot) = dist.get_mut(u) {
            *slot = if free { 0 } else { u32::MAX };
        }
        if free {
            queue.push(u as u32);
        }
    }
    let mut head = 0usize;
    while head < queue.len() {
        let u = queue.get(head).copied().unwrap_or(0) as usize;
        head = head.saturating_add(1);
        let du = dist.get(u).copied().unwrap_or(u32::MAX);
        if du >= dist_nil {
            continue;
        }
        for &v in g.adj.get(u).map(SmallVec::as_slice).unwrap_or(&[]) {
            let mu = m.var_to_eq.get(v as usize).copied().unwrap_or(UNMATCHED);
            if mu < 0 {
                dist_nil = du.saturating_add(1);
            } else {
                let muu = mu as usize;
                if dist.get(muu).copied().unwrap_or(u32::MAX) == u32::MAX {
                    if let Some(slot) = dist.get_mut(muu) {
                        *slot = du.saturating_add(1);
                    }
                    queue.push(mu as u32);
                }
            }
        }
    }
    dist_nil != u32::MAX
}

/// Итеративный поиск дополняющего пути с явным стеком кадров.
/// An iterative augmenting-path search with an explicit frame stack.
fn augment_dfs(
    g: &Bipartite,
    m: &mut Matching,
    start: u32,
    dist: &mut [u32],
    stack: &mut Vec<DfsFrame>,
) -> bool {
    stack.clear();
    stack.push(DfsFrame {
        u: start,
        next: 0,
        in_var: u32::MAX,
    });
    loop {
        let Some(top) = stack.last().copied() else {
            break;
        };
        let u = top.u as usize;
        let row_len = g.adj.get(u).map(SmallVec::len).unwrap_or(0);
        if top.next < row_len {
            let v = g
                .adj
                .get(u)
                .and_then(|r| r.get(top.next))
                .copied()
                .unwrap_or(0);
            if let Some(fr) = stack.last_mut() {
                fr.next = fr.next.saturating_add(1);
            }
            let mu = m.var_to_eq.get(v as usize).copied().unwrap_or(UNMATCHED);
            if mu < 0 {
                // Свободная переменная: дополняем путь от корня до этого кадра.
                // A free variable: augment the path from the root to this frame.
                let mut var = v;
                for fr in stack.iter().rev() {
                    if let Some(slot) = m.eq_to_var.get_mut(fr.u as usize) {
                        *slot = var as i32;
                    }
                    if let Some(slot) = m.var_to_eq.get_mut(var as usize) {
                        *slot = fr.u as i32;
                    }
                    var = fr.in_var;
                }
                m.size = m.size.saturating_add(1);
                return true;
            }
            let du = dist.get(u).copied().unwrap_or(u32::MAX);
            let dmu = dist.get(mu as usize).copied().unwrap_or(u32::MAX);
            if dmu == du.saturating_add(1) {
                stack.push(DfsFrame {
                    u: mu as u32,
                    next: 0,
                    in_var: v,
                });
            }
        } else {
            // Тупик: исключаем уравнение из текущей фазы.
            // A dead end: exclude the equation from the current phase.
            if let Some(slot) = dist.get_mut(u) {
                *slot = u32::MAX;
            }
            stack.pop();
        }
    }
    false
}

/// Доводит паросочетание до максимального фазами Хопкрофта–Карп.
/// Расширяет текущее паросочетание, поэтому подходит и инкрементальному пути.
/// Brings the matching to maximum via Hopcroft–Karp phases. It extends the
/// current matching, so the incremental path reuses it as well.
///
/// # Математика / Math
/// `MATH.md` §13: Хопкрофт–Карп, `O(E√V)`; каждая фаза находит максимальный
/// набор кратчайших дополняющих путей.
/// `MATH.md` §13: Hopcroft–Karp, `O(E√V)`; each phase finds a maximal set of
/// shortest augmenting paths.
///
/// # Детерминизм / Determinism
/// Обход уравнений и соседей — по возрастанию индексов; списки смежности
/// отсортированы в `Bipartite`.
/// Equations and neighbours are traversed in ascending index order; adjacency
/// lists are sorted inside `Bipartite`.
///
/// # Память / Memory
/// Рабочие буферы выделяются один раз на вызов и переиспользуются между фазами.
/// Work buffers are allocated once per call and reused across phases.
pub(crate) fn augment_phases(g: &Bipartite, m: &mut Matching) {
    if m.eq_to_var.len() != g.n_eq || m.var_to_eq.len() != g.n_var {
        // Консервативная защита от рассогласования размеров.
        // A conservative guard against dimension mismatch.
        *m = Matching {
            eq_to_var: vec![UNMATCHED; g.n_eq],
            var_to_eq: vec![UNMATCHED; g.n_var],
            size: 0,
        };
    }
    let mut dist = vec![0u32; g.n_eq];
    let mut queue: Vec<u32> = Vec::with_capacity(g.n_eq);
    let mut stack: Vec<DfsFrame> = Vec::with_capacity(g.n_eq);
    loop {
        if !bfs_phase(g, m, &mut dist, &mut queue) {
            break;
        }
        let mut any = false;
        for u in 0..g.n_eq {
            let free = m.eq_to_var.get(u).copied().unwrap_or(UNMATCHED) < 0;
            let du = dist.get(u).copied().unwrap_or(u32::MAX);
            if free && du == 0 && augment_dfs(g, m, u as u32, &mut dist, &mut stack) {
                any = true;
            }
        }
        if !any {
            break;
        }
    }
}

/// Максимальное паросочетание двудольного графа.
/// A maximum matching of the bipartite graph.
///
/// # Математика / Math
/// `MATH.md` §13: структурный DOF = `n_var − |matching|`.
/// `MATH.md` §13: the structural DOF is `n_var − |matching|`.
///
/// # Сложность / Complexity
/// O(E√V); итеративно, без рекурсии (явный стек кадров).
/// O(E√V); iterative, non-recursive (an explicit frame stack).
///
/// # Ошибки / Errors
/// Паник нет; пустой граф даёт пустое паросочетание.
/// No panics; an empty graph yields an empty matching.
pub fn hopcroft_karp(g: &Bipartite) -> Matching {
    let mut m = Matching {
        eq_to_var: vec![UNMATCHED; g.n_eq],
        var_to_eq: vec![UNMATCHED; g.n_var],
        size: 0,
    };
    augment_phases(g, &mut m);
    m
}

#[cfg(test)]
mod tests {
    use super::hopcroft_karp;
    use crate::bipartite::Bipartite;
    use crate::matching::hopcroft_karp::Matching;
    use proptest::prelude::*;

    /// Проверка корректности паросочетания. / Validates a matching.
    fn is_valid(g: &Bipartite, m: &Matching) -> bool {
        let mut pairs = 0usize;
        for e in 0..g.n_eq {
            let v = m.eq_to_var.get(e).copied().unwrap_or(-1);
            if v < 0 {
                continue;
            }
            let vu = v as usize;
            if vu >= g.n_var {
                return false;
            }
            if m.var_to_eq.get(vu).copied().unwrap_or(-1) != e as i32 {
                return false;
            }
            if !g
                .adj
                .get(e)
                .map(|r| r.contains(&(vu as u32)))
                .unwrap_or(false)
            {
                return false;
            }
            pairs += 1;
        }
        pairs == m.size
    }

    /// Наивный максимум по маскам переменных (полный перебор, без рекурсии).
    /// A naive maximum via variable masks (brute force, non-recursive).
    fn brute_max(g: &Bipartite) -> usize {
        if g.n_var > 20 {
            return 0;
        }
        let total = 1usize << g.n_var;
        let mut cur = vec![false; total];
        cur[0] = true;
        for e in 0..g.n_eq {
            let mut nxt = cur.clone();
            for mask in 0..total {
                if !cur.get(mask).copied().unwrap_or(false) {
                    continue;
                }
                for &v in g.adj.get(e).map(|r| r.as_slice()).unwrap_or(&[]) {
                    let bit = 1usize << v;
                    if mask & bit == 0 {
                        if let Some(slot) = nxt.get_mut(mask | bit) {
                            *slot = true;
                        }
                    }
                }
            }
            cur = nxt;
        }
        let mut best = 0usize;
        for (mask, &ok) in cur.iter().enumerate() {
            if ok {
                let ones = mask.count_ones() as usize;
                if ones > best {
                    best = ones;
                }
            }
        }
        best
    }

    #[test]
    fn hopcroft_karp_finds_perfect_matching() {
        let g = Bipartite::from_edges(3, 3, &[(0, 0), (1, 1), (2, 2)]);
        let m = hopcroft_karp(&g);
        assert_eq!(m.size, 3);
        assert!(is_valid(&g, &m));
    }

    #[test]
    fn hopcroft_karp_of_empty_graph_is_empty() {
        let g = Bipartite::from_edges(0, 0, &[]);
        let m = hopcroft_karp(&g);
        assert_eq!(m.size, 0);
    }

    #[test]
    fn hopcroft_karp_of_star_matches_one_edge() {
        // Одна переменная на три уравнения.
        // One variable shared by three equations.
        let g = Bipartite::from_edges(3, 1, &[(0, 0), (1, 0), (2, 0)]);
        let m = hopcroft_karp(&g);
        assert_eq!(m.size, 1);
        assert!(is_valid(&g, &m));
    }

    #[test]
    fn hopcroft_karp_augments_through_reassignment() {
        // e0–v0, e1–v0, e1–v1: требуется переназначение.
        // e0–v0, e1–v0, e1–v1: a reassignment is required.
        let g = Bipartite::from_edges(2, 2, &[(0, 0), (1, 0), (1, 1)]);
        let m = hopcroft_karp(&g);
        assert_eq!(m.size, 2);
        assert!(is_valid(&g, &m));
    }

    #[test]
    fn hopcroft_karp_is_deterministic() {
        let g = Bipartite::from_edges(4, 4, &[(0, 0), (0, 1), (1, 1), (2, 1), (2, 2), (3, 3)]);
        assert_eq!(hopcroft_karp(&g), hopcroft_karp(&g));
    }

    proptest! {
        #[test]
        fn hopcroft_karp_matches_brute_force(
            edges in proptest::collection::vec((0u32..4, 0u32..4), 0..14),
        ) {
            let g = Bipartite::from_edges(4, 4, &edges);
            let m = hopcroft_karp(&g);
            prop_assert!(is_valid(&g, &m));
            prop_assert_eq!(m.size, brute_max(&g));
        }
    }
}
