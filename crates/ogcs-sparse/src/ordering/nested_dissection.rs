// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/ordering/nested_dissection.rs
// Назначение: вложенное рассечение итеративными сепараторами уровней без рекурсии.
// Purpose   : nested dissection with iterative level separators, without recursion.
//
// Математика: MATH.md §10 (nested dissection: сепараторы, для очень больших блоков),
//             §19 (сложность), §20 (DENSE_LIMIT — порог плотного листа)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::ordering::amd::{symmetric_graph, Perm};
use crate::pattern::Pattern;

pub use crate::ordering::amd::Perm as DissectionPerm;

/// Порог листа: `DENSE_LIMIT` (`MATH.md` §20) — ниже него порядок по индексу.
/// Leaf threshold: `DENSE_LIMIT` (`MATH.md` §20) — below it, index order is used.
const ND_LEAF_SIZE: usize = 64;

/// Задача явного стека: разбить множество или выдать его в порядок.
/// Explicit-stack task: split a set or emit it into the order.
enum Task {
    /// Разбить множество сепаратором. / Split the set by a separator.
    Split(Vec<u32>),
    /// Выдать множество в итоговый порядок. / Emit the set into the final order.
    Emit(Vec<u32>),
}

/// BFS по уровням внутри множества; возвращает границы уровней, порядок в `queue`.
/// Level BFS inside the set; returns level bounds, the order is in `queue`.
fn bfs_levels(
    adj: &[Vec<u32>],
    root: u32,
    in_set: &[bool],
    seen: &mut [bool],
    queue: &mut Vec<u32>,
) -> Vec<usize> {
    queue.clear();
    queue.push(root);
    if let Some(f) = seen.get_mut(root as usize) {
        *f = true;
    }
    let mut bounds = vec![0usize];
    let mut head = 0usize;
    let mut level_end = queue.len();
    while head < level_end {
        while head < level_end {
            let v = queue.get(head).copied().unwrap_or(0);
            head = head.saturating_add(1);
            for &u in adj.get(v as usize).map(Vec::as_slice).unwrap_or(&[]) {
                if !in_set.get(u as usize).copied().unwrap_or(false) {
                    continue;
                }
                if seen.get(u as usize).copied().unwrap_or(true) {
                    continue;
                }
                if let Some(f) = seen.get_mut(u as usize) {
                    *f = true;
                }
                queue.push(u);
            }
        }
        // Граница уровня — число обработанных вершин (не длина очереди,
        // в которую уже добавлен следующий уровень).
        // The level bound is the number of processed vertices (not the queue
        // length, which already includes the next level).
        bounds.push(head);
        level_end = queue.len();
    }
    bounds
}

/// Сепаратор: средний уровень BFS от вершины минимальной степени.
/// Separator: the middle BFS level from a minimum-degree vertex.
fn separator(
    adj: &[Vec<u32>],
    set: &[u32],
    in_set: &[bool],
    seen: &mut [bool],
    queue: &mut Vec<u32>,
) -> Vec<u32> {
    let mut root = u32::MAX;
    let mut best = usize::MAX;
    for &v in set {
        let mut d = 0usize;
        for &u in adj.get(v as usize).map(Vec::as_slice).unwrap_or(&[]) {
            if in_set.get(u as usize).copied().unwrap_or(false) {
                d = d.saturating_add(1);
            }
        }
        if d < best {
            best = d;
            root = v;
        }
    }
    if root == u32::MAX {
        return Vec::new();
    }
    let bounds = bfs_levels(adj, root, in_set, seen, queue);
    let levels = bounds.len().saturating_sub(1);
    let mid = levels.saturating_sub(1) / 2;
    let s = bounds.get(mid).copied().unwrap_or(0);
    let e = bounds
        .get(mid.saturating_add(1))
        .copied()
        .unwrap_or(queue.len());
    let sep = queue.get(s..e).unwrap_or(&[]).to_vec();
    for &v in queue.iter() {
        if let Some(f) = seen.get_mut(v as usize) {
            *f = false;
        }
    }
    sep
}

/// Компоненты связности остатка (после удаления сепаратора), по возрастанию.
/// Connectivity components of the remainder (separator removed), ascending.
fn components(
    adj: &[Vec<u32>],
    set: &[u32],
    in_set: &[bool],
    seen: &mut [bool],
    queue: &mut Vec<u32>,
) -> Vec<Vec<u32>> {
    let mut parts: Vec<Vec<u32>> = Vec::new();
    for &start in set {
        if !in_set.get(start as usize).copied().unwrap_or(false) {
            continue;
        }
        if seen.get(start as usize).copied().unwrap_or(true) {
            continue;
        }
        queue.clear();
        queue.push(start);
        if let Some(f) = seen.get_mut(start as usize) {
            *f = true;
        }
        let mut head = 0usize;
        while head < queue.len() {
            let v = queue.get(head).copied().unwrap_or(0);
            head = head.saturating_add(1);
            for &u in adj.get(v as usize).map(Vec::as_slice).unwrap_or(&[]) {
                if !in_set.get(u as usize).copied().unwrap_or(false) {
                    continue;
                }
                if seen.get(u as usize).copied().unwrap_or(true) {
                    continue;
                }
                if let Some(f) = seen.get_mut(u as usize) {
                    *f = true;
                }
                queue.push(u);
            }
        }
        let mut part = queue.clone();
        part.sort();
        parts.push(part);
    }
    for &v in set {
        if let Some(f) = seen.get_mut(v as usize) {
            *f = false;
        }
    }
    parts
}

/// Вложенное рассечение: сепараторы уровней, порядок «части → сепаратор».
/// Nested dissection: level separators, the order is "parts → separator".
///
/// # Математика / Math
/// `MATH.md` §10: nested dissection для очень больших блоков. Множество делится
/// средним уровнем BFS, части упорядочиваются первыми, сепаратор — последним.
/// `MATH.md` §10: nested dissection for very large blocks. A set is split by the
/// middle BFS level, the parts are ordered first and the separator last.
///
/// # Итеративность / Iterativity
/// Рекурсия запрещена (A9): используется явный стек задач `Split`/`Emit`.
/// Recursion is forbidden (A9): an explicit `Split`/`Emit` task stack is used.
///
/// # Детерминизм / Determinism
/// Множества отсортированы по возрастанию, тай-брейк по индексу.
/// Sets are sorted ascending, ties break by index.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Сложность / Complexity
/// O(n·(V+E)) в худшем случае (консервативно); размер подзадач строго убывает,
/// что гарантирует завершение.
/// O(n·(V+E)) in the worst case (conservative); subproblem sizes strictly
/// decrease, which guarantees termination.
///
/// # Вырождения / Degeneracies
/// Пустой паттерн → пустая перестановка; пустой сепаратор → лист по индексу.
/// An empty pattern yields an empty permutation; an empty separator falls back
/// to an index-ordered leaf.
pub fn nested_dissection(p: &Pattern) -> Perm {
    let adj = symmetric_graph(p);
    let n = adj.len();
    if n == 0 {
        return Perm::identity(0);
    }
    let mut all: Vec<u32> = Vec::with_capacity(n);
    for i in 0..n {
        all.push(u32::try_from(i).unwrap_or(u32::MAX));
    }
    let mut order: Vec<u32> = Vec::with_capacity(n);
    let mut stack: Vec<Task> = Vec::with_capacity(n);
    stack.push(Task::Split(all));
    let mut in_set = vec![false; n];
    let mut seen = vec![false; n];
    let mut queue: Vec<u32> = Vec::with_capacity(n);

    while let Some(task) = stack.pop() {
        match task {
            Task::Emit(set) => order.extend_from_slice(&set),
            Task::Split(set) => {
                if set.len() <= ND_LEAF_SIZE {
                    let mut leaf = set;
                    leaf.sort();
                    stack.push(Task::Emit(leaf));
                    continue;
                }
                for &v in &set {
                    if let Some(f) = in_set.get_mut(v as usize) {
                        *f = true;
                    }
                }
                let sep = separator(&adj, &set, &in_set, &mut seen, &mut queue);
                if sep.is_empty() {
                    for &v in &set {
                        if let Some(f) = in_set.get_mut(v as usize) {
                            *f = false;
                        }
                    }
                    let mut leaf = set;
                    leaf.sort();
                    stack.push(Task::Emit(leaf));
                    continue;
                }
                for &v in &sep {
                    if let Some(f) = in_set.get_mut(v as usize) {
                        *f = false;
                    }
                }
                let parts = components(&adj, &set, &in_set, &mut seen, &mut queue);
                for &v in &set {
                    if let Some(f) = in_set.get_mut(v as usize) {
                        *f = false;
                    }
                }
                // Сепаратор выдаётся последним: кладём в стек первым.
                // The separator is emitted last: push it first.
                stack.push(Task::Emit(sep));
                for part in parts.into_iter().rev() {
                    stack.push(Task::Split(part));
                }
            }
        }
    }
    Perm::new(order)
}

#[cfg(test)]
mod tests {
    use super::nested_dissection;
    use crate::ordering::amd::Perm;
    use crate::pattern::Pattern;
    use crate::triplet::Coo;

    fn path_pattern(n: usize) -> Pattern {
        let mut coo = Coo::default();
        for i in 0..n.saturating_sub(1) {
            coo.push(i, i.saturating_add(1), 1.0);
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
    fn nested_dissection_empty_pattern_gives_empty_perm() {
        check_perm(&nested_dissection(&Pattern::default()), 0);
    }

    #[test]
    fn nested_dissection_small_graph_is_index_ordered_leaf() {
        let perm = nested_dissection(&path_pattern(6));
        check_perm(&perm, 6);
        assert_eq!(perm.p, vec![0u32, 1, 2, 3, 4, 5]);
    }

    #[test]
    fn nested_dissection_long_path_gives_valid_perm() {
        let perm = nested_dissection(&path_pattern(200));
        check_perm(&perm, 200);
    }

    #[test]
    fn nested_dissection_is_deterministic() {
        let p = path_pattern(150);
        assert_eq!(nested_dissection(&p), nested_dissection(&p));
    }

    #[test]
    fn nested_dissection_covers_disconnected_components() {
        let mut coo = Coo::default();
        for i in 0..80usize {
            coo.push(i, i + 1, 1.0);
        }
        for i in 100..180usize {
            coo.push(i, i + 1, 1.0);
        }
        let perm = nested_dissection(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 181);
    }

    #[test]
    fn nested_dissection_star_places_centre_after_leaves() {
        let mut coo = Coo::default();
        for i in 1..100usize {
            coo.push(0, i, 1.0);
        }
        let perm = nested_dissection(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 100);
        let last = perm.p[99];
        assert_eq!(last, 0u32);
    }
}
