// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/ordering/rcm.rs
// Назначение: Reverse Cuthill–McKee — уменьшение ширины ленты профиля.
// Purpose   : Reverse Cuthill–McKee — reducing the profile bandwidth.
//
// Математика: MATH.md §10 (RCM: Reverse Cuthill–McKee, ширина ленты), §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::ordering::amd::{symmetric_graph, Perm};
use crate::pattern::Pattern;

pub use crate::ordering::amd::Perm as RcmPerm;

/// Число попыток поиска псевдопериферийного корня (эвристика по умолчанию).
/// Number of pseudo-peripheral root attempts (a default heuristic).
const RCM_ROOT_TRIES: usize = 5;

/// Степени вершин как `u32`. / Vertex degrees as `u32`.
fn degrees(adj: &[Vec<u32>]) -> Vec<u32> {
    adj.iter()
        .map(|l| u32::try_from(l.len()).unwrap_or(u32::MAX))
        .collect()
}

/// BFS по уровням: возвращает эксцентриситет и последний уровень.
/// Level BFS: returns the eccentricity and the last level.
fn bfs_last_level(
    adj: &[Vec<u32>],
    root: u32,
    seen: &mut [bool],
    queue: &mut Vec<u32>,
) -> (usize, Vec<u32>) {
    queue.clear();
    queue.push(root);
    if let Some(f) = seen.get_mut(root as usize) {
        *f = true;
    }
    let mut head = 0usize;
    let mut level_end = queue.len();
    let mut ecc = 0usize;
    let mut last: Vec<u32> = Vec::new();
    while head < level_end {
        last.clear();
        while head < level_end {
            let v = queue.get(head).copied().unwrap_or(0);
            head = head.saturating_add(1);
            last.push(v);
            for &u in adj.get(v as usize).map(Vec::as_slice).unwrap_or(&[]) {
                if seen.get(u as usize).copied().unwrap_or(true) {
                    continue;
                }
                if let Some(f) = seen.get_mut(u as usize) {
                    *f = true;
                }
                queue.push(u);
            }
        }
        ecc = ecc.saturating_add(1);
        level_end = queue.len();
    }
    for &v in queue.iter() {
        if let Some(f) = seen.get_mut(v as usize) {
            *f = false;
        }
    }
    (ecc, last)
}

/// Поиск псевдопериферийного корня: рост эксцентриситета, минимум степени.
/// Pseudo-peripheral root search: growing eccentricity, minimum degree.
fn pseudo_peripheral(
    adj: &[Vec<u32>],
    deg: &[u32],
    start: u32,
    scratch: &mut [bool],
    queue: &mut Vec<u32>,
) -> u32 {
    let mut root = start;
    let mut best_ecc = 0usize;
    for _ in 0..RCM_ROOT_TRIES {
        let (ecc, last) = bfs_last_level(adj, root, scratch, queue);
        if ecc <= best_ecc {
            break;
        }
        best_ecc = ecc;
        let mut cand = root;
        let mut best_deg = u32::MAX;
        for &v in &last {
            let d = deg.get(v as usize).copied().unwrap_or(u32::MAX);
            if d < best_deg {
                best_deg = d;
                cand = v;
            }
        }
        if cand == root {
            break;
        }
        root = cand;
    }
    root
}

/// Обход Cuthill–McKee: соседи по возрастанию степени, затем индекса.
/// Cuthill–McKee traversal: neighbours by ascending degree, then index.
fn bfs_cm(
    adj: &[Vec<u32>],
    deg: &[u32],
    root: u32,
    seen: &mut [bool],
    queue: &mut Vec<u32>,
    nbrs: &mut Vec<u32>,
    order: &mut Vec<u32>,
) {
    queue.clear();
    queue.push(root);
    if let Some(f) = seen.get_mut(root as usize) {
        *f = true;
    }
    let mut head = 0usize;
    while head < queue.len() {
        let v = queue.get(head).copied().unwrap_or(0);
        head = head.saturating_add(1);
        order.push(v);
        nbrs.clear();
        for &u in adj.get(v as usize).map(Vec::as_slice).unwrap_or(&[]) {
            if !seen.get(u as usize).copied().unwrap_or(true) {
                nbrs.push(u);
            }
        }
        nbrs.sort_by(|&a, &b| {
            let da = deg.get(a as usize).copied().unwrap_or(u32::MAX);
            let db = deg.get(b as usize).copied().unwrap_or(u32::MAX);
            da.cmp(&db).then(a.cmp(&b))
        });
        for &u in nbrs.iter() {
            if seen.get(u as usize).copied().unwrap_or(true) {
                continue;
            }
            if let Some(f) = seen.get_mut(u as usize) {
                *f = true;
            }
            queue.push(u);
        }
    }
}

/// Reverse Cuthill–McKee: упорядочение, уменьшающее ширину ленты.
/// Reverse Cuthill–McKee: an ordering that reduces the bandwidth.
///
/// # Математика / Math
/// `MATH.md` §10: RCM. Граф симметризуется, корень — псевдопериферийная вершина,
/// обход CM по возрастанию степени соседей, результат обращается.
/// `MATH.md` §10: RCM. The graph is symmetrised, the root is a pseudo-peripheral
/// vertex, the CM traversal visits neighbours by ascending degree, and the
/// result is reversed.
///
/// # Детерминизм / Determinism
/// Компоненты обрабатываются в порядке возрастания индексов, тай-брейк по индексу.
/// Components are processed in ascending index order, ties break by index.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Сложность / Complexity
/// O(V + E) на обход плюс до `RCM_ROOT_TRIES` пробных BFS; итеративно, без рекурсии.
/// O(V + E) per traversal plus up to `RCM_ROOT_TRIES` trial BFS runs; iterative.
///
/// # Вырождения / Degeneracies
/// Пустой паттерн → пустая перестановка; несвязный граф покрывается по компонентам.
/// An empty pattern yields an empty permutation; a disconnected graph is covered
/// component by component.
pub fn rcm(p: &Pattern) -> Perm {
    let adj = symmetric_graph(p);
    let n = adj.len();
    if n == 0 {
        return Perm::identity(0);
    }
    let deg = degrees(&adj);
    let mut seen = vec![false; n];
    let mut scratch = vec![false; n];
    let mut queue: Vec<u32> = Vec::with_capacity(n);
    let mut nbrs: Vec<u32> = Vec::with_capacity(n);
    let mut order: Vec<u32> = Vec::with_capacity(n);
    for start in 0..n {
        if seen.get(start).copied().unwrap_or(true) {
            continue;
        }
        let start_u32 = u32::try_from(start).unwrap_or(u32::MAX);
        let root = pseudo_peripheral(&adj, &deg, start_u32, &mut scratch, &mut queue);
        bfs_cm(
            &adj, &deg, root, &mut seen, &mut queue, &mut nbrs, &mut order,
        );
    }
    order.reverse();
    Perm::new(order)
}

#[cfg(test)]
mod tests {
    use super::rcm;
    use crate::ordering::amd::Perm;
    use crate::pattern::Pattern;
    use crate::triplet::Coo;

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

    fn bandwidth(p: &Pattern, perm: &Perm) -> usize {
        let mut bw = 0usize;
        for i in 0..p.row_ptr.len().saturating_sub(1) {
            let s = p.row_ptr[i] as usize;
            let e = p.row_ptr[i + 1] as usize;
            for k in s..e.min(p.col_idx.len()) {
                let j = p.col_idx[k] as usize;
                let a = perm.pinv[i] as usize;
                let b = perm.pinv[j] as usize;
                let d = a.abs_diff(b);
                if d > bw {
                    bw = d;
                }
            }
        }
        bw
    }

    fn scrambled_path() -> Pattern {
        // Путь с перемешанной нумерацией: естественная ширина ленты велика.
        // A path with scrambled numbering: the natural bandwidth is large.
        let labels = [0usize, 7, 1, 6, 2, 5, 3, 4];
        let mut coo = Coo::default();
        for w in labels.windows(2) {
            coo.push(w[0], w[1], 1.0);
        }
        Pattern::of(&coo.to_csr())
    }

    #[test]
    fn rcm_empty_pattern_gives_empty_perm() {
        check_perm(&rcm(&Pattern::default()), 0);
    }

    #[test]
    fn rcm_gives_valid_perm() {
        let perm = rcm(&scrambled_path());
        check_perm(&perm, 8);
    }

    #[test]
    fn rcm_reduces_bandwidth_of_scrambled_path() {
        let p = scrambled_path();
        let natural = bandwidth(&p, &Perm::identity(8));
        let ordered = bandwidth(&p, &rcm(&p));
        assert!(ordered < natural);
    }

    #[test]
    fn rcm_is_deterministic() {
        let p = scrambled_path();
        assert_eq!(rcm(&p), rcm(&p));
    }

    #[test]
    fn rcm_covers_disconnected_components() {
        let mut coo = Coo::default();
        coo.push(0, 1, 1.0);
        coo.push(2, 3, 1.0);
        coo.push(4, 5, 1.0);
        let perm = rcm(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 6);
    }

    #[test]
    fn rcm_of_single_edge_is_valid() {
        let mut coo = Coo::default();
        coo.push(0, 1, 1.0);
        let perm = rcm(&Pattern::of(&coo.to_csr()));
        check_perm(&perm, 2);
    }
}
