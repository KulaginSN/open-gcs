// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/dulmage_mendelsohn.rs
// Назначение: разложение Дюльмажа–Мендельсона — пере-, хорошо- и недоопределённые части.
// Purpose   : the Dulmage–Mendelsohn decomposition — over-, well- and
//             under-determined parts.
//
// Математика: MATH.md §13 (DM: ориентация рёбер, SCC и достижимость от
//             свободных строк/столбцов), §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::bipartite::Bipartite;
use crate::matching::hopcroft_karp::Matching;
use crate::scc::{tarjan_iterative, DiGraph};
use ogcs_core::SmallVec;

/// Разложение Дюльмажа–Мендельсона.
/// The Dulmage–Mendelsohn decomposition.
///
/// # Поля / Fields
/// `over_eq` — уравнения переопределённой части; `well_eq` — уравнения хорошо
/// определённой части; `under_var` — переменные недоопределённой части;
/// `coarse_eq`/`coarse_var` — группы укрупнённых блоков в порядке решения
/// (топологический порядок конденсации).
/// `over_eq` — equations of the over-determined part; `well_eq` — equations of
/// the well-determined part; `under_var` — variables of the under-determined
/// part; `coarse_eq`/`coarse_var` — the coarse block groups in solution order
/// (the condensation topological order).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DmDecomposition {
    /// Уравнения переопределённой части. / Equations of the over-determined part.
    pub over_eq: Vec<u32>,
    /// Уравнения хорошо определённой части. / Equations of the well-determined part.
    pub well_eq: Vec<u32>,
    /// Переменные недоопределённой части. / Variables of the under-determined part.
    pub under_var: Vec<u32>,
    /// Уравнения укрупнённых блоков. / Equations of the coarse blocks.
    pub coarse_eq: Vec<Vec<u32>>,
    /// Переменные укрупнённых блоков. / Variables of the coarse blocks.
    pub coarse_var: Vec<Vec<u32>>,
}

/// Обход в ширину с пометкой достижимости.
/// A breadth-first reachability scan.
fn bfs_reach(adj: &[Vec<u32>], seen: &mut [bool], queue: &mut Vec<u32>) {
    let mut head = 0usize;
    while head < queue.len() {
        let u = queue.get(head).copied().unwrap_or(0) as usize;
        head = head.saturating_add(1);
        for &w in adj.get(u).map(Vec::as_slice).unwrap_or(&[]) {
            let wu = w as usize;
            if seen.get(wu).copied().unwrap_or(true) {
                continue;
            }
            if let Some(slot) = seen.get_mut(wu) {
                *slot = true;
            }
            queue.push(w);
        }
    }
}

/// Разложение Дюльмажа–Мендельсона для максимального паросочетания.
/// The Dulmage–Mendelsohn decomposition for a maximum matching.
///
/// # Математика / Math
/// `MATH.md` §13: рёбра ориентируются как «сопряжённые: переменная → уравнение,
/// несопряжённые: уравнение → переменная»; сильные компоненты плюс достижимость
/// от свободных строк и столбцов дают пере-/хорошо-/недоопределённые части.
/// `MATH.md` §13: edges are oriented “matched: variable → equation, unmatched:
/// equation → variable”; the strongly connected components plus reachability
/// from free rows and columns give the over-/well-/under-determined parts.
///
/// # Детерминизм / Determinism
/// Все списки — по возрастанию индексов; порядок блоков — топологический
/// (Кан с тай-брейком по наименьшему индексу).
/// All lists are ascending by index; the block order is topological (Kahn with
/// the smallest-index tie-break).
///
/// # Сложность / Complexity
/// O(V + E); итеративно, без рекурсии. / O(V + E); iterative, non-recursive.
///
/// # Ошибки / Errors
/// Паник нет; несовпадение размеров паросочетания трактуется консервативно.
/// No panics; a matching of mismatched size is treated conservatively.
pub fn dulmage_mendelsohn(g: &Bipartite, m: &Matching) -> DmDecomposition {
    let ne = g.n_eq;
    let nv = g.n_var;
    let nt = ne.saturating_add(nv);

    // Ориентированный граф и его разворот.
    // The directed graph and its reverse.
    let mut dir: Vec<Vec<u32>> = vec![Vec::new(); nt];
    let mut radj: Vec<Vec<u32>> = vec![Vec::new(); nt];
    for e in 0..ne {
        let Some(row) = g.adj.get(e) else { continue };
        for &v in row.iter() {
            let vu = v as usize;
            if vu >= nv {
                continue;
            }
            let eid = e as u32;
            let vid = (ne.saturating_add(vu)) as u32;
            let matched = m.eq_to_var.get(e).copied().unwrap_or(-1) == v as i32
                && m.var_to_eq.get(vu).copied().unwrap_or(-1) == e as i32;
            if matched {
                dir[vid as usize].push(eid);
                radj[e].push(vid);
            } else {
                dir[e].push(vid);
                radj[vid as usize].push(eid);
            }
        }
    }

    // Достижимость от свободных уравнений (переопределённая часть).
    // Reachability from free equations (the over-determined part).
    let mut over = vec![false; nt];
    let mut queue: Vec<u32> = Vec::with_capacity(nt);
    for e in 0..ne {
        if m.eq_to_var.get(e).copied().unwrap_or(-1) < 0 {
            over[e] = true;
            queue.push(e as u32);
        }
    }
    bfs_reach(&dir, &mut over, &mut queue);

    // Достижимость к свободным переменным (недоопределённая часть).
    // Reachability toward free variables (the under-determined part).
    let mut under = vec![false; nt];
    queue.clear();
    for v in 0..nv {
        if m.var_to_eq.get(v).copied().unwrap_or(-1) < 0 {
            let id = ne.saturating_add(v);
            under[id] = true;
            queue.push(id as u32);
        }
    }
    bfs_reach(&radj, &mut under, &mut queue);

    let over_eq: Vec<u32> = (0..ne).filter(|&e| over[e]).map(|e| e as u32).collect();
    let under_var: Vec<u32> = (0..nv)
        .filter(|&v| under[ne.saturating_add(v)])
        .map(|v| v as u32)
        .collect();
    let well_eq: Vec<u32> = (0..ne)
        .filter(|&e| !over[e] && !under[e])
        .map(|e| e as u32)
        .collect();

    // Сильные компоненты ориентированного графа.
    // The strongly connected components of the directed graph.
    let mut adj_sv: Vec<SmallVec<u32, 4>> = Vec::with_capacity(nt);
    for list in dir.iter() {
        let mut s: SmallVec<u32, 4> = SmallVec::new();
        s.extend(list.iter().copied());
        adj_sv.push(s);
    }
    let scc = tarjan_iterative(&DiGraph { n: nt, adj: adj_sv });

    // Блоки хорошо определённой части: по сильным компонентам уравнений;
    // переменные блока — сопряжённые с его уравнениями.
    // Blocks of the well-determined part: by equation SCCs; the block variables
    // are matched to its equations.
    let mut label_block = vec![usize::MAX; scc.count];
    let mut eq_block = vec![usize::MAX; ne];
    let mut block_eqs: Vec<Vec<u32>> = Vec::new();
    let mut block_vars: Vec<Vec<u32>> = Vec::new();
    for &e in &well_eq {
        let eu = e as usize;
        let lab = scc.labels.get(eu).copied().unwrap_or(u32::MAX) as usize;
        let mut bid = label_block.get(lab).copied().unwrap_or(usize::MAX);
        if bid == usize::MAX {
            bid = block_eqs.len();
            if let Some(slot) = label_block.get_mut(lab) {
                *slot = bid;
            }
            block_eqs.push(Vec::new());
            block_vars.push(Vec::new());
        }
        if let Some(list) = block_eqs.get_mut(bid) {
            list.push(e);
        }
        if let Some(slot) = eq_block.get_mut(eu) {
            *slot = bid;
        }
    }
    for &e in &well_eq {
        let eu = e as usize;
        let bid = eq_block.get(eu).copied().unwrap_or(usize::MAX);
        if bid == usize::MAX {
            continue;
        }
        let v = m.eq_to_var.get(eu).copied().unwrap_or(-1);
        if v < 0 {
            continue;
        }
        let vu = v as usize;
        if vu >= nv {
            continue;
        }
        let vid = ne.saturating_add(vu);
        if over[vid] || under[vid] {
            continue;
        }
        if let Some(list) = block_vars.get_mut(bid) {
            list.push(v as u32);
        }
    }

    // Зависимости блоков: уравнение `e` использует несопряжённую переменную `v`,
    // сопряжённую с `e'` — блок `e'` решается раньше блока `e`.
    // Block dependencies: an equation `e` uses an unmatched variable `v` matched
    // to `e'` — the block of `e'` is solved before the block of `e`.
    let nb = block_eqs.len();
    let mut deps: Vec<Vec<usize>> = vec![Vec::new(); nb];
    for &e in &well_eq {
        let eu = e as usize;
        let be = eq_block.get(eu).copied().unwrap_or(usize::MAX);
        if be == usize::MAX {
            continue;
        }
        for &w in dir.get(eu).map(Vec::as_slice).unwrap_or(&[]) {
            let wu = w as usize;
            if wu < ne || wu >= nt {
                continue;
            }
            if over[wu] || under[wu] {
                continue;
            }
            let v = wu.saturating_sub(ne);
            let e2 = m.var_to_eq.get(v).copied().unwrap_or(-1);
            if e2 < 0 {
                continue;
            }
            let e2u = e2 as usize;
            if e2u >= ne || over[e2u] || under[e2u] {
                continue;
            }
            let b2 = eq_block.get(e2u).copied().unwrap_or(usize::MAX);
            if b2 == usize::MAX || b2 == be {
                continue;
            }
            if let Some(list) = deps.get_mut(b2) {
                list.push(be);
            }
        }
    }
    for list in deps.iter_mut() {
        list.sort();
        list.dedup();
    }

    // Топологический порядок (Кан, тай-брейк по индексу).
    // A topological order (Kahn, index tie-break).
    let mut indeg = vec![0usize; nb];
    for a in 0..nb {
        for &b in deps.get(a).map(Vec::as_slice).unwrap_or(&[]) {
            if let Some(slot) = indeg.get_mut(b) {
                *slot = slot.saturating_add(1);
            }
        }
    }
    let mut done = vec![false; nb];
    let mut order: Vec<usize> = Vec::with_capacity(nb);
    for _ in 0..nb {
        let mut pick = usize::MAX;
        for i in 0..nb {
            if !done[i] && indeg.get(i).copied().unwrap_or(1) == 0 {
                pick = i;
                break;
            }
        }
        if pick == usize::MAX {
            // Конденсация ациклична; защита от бесконечного цикла.
            // The condensation is acyclic; a guard against an infinite loop.
            for i in 0..nb {
                if !done[i] {
                    pick = i;
                    break;
                }
            }
            if pick == usize::MAX {
                break;
            }
        }
        if let Some(slot) = done.get_mut(pick) {
            *slot = true;
        }
        order.push(pick);
        for &b in deps.get(pick).map(Vec::as_slice).unwrap_or(&[]) {
            if let Some(slot) = indeg.get_mut(b) {
                *slot = slot.saturating_sub(1);
            }
        }
    }

    let mut coarse_eq: Vec<Vec<u32>> = Vec::with_capacity(nb);
    let mut coarse_var: Vec<Vec<u32>> = Vec::with_capacity(nb);
    for &bid in &order {
        let mut eqs = block_eqs.get(bid).cloned().unwrap_or_default();
        let mut vars = block_vars.get(bid).cloned().unwrap_or_default();
        eqs.sort();
        vars.sort();
        coarse_eq.push(eqs);
        coarse_var.push(vars);
    }

    DmDecomposition {
        over_eq,
        well_eq,
        under_var,
        coarse_eq,
        coarse_var,
    }
}

#[cfg(test)]
mod tests {
    use super::dulmage_mendelsohn;
    use crate::bipartite::Bipartite;
    use crate::matching::hopcroft_karp::hopcroft_karp;

    #[test]
    fn dm_of_square_diagonal_is_well_determined() {
        let g = Bipartite::from_edges(2, 2, &[(0, 0), (1, 1)]);
        let m = hopcroft_karp(&g);
        let dm = dulmage_mendelsohn(&g, &m);
        assert!(dm.over_eq.is_empty());
        assert!(dm.under_var.is_empty());
        assert_eq!(dm.well_eq, vec![0u32, 1]);
        assert_eq!(dm.coarse_eq.len(), 2);
        for (eqs, vars) in dm.coarse_eq.iter().zip(dm.coarse_var.iter()) {
            assert_eq!(eqs.len(), vars.len());
        }
    }

    #[test]
    fn dm_of_overdetermined_marks_all_equations() {
        // Два уравнения на одну переменную.
        // Two equations for one variable.
        let g = Bipartite::from_edges(2, 1, &[(0, 0), (1, 0)]);
        let m = hopcroft_karp(&g);
        let dm = dulmage_mendelsohn(&g, &m);
        assert_eq!(dm.over_eq, vec![0u32, 1]);
        assert!(dm.well_eq.is_empty());
        assert!(dm.under_var.is_empty());
        assert!(dm.coarse_eq.is_empty());
    }

    #[test]
    fn dm_of_underdetermined_marks_all_variables() {
        // Одно уравнение на две переменные.
        // One equation for two variables.
        let g = Bipartite::from_edges(1, 2, &[(0, 0), (0, 1)]);
        let m = hopcroft_karp(&g);
        let dm = dulmage_mendelsohn(&g, &m);
        assert!(dm.over_eq.is_empty());
        assert!(dm.well_eq.is_empty());
        assert_eq!(dm.under_var, vec![0u32, 1]);
        assert!(dm.coarse_eq.is_empty());
    }

    #[test]
    fn dm_chain_orders_dependency_first() {
        // e0 нуждается в v1, сопряжённой с e1: блок e1 решается раньше.
        // e0 needs v1 matched to e1: the block of e1 is solved first.
        let g = Bipartite::from_edges(2, 2, &[(0, 0), (0, 1), (1, 1)]);
        let m = hopcroft_karp(&g);
        let dm = dulmage_mendelsohn(&g, &m);
        assert_eq!(dm.well_eq, vec![0u32, 1]);
        assert_eq!(dm.coarse_eq.len(), 2);
        assert_eq!(dm.coarse_eq[0], vec![1u32]);
        assert_eq!(dm.coarse_eq[1], vec![0u32]);
    }

    #[test]
    fn dm_of_empty_graph_is_empty() {
        let g = Bipartite::from_edges(0, 0, &[]);
        let m = hopcroft_karp(&g);
        let dm = dulmage_mendelsohn(&g, &m);
        assert!(dm.over_eq.is_empty());
        assert!(dm.well_eq.is_empty());
        assert!(dm.under_var.is_empty());
        assert!(dm.coarse_eq.is_empty());
        assert!(dm.coarse_var.is_empty());
    }

    #[test]
    fn dm_is_deterministic() {
        let g = Bipartite::from_edges(3, 3, &[(0, 0), (0, 1), (1, 1), (2, 1), (2, 2)]);
        let m = hopcroft_karp(&g);
        assert_eq!(dulmage_mendelsohn(&g, &m), dulmage_mendelsohn(&g, &m));
    }
}
