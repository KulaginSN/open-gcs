// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/matching/incremental.rs
// Назначение: поддержание максимального паросочетания при локальных правках графа.
// Purpose   : keeping a maximum matching under local graph edits.
//
// Математика: MATH.md §9 (кэш паросочетания: инкрементальные дополняющие пути),
//             §13 (Хопкрофт–Карп)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::bipartite::Bipartite;
use crate::matching::hopcroft_karp::{augment_phases, Matching};
use ogcs_core::{Error, Result};

/// Обновляет паросочетание после локальных правок рёбер.
/// Updates the matching after local edge edits.
///
/// `g` — граф после правок; `added`/`removed` — списки изменённых рёбер.
/// Разорванные пары снимаются, затем паросочетание доводится до максимального
/// дополняющими путями.
/// `g` is the graph after the edits; `added`/`removed` are the changed edge
/// lists. Broken pairs are released, then the matching is restored to maximum
/// via augmenting paths.
///
/// # Математика / Math
/// `MATH.md` §9: кэш паросочетания обновляется инкрементальными дополняющими
/// путями; `MATH.md` §13: доводка — фазы Хопкрофта–Карпа от текущего состояния.
/// `MATH.md` §9: the matching cache is updated by incremental augmenting paths;
/// `MATH.md` §13: restoration runs Hopcroft–Karp phases from the current state.
///
/// # Детерминизм / Determinism
/// Обход списков — по порядку следования; доводка детерминирована.
/// The lists are traversed in order; the restoration is deterministic.
///
/// # Сложность / Complexity
/// O(|removed|) снятия плюс фазы дополнения; итеративно, без рекурсии.
/// O(|removed|) releases plus the augmenting phases; iterative, non-recursive.
///
/// # Ошибки / Errors
/// `InvalidModel` — размеры паросочетания не совпадают с графом либо индексы
/// рёбер вне диапазона.
/// `InvalidModel` — the matching dimensions disagree with the graph, or an edge
/// index is out of range.
pub fn update_matching(
    g: &Bipartite,
    m: &mut Matching,
    added: &[(u32, u32)],
    removed: &[(u32, u32)],
) -> Result<()> {
    if m.eq_to_var.len() != g.n_eq || m.var_to_eq.len() != g.n_var {
        return Err(Error::InvalidModel("update_matching: dimension mismatch"));
    }
    for &(e, v) in removed.iter().chain(added.iter()) {
        if (e as usize) >= g.n_eq || (v as usize) >= g.n_var {
            return Err(Error::InvalidModel(
                "update_matching: edge index out of range",
            ));
        }
    }
    // Разрыв пар, затронутых удалением рёбер.
    // Release the pairs whose edge was removed.
    for &(e, v) in removed {
        let eu = e as usize;
        let vu = v as usize;
        let paired = m.eq_to_var.get(eu).copied().unwrap_or(-1) == v as i32
            && m.var_to_eq.get(vu).copied().unwrap_or(-1) == e as i32;
        if paired {
            if let Some(slot) = m.eq_to_var.get_mut(eu) {
                *slot = -1;
            }
            if let Some(slot) = m.var_to_eq.get_mut(vu) {
                *slot = -1;
            }
            m.size = m.size.saturating_sub(1);
        }
    }
    // Доводка до максимального (добавленные рёбра уже в `g`).
    // Restore to maximum (the added edges are already in `g`).
    augment_phases(g, m);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::update_matching;
    use crate::bipartite::Bipartite;
    use crate::matching::hopcroft_karp::hopcroft_karp;

    #[test]
    fn incremental_update_equals_full_recompute_on_add() {
        // B2: инкрементальное обновление совпадает с полным пересчётом.
        // B2: the incremental update equals a full recomputation.
        let g1 = Bipartite::from_edges(3, 3, &[(0, 0), (1, 1)]);
        let mut m = hopcroft_karp(&g1);
        assert_eq!(m.size, 2);
        let g2 = Bipartite::from_edges(3, 3, &[(0, 0), (1, 1), (2, 0), (2, 2)]);
        assert!(update_matching(&g2, &mut m, &[(2, 0), (2, 2)], &[]).is_ok());
        let full = hopcroft_karp(&g2);
        assert_eq!(m.size, full.size);
        assert_eq!(m.size, 3);
    }

    #[test]
    fn incremental_update_equals_full_recompute_on_remove() {
        let g1 = Bipartite::from_edges(2, 2, &[(0, 0), (1, 0), (1, 1)]);
        let mut m = hopcroft_karp(&g1);
        assert_eq!(m.size, 2);
        let g2 = Bipartite::from_edges(2, 2, &[(0, 0), (1, 0)]);
        assert!(update_matching(&g2, &mut m, &[], &[(1, 1)]).is_ok());
        let full = hopcroft_karp(&g2);
        assert_eq!(m.size, full.size);
    }

    #[test]
    fn update_matching_rejects_dimension_mismatch() {
        let g = Bipartite::from_edges(2, 2, &[(0, 0)]);
        let mut m = hopcroft_karp(&Bipartite::from_edges(3, 3, &[(0, 0)]));
        assert!(update_matching(&g, &mut m, &[], &[]).is_err());
    }

    #[test]
    fn update_matching_rejects_out_of_range_edges() {
        let g = Bipartite::from_edges(2, 2, &[(0, 0)]);
        let mut m = hopcroft_karp(&g);
        assert!(update_matching(&g, &mut m, &[(9, 0)], &[]).is_err());
        assert!(update_matching(&g, &mut m, &[], &[(0, 9)]).is_err());
    }

    #[test]
    fn update_matching_without_changes_keeps_maximum() {
        let g = Bipartite::from_edges(3, 3, &[(0, 0), (1, 1), (2, 2)]);
        let mut m = hopcroft_karp(&g);
        assert!(update_matching(&g, &mut m, &[], &[]).is_ok());
        assert_eq!(m.size, 3);
    }
}
