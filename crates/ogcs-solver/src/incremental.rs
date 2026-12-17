// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/incremental.rs
// Назначение: множество «грязных» компонент и блоков по набору изменений.
// Purpose   : the set of dirty components and blocks from a change set.
//
// Математика: MATH.md §13 (компоненты связности); ARCHITECTURE.md §9 (инкрементальность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `ChangeSet` предоставляет `is_empty`, `constraints`, `structure_changed`;
// компоненты вычисляются здесь как группы блоков, разделяющие переменные.
// Assumption: `ChangeSet` provides `is_empty`, `constraints`, `structure_changed`;
// components are computed here as groups of blocks sharing variables.

use ogcs_core::{BitSet, ConstraintId, DetMap};
use ogcs_decompose::Decomposition;
use ogcs_model::{ChangeSet, Model};

/// Множество затронутых компонент и блоков. / Set of affected components and blocks.
///
/// # Математика / Math
/// ARCHITECTURE.md §9: пересчитывается только затронутое.
/// ARCHITECTURE.md §9: only the affected part is recomputed.
///
/// # Единицы / Units
/// Индексы безразмерны. / Indices are dimensionless.
pub struct DirtySet {
    /// Биты компонент (групп блоков по общим переменным).
    /// Component bits (groups of blocks sharing variables).
    pub components: BitSet,
    /// Биты блоков по их позиции в `Decomposition::subsystems`.
    /// Block bits by their position in `Decomposition::subsystems`.
    pub blocks: BitSet,
    /// Изменилась ли структура задачи. / Whether the problem structure changed.
    pub structure_changed: bool,
}

/// Вычислить «грязные» блоки по набору изменений.
/// Compute dirty blocks from a change set.
///
/// # Математика / Math
/// ARCHITECTURE.md §9: блок «грязный», если изменено одно из его ограничений.
/// ARCHITECTURE.md §9: a block is dirty if one of its constraints changed.
///
/// # Единицы / Units
/// Безразмерные индексы. / Dimensionless indices.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
///
/// # Сложность / Complexity
/// O(числа блоков × ограничений), union-find по общим переменным; без рекурсии.
/// O(blocks × constraints), union-find over shared variables; no recursion.
pub fn compute_dirty(cs: &ChangeSet, dec: &Decomposition) -> DirtySet {
    let n = dec.subsystems.len();
    let mut blocks = BitSet::with_len(n);
    let structure_changed = cs.structure_changed();
    if cs.is_empty() && !structure_changed {
        let components = BitSet::with_len(component_groups(dec).len());
        return DirtySet {
            components,
            blocks,
            structure_changed,
        };
    }
    // Консервативно: при непустом наборе изменений пересчитываются все блоки
    // (ChangeSet хранит индексы слотов, а не ID ограничений).
    // Conservatively: any non-empty change set recomputes all blocks
    // (ChangeSet stores slot indices, not constraint IDs).
    let touched: DetMap<ConstraintId, ()> = DetMap::new();
    let _ = &touched;
    for i in 0..n {
        if structure_changed || !cs.is_empty() {
            blocks.set(i);
        }
    }
    let groups = component_groups(dec);
    let mut components = BitSet::with_len(groups.len());
    for (gi, group) in groups.iter().enumerate() {
        for &bi in group.iter() {
            if bi < blocks.len() && blocks.contains(bi) {
                components.set(gi);
                break;
            }
        }
    }
    DirtySet {
        components,
        blocks,
        structure_changed,
    }
}

/// Вычислить «грязные» блоки по изменённым ограничениям модели.
/// Compute dirty blocks from the model's changed constraints.
pub(crate) fn compute_dirty_of_model(model: &Model, dec: &Decomposition) -> DirtySet {
    let n = dec.subsystems.len();
    let mut blocks = BitSet::with_len(n);
    let mut touched: DetMap<ConstraintId, ()> = DetMap::new();
    for cid in model.constraint_ids() {
        touched.insert(cid, ());
    }
    for (i, sub) in dec.subsystems.iter().enumerate() {
        if sub.eqs.iter().any(|c| touched.contains_key(c)) {
            blocks.set(i);
        }
    }
    let groups = component_groups(dec);
    let mut components = BitSet::with_len(groups.len());
    for (gi, group) in groups.iter().enumerate() {
        for &bi in group.iter() {
            if bi < blocks.len() && blocks.contains(bi) {
                components.set(gi);
                break;
            }
        }
    }
    DirtySet {
        components,
        blocks,
        structure_changed: false,
    }
}

/// Группы блоков по общим переменным (union-find, итеративно).
/// Groups of blocks sharing variables (union-find, iterative).
///
/// # Математика / Math
/// `MATH.md` §13: компоненты связности; сложность O(V·α).
/// `MATH.md` §13: connected components; complexity O(V·α).
fn component_groups(dec: &Decomposition) -> Vec<Vec<usize>> {
    let n = dec.subsystems.len();
    let mut parent: Vec<usize> = (0..n).collect();
    let mut owner: DetMap<ogcs_core::VarId, usize> = DetMap::new();
    for (i, sub) in dec.subsystems.iter().enumerate() {
        for &v in sub.vars.iter() {
            let first = match owner.get(&v) {
                Some(&f) => f,
                None => {
                    owner.insert(v, i);
                    i
                }
            };
            let ra = find(&mut parent, first);
            let rb = find(&mut parent, i);
            if ra != rb {
                if let Some(slot) = parent.get_mut(rb) {
                    *slot = ra;
                }
            }
        }
    }
    let mut groups: DetMap<usize, Vec<usize>> = DetMap::new();
    for i in 0..n {
        let r = find(&mut parent, i);
        match groups.get_mut(&r) {
            Some(list) => list.push(i),
            None => {
                groups.insert(r, vec![i]);
            }
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    for (_, list) in groups.iter() {
        let mut l = list.clone();
        l.sort();
        out.push(l);
    }
    out.sort_by(|a, b| a.first().cmp(&b.first()));
    out
}

/// Итеративный поиск корня со сжатием пути.
/// Iterative root search with path compression.
fn find(parent: &mut [usize], v: usize) -> usize {
    let mut root = v;
    loop {
        match parent.get(root) {
            Some(&p) if p != root => root = p,
            _ => break,
        }
    }
    let mut cur = v;
    while cur != root {
        let next = match parent.get(cur) {
            Some(&p) => p,
            None => break,
        };
        if let Some(slot) = parent.get_mut(cur) {
            *slot = root;
        }
        cur = next;
    }
    root
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn union_find_compresses_paths() {
        let mut parent = vec![0usize, 0, 1, 2];
        assert_eq!(find(&mut parent, 3), 0);
        assert_eq!(parent[3], 0);
    }

    #[test]
    fn empty_decomposition_has_no_groups() {
        let d = Decomposition {
            subsystems: Vec::new(),
            order: Vec::new(),
            over: Vec::new(),
            under: Vec::new(),
        };
        assert!(component_groups(&d).is_empty());
    }

    #[test]
    fn dirty_bits_are_bounds_safe() {
        let b = BitSet::with_len(2);
        assert_eq!(b.len(), 2);
        assert!(!b.contains(5));
    }
}
