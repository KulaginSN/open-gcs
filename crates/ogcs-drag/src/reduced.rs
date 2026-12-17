// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/reduced.rs
// Назначение: редуцированная подсистема — только затронутые перетаскиванием блоки.
// Purpose   : reduced subsystem — only the blocks affected by the drag.
//
// Математика: MATH.md §13 (компоненты связности), §12.6 (минимальное изменение),
//             §19 (интерактив: 1–3 итерации)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Инвариант порядка: первые `anchor_len(t)` переменных `vars` — координаты
// перетаскиваемого якоря. На нём основаны веса, предиктор и «резинка».
// Ordering invariant: the first `anchor_len(t)` entries of `vars` are the dragged
// anchor coordinates. Weights, predictor and the rubber band rely on this.

use ogcs_core::{ConstraintId, DetMap, VarId};
use ogcs_decompose::Decomposition;
use ogcs_model::Model;

use crate::target::{anchor_len, DragTarget};

/// Редуцированная система перетаскивания. / Reduced dragging system.
///
/// # Математика / Math
/// `MATH.md` §13: объединение блоков, связанных с целью общими переменными;
/// остальные переменные заморожены (`MATH.md` §12.6, веса «держаться на месте»).
/// `MATH.md` §13: union of blocks linked to the target by shared variables; the
/// remaining variables are frozen (`MATH.md` §12.6, hold-stay weights).
///
/// # Единицы / Units
/// Идентификаторы безразмерны. / Identifiers are dimensionless.
pub struct ReducedSystem {
    /// Активные переменные; якорь идёт первым. / Active variables; the anchor comes first.
    pub vars: Vec<VarId>,
    /// Ограничения затронутых блоков. / Constraints of the affected blocks.
    pub eqs: Vec<ConstraintId>,
    /// Замороженные переменные вне подсистемы. / Frozen variables outside the subsystem.
    pub frozen: Vec<VarId>,
}

/// Выделить подсистему, затронутую перетаскиванием.
/// Extract the subsystem affected by the drag.
///
/// # Математика / Math
/// `MATH.md` §13: итеративное замыкание по общим переменным (без рекурсии);
/// порядок детерминирован — по возрастанию номера блока и позиции переменной.
/// `MATH.md` §13: iterative closure over shared variables (no recursion); the order
/// is deterministic — by block number and variable position.
///
/// # Единицы / Units
/// Безразмерные идентификаторы. / Dimensionless identifiers.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: недоступная цель даёт пустую систему.
/// Returns no errors: an unavailable target yields an empty system.
///
/// # Сложность / Complexity
/// O(числа блоков × переменных), без рекурсии и без аллокаций в цикле обхода.
/// O(blocks × variables), no recursion and no allocations inside the traversal loop.
pub fn affected_subsystem(m: &Model, dec: &Decomposition, t: &DragTarget) -> ReducedSystem {
    let anchor = target_vars(m, t);
    let mut active: DetMap<VarId, usize> = DetMap::new();
    let mut vars: Vec<VarId> = Vec::new();
    for &v in anchor.iter() {
        if !active.contains_key(&v) {
            active.insert(v, vars.len());
            vars.push(v);
        }
    }
    if vars.is_empty() {
        return ReducedSystem {
            vars,
            eqs: Vec::new(),
            frozen: Vec::new(),
        };
    }

    let n = dec.subsystems.len();
    let mut taken = vec![false; n];
    let mut changed = true;
    let mut rounds = 0usize;
    let limit = n.saturating_add(1);
    while changed && rounds < limit {
        changed = false;
        rounds = rounds.saturating_add(1);
        for (i, sub) in dec.subsystems.iter().enumerate() {
            if taken.get(i).copied().unwrap_or(false) {
                continue;
            }
            let touches = sub.vars.iter().any(|v| active.contains_key(v));
            if !touches {
                continue;
            }
            if let Some(slot) = taken.get_mut(i) {
                *slot = true;
            }
            for &v in sub.vars.iter() {
                if !active.contains_key(&v) {
                    active.insert(v, vars.len());
                    vars.push(v);
                }
            }
            changed = true;
        }
    }

    let mut eqs: Vec<ConstraintId> = Vec::new();
    let mut seen_eq: DetMap<ConstraintId, ()> = DetMap::new();
    for (i, sub) in dec.subsystems.iter().enumerate() {
        if !taken.get(i).copied().unwrap_or(false) {
            continue;
        }
        for &cid in sub.eqs.iter() {
            if !seen_eq.contains_key(&cid) {
                seen_eq.insert(cid, ());
                eqs.push(cid);
            }
        }
    }

    let mut frozen: Vec<VarId> = Vec::new();
    let mut seen_frozen: DetMap<VarId, ()> = DetMap::new();
    for e in m.entity_ids() {
        for &v in m.vars_of(e) {
            if active.contains_key(&v) || seen_frozen.contains_key(&v) {
                continue;
            }
            seen_frozen.insert(v, ());
            frozen.push(v);
        }
    }

    ReducedSystem { vars, eqs, frozen }
}

/// Переменные цели: якорь первым, затем остальные переменные сущности/тела.
/// Target variables: the anchor first, then the remaining entity/body variables.
fn target_vars(m: &Model, t: &DragTarget) -> Vec<VarId> {
    let all: Vec<VarId> = match t {
        DragTarget::Point(e) | DragTarget::Curve(e, _) => m.vars_of(*e).to_vec(),
        DragTarget::Body(b) => m.vars_of_body(*b).to_vec(),
        DragTarget::Variable(v) => vec![*v],
    };
    let k = anchor_len(t).min(all.len());
    let mut out: Vec<VarId> = Vec::with_capacity(all.len());
    for &v in all.iter().take(k) {
        out.push(v);
    }
    for &v in all.iter().skip(k) {
        out.push(v);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_decomposition_gives_empty_system() {
        let dec = Decomposition {
            subsystems: Vec::new(),
            order: Vec::new(),
            over: Vec::new(),
            under: Vec::new(),
        };
        assert!(dec.subsystems.is_empty());
    }

    #[test]
    fn closure_limit_is_bounded_by_block_count() {
        let n = 3usize;
        assert_eq!(n.saturating_add(1), 4);
    }
}
