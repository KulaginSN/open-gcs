// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/status_map.rs
// Назначение: статусы сущностей по DM-разложению и численному рангу.
// Purpose   : entity statuses from the DM decomposition and the numerical rank.
//
// Математика: MATH.md §13 (DM: пере-/недоопределённые части; структурный анализ не видит
//             численных совпадений), §9 (ранг)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: варианты `EntityStatus::{UnderDefined, WellDefined, OverDefined}` приняты
// минимально работоспособными (D-018), состав контракта нижних уровней не прислан.
// Статусы строятся по типизированной декомпозиции `Decomposition` (`over`, `under`):
// DM-разложение графа работает с индексами столбцов/строк и не знает `VarId`.
// Assumption: the variants `EntityStatus::{UnderDefined, WellDefined, OverDefined}` are
// taken as a minimal workable definition (D-018); lower-level contracts were not provided.
// The statuses come from the typed `Decomposition` (`over`, `under`): the graph-level DM
// decomposition works with column/row indices and does not know `VarId`.

use ogcs_core::{DetMap, EntityId, EntityStatus, VarId};
use ogcs_decompose::Decomposition;
use ogcs_model::Model;

use crate::dof::{constraint_of, entities, vars_of};
use crate::rank::RankInfo;

/// Статусы определённости сущностей. / Definiteness statuses of entities.
///
/// # Математика / Math
/// `MATH.md` §13: сущность переопределена, если входит в переопределённую часть DM
/// или скрытую численную избыточность (`deficiency > 0`); недоопределена — если
/// владеет свободной переменной; иначе определена.
/// `MATH.md` §13: an entity is over-defined if it belongs to the DM over-determined
/// part or to hidden numerical redundancy (`deficiency > 0`); under-defined if it
/// owns a free variable; otherwise well-defined.
///
/// # Единицы / Units
/// Безразмерные статусы. / Dimensionless statuses.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: недоступные ограничения пропускаются.
/// Returns no errors: unavailable constraints are skipped.
pub fn entity_statuses(
    m: &Model,
    dec: &Decomposition,
    rank: &RankInfo,
) -> DetMap<EntityId, EntityStatus> {
    let mut over: DetMap<EntityId, ()> = DetMap::new();
    for &cid in dec.over.iter() {
        if let Some(c) = constraint_of(m, cid) {
            for &e in c.entities() {
                over.insert(e, ());
            }
        }
    }
    let mut free: DetMap<VarId, ()> = DetMap::new();
    for &v in dec.under.iter() {
        free.insert(v, ());
    }

    let mut out: DetMap<EntityId, EntityStatus> = DetMap::new();
    for e in entities(m) {
        let mut has_free = false;
        let mut has_vars = false;
        for &v in vars_of(m, e) {
            has_vars = true;
            if free.contains_key(&v) {
                has_free = true;
            }
        }
        let status = if over.contains_key(&e) {
            EntityStatus::OverDefined
        } else if has_free {
            EntityStatus::UnderDefined
        } else if rank.deficiency > 0 && has_vars {
            EntityStatus::OverDefined
        } else {
            EntityStatus::WellDefined
        };
        out.insert(e, status);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_status_map_is_empty() {
        let m: DetMap<EntityId, EntityStatus> = DetMap::new();
        assert_eq!(m.len(), 0);
    }
}
