// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/workplane.rs
// Назначение: отделение плоских (2D) подсистем от пространственных (3D).
// Purpose   : separation of planar (2D) subsystems from spatial (3D) ones.
//
// Математика: MATH.md §2 (параметризации 2D/3D), §14 (порядок декомпозиции)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: принадлежность сущности плоскости даёт `Model::workplane_of`.
// Assumption: entity-to-plane membership is provided by `Model::workplane_of`.

use ogcs_core::{ConstraintId, DetMap, EntityId, VarId};
use ogcs_model::Model;

use crate::subsystem::{Subsystem, SubsystemKind};

/// Разделить модель на плоские и пространственные подсистемы.
/// Split the model into planar and spatial subsystems.
///
/// # Математика / Math
/// `MATH.md` §14: сначала компоненты связности внутри каждой рабочей плоскости,
/// затем остаток 3D; ограничения между плоскостями уходят в пространственную часть.
/// `MATH.md` §14: first connected components inside each workplane, then the 3D
/// remainder; cross-plane constraints go to the spatial part.
///
/// # Единицы / Units
/// Безразмерные идентификаторы. / Dimensionless identifiers.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: несогласованные элементы пропускаются, строгая проверка
/// выполняется в `structural_decompose` (там она типизирована).
/// Returns no errors: inconsistent items are skipped; strict validation lives in
/// `structural_decompose` (where it is typed).
pub fn split_workplanes(m: &Model) -> (Vec<Subsystem>, Vec<Subsystem>) {
    // Индекс сущностей берётся из общей инцидентности модели; при
    // несогласованной модели (висячая ссылка) используется прежний обход.
    // The entity index comes from the shared model incidence; for an
    // inconsistent model (dangling reference) the previous scan is used.
    let layout = m.layout();
    let (entities, index) = match crate::structural::incidence(m, &layout) {
        Ok(inc) => (inc.entities, inc.ent_index),
        Err(_) => {
            let entities: Vec<EntityId> = m.entity_ids().collect();
            let mut index: DetMap<EntityId, u32> = DetMap::new();
            for (i, &e) in entities.iter().enumerate() {
                index.insert(e, i as u32);
            }
            (entities, index)
        }
    };

    let mut group_ids: DetMap<Option<EntityId>, u32> = DetMap::new();
    let mut group_key: Vec<Option<EntityId>> = Vec::new();
    let mut group_of: Vec<u32> = Vec::with_capacity(entities.len());
    for &e in &entities {
        let key = m.workplane_of(e);
        let gid = match group_ids.get(&key) {
            Some(&g) => g,
            None => {
                let g = group_key.len() as u32;
                group_ids.insert(key, g);
                group_key.push(key);
                g
            }
        };
        group_of.push(gid);
    }

    let n_groups = group_key.len();
    let mut group_ents: Vec<Vec<u32>> = vec![Vec::new(); n_groups];
    for (i, &g) in group_of.iter().enumerate() {
        if let Some(list) = group_ents.get_mut(g as usize) {
            list.push(i as u32);
        }
    }
    let mut group_cons: Vec<Vec<(ConstraintId, Vec<u32>)>> = vec![Vec::new(); n_groups];
    let mut cross: Vec<(ConstraintId, Vec<u32>)> = Vec::new();

    for cid in m.constraint_ids() {
        let c = match m.constraint(cid) {
            Some(c) => c,
            None => continue,
        };
        let mut es: Vec<u32> = Vec::new();
        let mut gid: Option<u32> = None;
        let mut same = true;
        for &e in c.entities() {
            let i = match index.get(&e) {
                Some(&i) => i,
                None => {
                    same = false;
                    break;
                }
            };
            es.push(i);
            let g = match group_of.get(i as usize) {
                Some(&g) => g,
                None => {
                    same = false;
                    break;
                }
            };
            match gid {
                None => gid = Some(g),
                Some(prev) if prev == g => {}
                _ => same = false,
            }
        }
        es.sort();
        es.dedup();
        if same {
            if let Some(g) = gid {
                if let Some(list) = group_cons.get_mut(g as usize) {
                    list.push((cid, es));
                }
                continue;
            }
        }
        cross.push((cid, es));
    }

    let mut twod = Vec::new();
    let mut threed = Vec::new();
    let mut next_id: u32 = 0;
    for (g, ents) in group_ents.iter().enumerate() {
        if ents.is_empty() {
            continue;
        }
        let cons = match group_cons.get(g) {
            Some(c) => c,
            None => continue,
        };
        let con_ents: Vec<Vec<u32>> = cons.iter().map(|(_, es)| es.clone()).collect();
        let comps = crate::structural::entity_components(entities.len(), &con_ents);
        let planar = matches!(group_key.get(g), Some(Some(_)));
        for comp in comps {
            if comp.is_empty() || !contains_all(ents, &comp) {
                continue;
            }
            let mut eqs = Vec::new();
            for (cid, es) in cons {
                if es.iter().all(|e| comp.binary_search(e).is_ok()) {
                    eqs.push(*cid);
                }
            }
            let vars = collect_vars(m, &entities, &comp);
            let kind = if planar {
                SubsystemKind::Sketch2D
            } else {
                SubsystemKind::Numeric
            };
            let sub = Subsystem {
                id: next_id,
                kind,
                outputs: vars.clone(),
                vars,
                eqs,
                inputs: Vec::new(),
            };
            next_id = next_id.saturating_add(1);
            if planar {
                twod.push(sub);
            } else {
                threed.push(sub);
            }
        }
    }

    if !cross.is_empty() {
        let mut all: Vec<u32> = Vec::new();
        let mut eqs = Vec::new();
        for (cid, es) in &cross {
            eqs.push(*cid);
            all.extend_from_slice(es);
        }
        all.sort();
        all.dedup();
        let vars = collect_vars(m, &entities, &all);
        threed.push(Subsystem {
            id: next_id,
            kind: SubsystemKind::Numeric,
            outputs: vars.clone(),
            vars,
            eqs,
            inputs: Vec::new(),
        });
    }
    (twod, threed)
}

/// Все ли элементы `part` входят в `set` (оба отсортированы).
/// Whether all elements of `part` belong to `set` (both sorted).
fn contains_all(set: &[u32], part: &[u32]) -> bool {
    part.iter().all(|e| set.binary_search(e).is_ok())
}

/// Переменные сущностей без повторов, в порядке возрастания индекса.
/// Variables of entities without duplicates, in ascending index order.
fn collect_vars(m: &Model, entities: &[EntityId], comp: &[u32]) -> Vec<VarId> {
    let mut seen: DetMap<VarId, ()> = DetMap::new();
    let mut vars = Vec::new();
    for &i in comp {
        let e = match entities.get(i as usize) {
            Some(&e) => e,
            None => continue,
        };
        for &v in m.vars_of(e) {
            if seen.insert(v, ()).is_none() {
                vars.push(v);
            }
        }
    }
    vars
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn containment_uses_sorted_sets() {
        let set = vec![0u32, 2, 4];
        assert!(contains_all(&set, &[0, 4]));
        assert!(!contains_all(&set, &[1]));
        assert!(contains_all(&set, &[]));
    }
}
