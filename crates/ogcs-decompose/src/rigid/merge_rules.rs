// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/rigid/merge_rules.rs
// Назначение: правила жёсткого слияния кластеров по общим сущностям.
// Purpose   : rules of rigid cluster merging by shared entities.
//
// Математика: MATH.md §14 (две общие точки → жёстко; точка + угол → жёстко; одна точка → вращение)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{DetMap, EntityId, Ids};

use crate::cluster::RigidCluster;

/// Попытка слияния двух кластеров по общим сущностям.
/// Attempt to merge two clusters by shared entities.
///
/// # Математика / Math
/// `MATH.md` §14: две общие точки → жёсткое объединение; общая точка при
/// зафиксированной ориентации (`placement`) → жёсткое; одна общая точка без
/// фиксации → остаётся 1 вращательная DOF; нет общих точек → `None`.
/// `MATH.md` §14: two shared points → rigid union; a shared point with a fixed
/// orientation (`placement`) → rigid; one shared point without fixation → one
/// rotational DOF remains; no shared points → `None`.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок нет: неподходящая пара даёт `None`.
/// No errors: an unsuitable pair yields `None`.
pub fn try_merge(
    a: &RigidCluster,
    b: &RigidCluster,
    shared: &[EntityId],
) -> Option<RigidCluster> {
    if a.entities.is_empty() || b.entities.is_empty() || shared.is_empty() {
        return None;
    }
    let mut distinct: DetMap<EntityId, ()> = DetMap::new();
    for &e in shared {
        distinct.insert(e, ());
    }
    let n_shared = distinct.len();
    let fixed_angle = a.placement.is_some() || b.placement.is_some();
    let rigid = n_shared >= 2 || fixed_angle;

    let mut seen: DetMap<EntityId, ()> = DetMap::new();
    let mut entities = Ids::new();
    for cluster in [a, b] {
        for &e in cluster.entities.iter() {
            if !seen.contains_key(&e) {
                seen.insert(e, ());
                entities.push(e);
            }
        }
    }
    let placement = match a.placement.clone() {
        Some(p) => Some(p),
        None => b.placement.clone(),
    };
    Some(RigidCluster {
        entities,
        internal_dof: if rigid { 0 } else { 1 },
        placement,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn empty_cluster() -> RigidCluster {
        RigidCluster {
            entities: Ids::new(),
            internal_dof: 0,
            placement: None,
        }
    }

    #[test]
    fn empty_clusters_do_not_merge() {
        let a = empty_cluster();
        let b = empty_cluster();
        assert!(try_merge(&a, &b, &[]).is_none());
    }
}
