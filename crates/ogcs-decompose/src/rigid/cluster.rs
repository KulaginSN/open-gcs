// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/rigid/cluster.rs
// Назначение: жёсткий кластер и лес кластеров (union-find по сущностям).
// Purpose   : rigid cluster and cluster forest (union-find over entities).
//
// Математика: MATH.md §14 (слияние кластеров), §13 (union-find)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения: `Ids::{new, push, iter, len, is_empty}`; `Transform3: Clone`.
// Assumptions: `Ids::{new, push, iter, len, is_empty}`; `Transform3: Clone`.

use ogcs_core::{DetMap, EntityId, Ids};
use ogcs_math::Transform3;

/// Жёсткий кластер: набор сущностей с неизменной внутренней геометрией.
/// Rigid cluster: a set of entities with fixed internal geometry.
///
/// # Математика / Math
/// `MATH.md` §14: кластер имеет 3 DOF размещения в 2D и 6 в 3D;
/// `internal_dof` — остаточные внутренние свободы (0 — полностью жёсткий).
/// `MATH.md` §14: a cluster has 3 placement DOF in 2D and 6 in 3D;
/// `internal_dof` are residual internal freedoms (0 — fully rigid).
///
/// # Единицы / Units
/// Размещение — безразмерное преобразование модели.
/// Placement — dimensionless model transform.
#[derive(Clone)]
pub struct RigidCluster {
    /// Сущности кластера; пустой список — поглощённый (некорневой) кластер.
    /// Entities of the cluster; an empty list marks an absorbed (non-root) cluster.
    pub entities: Ids,
    /// Остаточные внутренние DOF. / Residual internal DOF.
    pub internal_dof: u8,
    /// Известное размещение, если кластер уже поставлен.
    /// Known placement, if the cluster is already placed.
    pub placement: Option<Transform3>,
}

/// Лес кластеров: union-find со сжатием пути и слиянием по рангу.
/// Cluster forest: union-find with path compression and union by rank.
///
/// # Математика / Math
/// `MATH.md` §13: компоненты — union-find; обход итеративный.
/// `MATH.md` §13: components — union-find; traversal is iterative.
///
/// # Ошибки / Errors
/// Методы не возвращают ошибок: неизвестная сущность создаёт одиночный кластер.
/// Methods return no errors: an unknown entity creates a singleton cluster.
pub struct ClusterForest {
    clusters: Vec<RigidCluster>,
    parent: Vec<u32>,
    rank: Vec<u32>,
    index: DetMap<EntityId, u32>,
}

impl Default for ClusterForest {
    /// Пустой лес. / Empty forest.
    fn default() -> Self {
        Self {
            clusters: Vec::new(),
            parent: Vec::new(),
            rank: Vec::new(),
            index: DetMap::new(),
        }
    }
}

impl ClusterForest {
    /// Корень кластера сущности; неизвестная сущность создаёт новый кластер.
    /// Root of an entity's cluster; an unknown entity creates a new cluster.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: одиночная сущность считается жёсткой (`internal_dof = 0`).
    /// `MATH.md` §14: a single entity is treated as rigid (`internal_dof = 0`).
    pub fn find(&mut self, e: EntityId) -> u32 {
        if let Some(&i) = self.index.get(&e) {
            let r = crate::structural::uf_find(&mut self.parent, i);
            return r;
        }
        let id = self.clusters.len() as u32;
        let mut entities = Ids::new();
        entities.push(e);
        self.clusters.push(RigidCluster {
            entities,
            internal_dof: 0,
            placement: None,
        });
        self.parent.push(id);
        self.rank.push(0);
        self.index.insert(e, id);
        id
    }

    /// Объединить два кластера, вернуть корень объединённого.
    /// Merge two clusters, return the root of the merged one.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: слияние сохраняет максимум внутренних DOF;
    /// правила жёсткого слияния — в `merge_rules::try_merge`.
    /// `MATH.md` §14: merging keeps the maximum of internal DOF;
    /// rigid merge rules live in `merge_rules::try_merge`.
    ///
    /// # Ошибки / Errors
    /// Некорректные индексы игнорируются, возвращается доступный корень.
    /// Invalid indices are ignored, an available root is returned.
    pub fn merge(&mut self, a: u32, b: u32) -> u32 {
        let n = self.clusters.len() as u32;
        let va = a < n;
        let vb = b < n;
        if !va && !vb {
            return a;
        }
        if !va {
            return crate::structural::uf_find(&mut self.parent, b);
        }
        if !vb {
            return crate::structural::uf_find(&mut self.parent, a);
        }
        let ra = crate::structural::uf_find(&mut self.parent, a);
        let rb = crate::structural::uf_find(&mut self.parent, b);
        if ra == rb {
            return ra;
        }
        let rank_a = self.rank.get(ra as usize).copied().unwrap_or(0);
        let rank_b = self.rank.get(rb as usize).copied().unwrap_or(0);
        let (root, absorbed) = if rank_a >= rank_b { (ra, rb) } else { (rb, ra) };
        if rank_a == rank_b {
            if let Some(r) = self.rank.get_mut(root as usize) {
                *r = r.saturating_add(1);
            }
        }

        let mut seen: DetMap<EntityId, ()> = DetMap::new();
        let mut merged = Ids::new();
        let mut dof = 0u8;
        let mut placement = None;
        for idx in [root, absorbed] {
            if let Some(c) = self.clusters.get(idx as usize) {
                for &e in c.entities.iter() {
                    if !seen.contains_key(&e) {
                        seen.insert(e, ());
                        merged.push(e);
                        self.index.insert(e, root);
                    }
                }
                dof = dof.max(c.internal_dof);
                if placement.is_none() {
                    placement = c.placement.clone();
                }
            }
        }
        if let Some(c) = self.clusters.get_mut(root as usize) {
            c.entities = merged;
            c.internal_dof = dof;
            c.placement = placement;
        }
        if let Some(c) = self.clusters.get_mut(absorbed as usize) {
            c.entities = Ids::new();
        }
        if let Some(p) = self.parent.get_mut(absorbed as usize) {
            *p = root;
        }
        root
    }

    /// Все слоты кластеров; поглощённые имеют пустой список сущностей.
    /// All cluster slots; absorbed ones have an empty entity list.
    pub fn clusters(&self) -> &[RigidCluster] {
        &self.clusters
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_forest_has_no_clusters() {
        let f = ClusterForest::default();
        assert!(f.clusters().is_empty());
    }

    #[test]
    fn merge_of_unknown_indices_is_stable() {
        let mut f = ClusterForest::default();
        assert_eq!(f.merge(0, 1), 0);
        assert!(f.clusters().is_empty());
    }
}
