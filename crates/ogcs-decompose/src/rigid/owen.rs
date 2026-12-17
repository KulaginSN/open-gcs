// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/rigid/owen.rs
// Назначение: нисходящая декомпозиция Оуэна (итеративная, без рекурсии).
// Purpose   : Owen's top-down decomposition (iterative, recursion-free).
//
// Математика: MATH.md §14 (треугольная декомпозиция Оуэна), §13 (точки сочленения)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: классический случай Оуэна — три кластера, попарно пересекающиеся
// по одной точке. Здесь распознаётся «звёздный» случай (одна общая точка
// сочленения, три ветви); прочие разбиения оформляются как `Cluster`,
// неразложимые блоки — как `Cluster` из листьев (численный решатель).
// Assumption: the classic Owen case is three clusters pairwise sharing one point.
// Here the "star" case is recognised (one articulation point, three branches);
// other splits become `Cluster`, irreducible blocks become `Cluster` of leaves
// (handled numerically).

use ogcs_core::{DetMap, EntityId, Error, Result};
use ogcs_model::Model;

use crate::structural::model_graph_incidence;
use crate::subsystem::{ref_at, ref_mut_at};

/// Узел дерева декомпозиции Оуэна. / Node of Owen's decomposition tree.
///
/// # Математика / Math
/// `MATH.md` §14: `Triangle` — три кластера с общими точками, `Cluster` — набор
/// подкластеров, `Leaf` — одна сущность.
/// `MATH.md` §14: `Triangle` — three clusters with shared points, `Cluster` — a set
/// of subclusters, `Leaf` — a single entity.
pub enum OwenNode {
    /// Три ветви треугольной декомпозиции. / Three branches of a triangular decomposition.
    Triangle(Box<OwenNode>, Box<OwenNode>, Box<OwenNode>),
    /// Набор подкластеров. / A set of subclusters.
    Cluster(Vec<OwenNode>),
    /// Одна сущность. / A single entity.
    Leaf(EntityId),
}

///_KIND: лист. / _KIND: leaf._
const KIND_LEAF: u8 = 0;
/// Вид узла: кластер. / Node kind: cluster.
const KIND_CLUSTER: u8 = 1;
/// Вид узла: треугольник. / Node kind: triangle.
const KIND_TRIANGLE: u8 = 2;
/// Признак «нет родителя». / "No parent" marker.
const NO_PARENT: u32 = u32::MAX;

/// Нисходящая декомпозиция Оуэна по графу ограничений.
/// Owen's top-down decomposition over the constraint graph.
///
/// # Математика / Math
/// `MATH.md` §14: рекурсивное разбиение на кластеры; здесь — итеративный
/// эквивалент с ареной узлов и явным стеком работ.
/// `MATH.md` §14: recursive splitting into clusters; here — an iterative
/// equivalent with a node arena and an explicit work stack.
///
/// # Единицы / Units
/// Безразмерные идентификаторы. / Dimensionless identifiers.
///
/// # Ошибки / Errors
/// `InvalidModel` — рассогласование графа. / `InvalidModel` — graph inconsistency.
///
/// # Сложность / Complexity
/// O(V+E) на точки сочленения, O(V·(V+E)) в худшем случае; без рекурсии.
/// O(V+E) for articulation points, O(V·(V+E)) worst case; no recursion.
pub fn owen_decompose(m: &Model) -> Result<OwenNode> {
    let gi = model_graph_incidence(m)?;
    let n = gi.entities.len();
    if n == 0 {
        return Ok(OwenNode::Cluster(Vec::new()));
    }
    let adj = entity_adjacency(n, &gi.con_entities);
    let mut scratch = Scratch::new(n);

    let all: Vec<u32> = (0..n as u32).collect();
    let comps = components_in_set(&all, &adj, &mut scratch)?;

    let mut arena: Vec<RawNode> = vec![RawNode {
        kind: KIND_CLUSTER,
        entity: 0,
        children: Vec::new(),
    }];
    let mut work: Vec<(u32, Vec<u32>)> = Vec::new();
    for (i, comp) in comps.iter().enumerate() {
        let slot = arena.len() as u32;
        arena.push(RawNode {
            kind: KIND_CLUSTER,
            entity: 0,
            children: Vec::new(),
        });
        if let Some(root) = arena.get_mut(0) {
            root.children.push(slot);
        }
        work.push((slot, comp.clone()));
        let _ = i;
    }

    let limit = n.saturating_mul(2).saturating_add(1);
    let mut steps = 0usize;
    while let Some((slot, set)) = work.pop() {
        steps = steps.saturating_add(1);
        if steps > limit {
            return Err(Error::InvalidModel("decompose: owen iteration limit"));
        }
        if set.len() == 1 {
            let e = match set.first() {
                Some(&e) => e,
                None => return Err(Error::InvalidModel("decompose: empty owen set")),
            };
            let node = ref_mut_at(&mut arena, slot as usize)?;
            node.kind = KIND_LEAF;
            node.entity = e;
            continue;
        }
        let inner = components_in_set(&set, &adj, &mut scratch)?;
        if inner.len() > 1 {
            expand_children(&mut arena, &mut work, slot, KIND_CLUSTER, inner)?;
            continue;
        }
        let arts = articulation_points(&set, &adj, &mut scratch)?;
        let chosen = arts.first().copied();
        match chosen {
            Some(v) => {
                let rest: Vec<u32> = set.iter().copied().filter(|&x| x != v).collect();
                let mut parts = components_in_set(&rest, &adj, &mut scratch)?;
                if parts.len() < 2 {
                    leaves(&mut arena, slot, &set)?;
                    continue;
                }
                for p in parts.iter_mut() {
                    p.push(v);
                    p.sort();
                }
                parts.sort_by(|a, b| a.first().cmp(&b.first()));
                let kind = if parts.len() == 3 {
                    KIND_TRIANGLE
                } else {
                    KIND_CLUSTER
                };
                expand_children(&mut arena, &mut work, slot, kind, parts)?;
            }
            None => leaves(&mut arena, slot, &set)?,
        }
    }

    build_tree(&arena, &gi.entities)
}

/// Сырой узел арены. / Raw arena node.
struct RawNode {
    kind: u8,
    entity: u32,
    children: Vec<u32>,
}

/// Переиспользуемые буферы обходов (ноль аллокаций в циклах).
/// Reusable traversal buffers (zero allocations inside loops).
struct Scratch {
    member: Vec<u32>,
    member_epoch: u32,
    visit: Vec<u32>,
    visit_epoch: u32,
    disc: Vec<u32>,
    low: Vec<u32>,
    parent: Vec<u32>,
    child: Vec<u32>,
    queue: Vec<u32>,
    frames: Vec<(u32, usize)>,
}

impl Scratch {
    fn new(n: usize) -> Self {
        Self {
            member: vec![0; n],
            member_epoch: 0,
            visit: vec![0; n],
            visit_epoch: 0,
            disc: vec![0; n],
            low: vec![0; n],
            parent: vec![NO_PARENT; n],
            child: vec![0; n],
            queue: Vec::with_capacity(n),
            frames: Vec::with_capacity(n),
        }
    }

    fn set_member(&mut self, set: &[u32]) {
        self.member_epoch = self.member_epoch.wrapping_add(1);
        if self.member_epoch == 0 {
            for m in self.member.iter_mut() {
                *m = 0;
            }
            self.member_epoch = 1;
        }
        for &v in set {
            if let Some(m) = self.member.get_mut(v as usize) {
                *m = self.member_epoch;
            }
        }
    }

    fn is_member(&self, v: u32) -> bool {
        match self.member.get(v as usize) {
            Some(&m) => m == self.member_epoch,
            None => false,
        }
    }

    fn new_visit(&mut self) {
        self.visit_epoch = self.visit_epoch.wrapping_add(1);
        if self.visit_epoch == 0 {
            for m in self.visit.iter_mut() {
                *m = 0;
            }
            self.visit_epoch = 1;
        }
    }

    fn visited(&self, v: u32) -> bool {
        match self.visit.get(v as usize) {
            Some(&m) => m == self.visit_epoch,
            None => true,
        }
    }

    fn mark_visited(&mut self, v: u32) {
        if let Some(m) = self.visit.get_mut(v as usize) {
            *m = self.visit_epoch;
        }
    }
}

/// Список соседей сущности через ограничения (без построения клик).
/// Entity neighbours via constraints (no clique materialisation).
fn entity_adjacency(n: usize, con_entities: &[Vec<u32>]) -> Vec<Vec<u32>> {
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n];
    for es in con_entities {
        for (i, &a) in es.iter().enumerate() {
            for &b in es.iter().skip(i.saturating_add(1)) {
                if let Some(l) = adj.get_mut(a as usize) {
                    l.push(b);
                }
                if let Some(l) = adj.get_mut(b as usize) {
                    l.push(a);
                }
            }
        }
    }
    for l in adj.iter_mut() {
        l.sort();
        l.dedup();
    }
    adj
}

/// Компоненты связности внутри множества (BFS, итеративно).
/// Connected components inside a set (BFS, iterative).
fn components_in_set(
    set: &[u32],
    adj: &[Vec<u32>],
    s: &mut Scratch,
) -> Result<Vec<Vec<u32>>> {
    s.set_member(set);
    s.new_visit();
    let mut out: Vec<Vec<u32>> = Vec::new();
    for &start in set {
        if s.visited(start) {
            continue;
        }
        s.mark_visited(start);
        s.queue.clear();
        s.queue.push(start);
        let mut comp = Vec::new();
        let mut head = 0usize;
        while head < s.queue.len() {
            let v = match s.queue.get(head) {
                Some(&v) => v,
                None => break,
            };
            head = head.saturating_add(1);
            comp.push(v);
            let deg = ref_at(adj, v as usize)?.len();
            for k in 0..deg {
                let w = match adj.get(v as usize).and_then(|l| l.get(k)) {
                    Some(&w) => w,
                    None => break,
                };
                if s.is_member(w) && !s.visited(w) {
                    s.mark_visited(w);
                    s.queue.push(w);
                }
            }
        }
        comp.sort();
        out.push(comp);
    }
    out.sort_by(|a, b| a.first().cmp(&b.first()));
    Ok(out)
}

/// Точки сочленения внутри множества (итеративный DFS Тарьяна).
/// Articulation points inside a set (iterative Tarjan DFS).
///
/// # Математика / Math
/// `MATH.md` §13: точки сочленения — iterative DFS, O(V+E).
/// `MATH.md` §13: articulation points — iterative DFS, O(V+E).
fn articulation_points(set: &[u32], adj: &[Vec<u32>], s: &mut Scratch) -> Result<Vec<u32>> {
    s.set_member(set);
    for &v in set {
        if let Some(d) = s.disc.get_mut(v as usize) {
            *d = 0;
        }
        if let Some(l) = s.low.get_mut(v as usize) {
            *l = 0;
        }
        if let Some(p) = s.parent.get_mut(v as usize) {
            *p = NO_PARENT;
        }
        if let Some(c) = s.child.get_mut(v as usize) {
            *c = 0;
        }
    }
    let mut art: DetMap<u32, ()> = DetMap::new();
    let mut timer: u32 = 1;
    for &root in set {
        if s.disc.get(root as usize).copied().unwrap_or(0) != 0 {
            continue;
        }
        if let Some(d) = s.disc.get_mut(root as usize) {
            *d = timer;
        }
        if let Some(l) = s.low.get_mut(root as usize) {
            *l = timer;
        }
        timer = timer.saturating_add(1);
        s.frames.clear();
        s.frames.push((root, 0));
        while !s.frames.is_empty() {
            let top = s.frames.len().saturating_sub(1);
            let (v, pos) = match s.frames.get(top) {
                Some(&f) => f,
                None => break,
            };
            let deg = ref_at(adj, v as usize)?.len();
            let mut next = None;
            let mut k = pos;
            while k < deg {
                let w = match adj.get(v as usize).and_then(|l| l.get(k)) {
                    Some(&w) => w,
                    None => break,
                };
                k = k.saturating_add(1);
                if s.is_member(w) {
                    next = Some(w);
                    break;
                }
            }
            if let Some(frame) = s.frames.get_mut(top) {
                frame.1 = k;
            }
            match next {
                Some(w) => {
                    let dw = s.disc.get(w as usize).copied().unwrap_or(0);
                    if dw == 0 {
                        if let Some(p) = s.parent.get_mut(w as usize) {
                            *p = v;
                        }
                        if let Some(c) = s.child.get_mut(v as usize) {
                            *c = c.saturating_add(1);
                        }
                        if let Some(d) = s.disc.get_mut(w as usize) {
                            *d = timer;
                        }
                        if let Some(l) = s.low.get_mut(w as usize) {
                            *l = timer;
                        }
                        timer = timer.saturating_add(1);
                        s.frames.push((w, 0));
                    } else {
                        let pv = s.parent.get(v as usize).copied().unwrap_or(NO_PARENT);
                        if w != pv {
                            let lv = s.low.get(v as usize).copied().unwrap_or(0);
                            if dw < lv {
                                if let Some(l) = s.low.get_mut(v as usize) {
                                    *l = dw;
                                }
                            }
                        }
                    }
                }
                None => {
                    s.frames.pop();
                    let pv = s.parent.get(v as usize).copied().unwrap_or(NO_PARENT);
                    if pv == NO_PARENT {
                        let c = s.child.get(v as usize).copied().unwrap_or(0);
                        if c >= 2 {
                            art.insert(v, ());
                        }
                    } else {
                        let lv = s.low.get(v as usize).copied().unwrap_or(0);
                        let lp = s.low.get(pv as usize).copied().unwrap_or(0);
                        if lv < lp {
                            if let Some(l) = s.low.get_mut(pv as usize) {
                                *l = lv;
                            }
                        }
                        let dp = s.disc.get(pv as usize).copied().unwrap_or(0);
                        let pp = s.parent.get(pv as usize).copied().unwrap_or(NO_PARENT);
                        if pp != NO_PARENT && lv >= dp {
                            art.insert(pv, ());
                        }
                    }
                }
            }
        }
    }
    let mut out: Vec<u32> = Vec::new();
    for (&v, _) in art.iter() {
        out.push(v);
    }
    out.sort();
    Ok(out)
}

/// Создать дочерние слоты и задания на раскрытие.
/// Create child slots and expansion tasks.
fn expand_children(
    arena: &mut Vec<RawNode>,
    work: &mut Vec<(u32, Vec<u32>)>,
    slot: u32,
    kind: u8,
    parts: Vec<Vec<u32>>,
) -> Result<()> {
    let mut children = Vec::with_capacity(parts.len());
    for _part in parts.iter() {
        let id = arena.len() as u32;
        arena.push(RawNode {
            kind: KIND_CLUSTER,
            entity: 0,
            children: Vec::new(),
        });
        children.push(id);
    }
    {
        let node = ref_mut_at(arena, slot as usize)?;
        node.kind = kind;
        node.children = children;
    }
    for (i, part) in parts.into_iter().enumerate() {
        let id = match ref_at(arena, slot as usize)?.children.get(i) {
            Some(&id) => id,
            None => return Err(Error::InvalidModel("decompose: owen child missing")),
        };
        work.push((id, part));
    }
    Ok(())
}

/// Неразложимый блок: кластер из листьев.
/// Irreducible block: a cluster of leaves.
fn leaves(arena: &mut Vec<RawNode>, slot: u32, set: &[u32]) -> Result<()> {
    let mut children = Vec::with_capacity(set.len());
    for &e in set {
        let id = arena.len() as u32;
        arena.push(RawNode {
            kind: KIND_LEAF,
            entity: e,
            children: Vec::new(),
        });
        children.push(id);
    }
    let node = ref_mut_at(arena, slot as usize)?;
    node.kind = KIND_CLUSTER;
    node.children = children;
    Ok(())
}

/// Сборка дерева из арены в обратном порядке индексов (без рекурсии).
/// Tree assembly from the arena in reverse index order (no recursion).
fn build_tree(arena: &[RawNode], entities: &[EntityId]) -> Result<OwenNode> {
    let mut built: Vec<Option<OwenNode>> = Vec::with_capacity(arena.len());
    for _ in 0..arena.len() {
        built.push(None);
    }
    let mut i = arena.len();
    while i > 0 {
        i = i.saturating_sub(1);
        let raw = ref_at(arena, i)?;
        let node = match raw.kind {
            KIND_LEAF => OwenNode::Leaf(*ref_at(entities, raw.entity as usize)?),
            KIND_TRIANGLE => {
                let mut kids = Vec::with_capacity(3);
                for &c in &raw.children {
                    if let Some(slot) = built.get_mut(c as usize) {
                        if let Some(n) = slot.take() {
                            kids.push(n);
                        }
                    }
                }
                let mut it = kids.into_iter();
                match (it.next(), it.next(), it.next()) {
                    (Some(a), Some(b), Some(c)) => {
                        OwenNode::Triangle(Box::new(a), Box::new(b), Box::new(c))
                    }
                    _ => return Err(Error::InvalidModel("decompose: owen triangle arity")),
                }
            }
            _ => {
                let mut kids = Vec::with_capacity(raw.children.len());
                for &c in &raw.children {
                    if let Some(slot) = built.get_mut(c as usize) {
                        if let Some(n) = slot.take() {
                            kids.push(n);
                        }
                    }
                }
                OwenNode::Cluster(kids)
            }
        };
        if let Some(slot) = built.get_mut(i) {
            *slot = Some(node);
        }
    }
    match built.first_mut().and_then(|s| s.take()) {
        Some(n) => Ok(n),
        None => Err(Error::InvalidModel("decompose: owen root missing")),
    }
}

/// Служебный доступ к union-find для тестов согласованности.
/// Internal union-find access for consistency tests.
#[cfg(test)]
fn uf_root(parent: &mut [u32], v: u32) -> u32 {
    crate::structural::uf_find(parent, v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adjacency_is_symmetric() {
        let adj = entity_adjacency(3, &[vec![0u32, 1, 2]]);
        assert_eq!(adj[0], vec![1, 2]);
        assert_eq!(adj[1], vec![0, 2]);
        assert_eq!(adj[2], vec![0, 1]);
    }

    #[test]
    fn star_center_is_articulation() {
        let adj = entity_adjacency(4, &[vec![0u32, 1], vec![0, 2], vec![0, 3]]);
        let mut s = Scratch::new(4);
        let set = vec![0u32, 1, 2, 3];
        let arts = articulation_points(&set, &adj, &mut s).unwrap();
        assert_eq!(arts, vec![0]);
        let rest = vec![1u32, 2, 3];
        let parts = components_in_set(&rest, &adj, &mut s).unwrap();
        assert_eq!(parts.len(), 3);
    }

    #[test]
    fn triangle_has_no_articulation() {
        let adj = entity_adjacency(3, &[vec![0u32, 1], vec![1, 2], vec![0, 2]]);
        let mut s = Scratch::new(3);
        let arts = articulation_points(&vec![0u32, 1, 2], &adj, &mut s).unwrap();
        assert!(arts.is_empty());
    }

    #[test]
    fn arena_builds_leaf_and_cluster_without_recursion() {
        let entities: Vec<EntityId> = Vec::new();
        let arena = vec![RawNode {
            kind: KIND_CLUSTER,
            entity: 0,
            children: Vec::new(),
        }];
        let node = build_tree(&arena, &entities).unwrap();
        assert!(matches!(node, OwenNode::Cluster(v) if v.is_empty()));
        let mut parent = vec![0u32, 0, 2];
        assert_eq!(uf_root(&mut parent, 1), 0);
    }
}
