// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/hierarchy.rs
// Назначение: дерево компонентов сборки — жёсткие и гибкие подсборки.
// Purpose   : the assembly component tree — rigid and flexible sub-assemblies.
//
// Математика: MATH.md §13 (итеративный обход дерева, O(V+E))
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::{BodyId, DetMap};

/// Вид подсборки. / Sub-assembly kind.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: enumeration.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SubAssemblyKind {
    /// Жёсткая: тела движутся как одно целое. / Rigid: bodies move as one.
    Rigid,
    /// Гибкая: внутренние DOF решаются на месте. / Flexible: inner DOFs solved in place.
    Flexible,
}

/// Узел дерева компонентов. / A component-tree node.
#[derive(Debug, Clone)]
struct Node {
    /// Идентификатор тела. / Body identifier.
    id: BodyId,
    /// Индекс родителя (`None` — корень). / Parent index (`None` for the root).
    parent: Option<usize>,
    /// Индексы детей в порядке добавления. / Child indices in insertion order.
    children: Vec<usize>,
    /// Вид подсборки. / Sub-assembly kind.
    kind: SubAssemblyKind,
}

/// Дерево компонентов сборки (минимальное работоспособное определение, D-018).
/// The assembly component tree (minimal workable definition, D-018).
///
/// # Детерминизм / Determinism
/// Узлы хранятся в порядке добавления; дети — в порядке добавления; карта
/// `BodyId → индекс` — `DetMap`. Обход `flatten` итеративный (без рекурсии).
/// Nodes are kept in insertion order; children in insertion order; the
/// `BodyId → index` map is a `DetMap`. The `flatten` walk is iterative (no recursion).
#[derive(Debug, Clone, Default)]
pub struct ComponentTree {
    /// Узлы в порядке добавления. / Nodes in insertion order.
    nodes: Vec<Node>,
    /// Карта идентификатор → индекс узла. / Identifier → node index map.
    index: DetMap<BodyId, usize>,
}

impl ComponentTree {
    /// Пустое дерево. / An empty tree.
    pub fn new() -> Self {
        Self::default()
    }

    /// Добавляет тело под родителем; `parent == None` создаёт корень.
    /// Adds a body under a parent; `parent == None` creates a root.
    ///
    /// Повторное добавление того же `BodyId` игнорируется (возвращается `false`).
    /// Re-adding the same `BodyId` is ignored (returns `false`).
    pub fn add(&mut self, id: BodyId, parent: Option<BodyId>, kind: SubAssemblyKind) -> bool {
        if self.index.contains_key(&id) {
            return false;
        }
        let parent_idx = match parent {
            Some(p) => match self.index.get(&p) {
                Some(&i) => Some(i),
                None => return false,
            },
            None => None,
        };
        let idx = self.nodes.len();
        self.nodes.push(Node {
            id,
            parent: parent_idx,
            children: Vec::new(),
            kind,
        });
        self.index.insert(id, idx);
        if let Some(pi) = parent_idx {
            if let Some(pnode) = self.nodes.get_mut(pi) {
                pnode.children.push(idx);
            }
        }
        true
    }

    /// Гибкая ли подсборка с данным телом; неизвестный ID → `false`.
    /// Whether the sub-assembly of this body is flexible; an unknown ID yields `false`.
    pub fn is_flexible(&self, id: BodyId) -> bool {
        match self.index.get(&id) {
            Some(&i) => self
                .nodes
                .get(i)
                .is_some_and(|n| n.kind == SubAssemblyKind::Flexible),
            None => false,
        }
    }

    /// Разворачивает дерево в список тел (прямой порядок обхода от корней).
    /// Flattens the tree into a body list (pre-order walk from the roots).
    ///
    /// # Математика / Math
    /// `MATH.md` §13: итеративный DFS явным стеком, O(V+E), без рекурсии.
    /// `MATH.md` §13: iterative DFS with an explicit stack, O(V+E), no recursion.
    ///
    /// # Детерминизм / Determinism
    /// Корни и дети обходятся в порядке возрастания индексов узлов.
    /// Roots and children are visited in ascending node-index order.
    pub fn flatten(&self) -> Vec<BodyId> {
        let mut out: Vec<BodyId> = Vec::new();
        let mut stack: Vec<usize> = Vec::new();
        // Корни в обратном порядке, чтобы стек выдавал их по возрастанию.
        // Roots in reverse so the stack yields them in ascending order.
        for (i, node) in self.nodes.iter().enumerate().rev() {
            if node.parent.is_none() {
                stack.push(i);
            }
        }
        while let Some(i) = stack.pop() {
            let Some(node) = self.nodes.get(i) else {
                continue;
            };
            out.push(node.id);
            for &c in node.children.iter().rev() {
                stack.push(c);
            }
        }
        out
    }

    /// Число узлов дерева. / Number of tree nodes.
    #[inline]
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Пусто ли дерево. / Whether the tree is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::{ComponentTree, SubAssemblyKind};
    use ogcs_core::{Arena, BodyId, BodyTag};

    fn ids(n: usize) -> Vec<BodyId> {
        let mut a: Arena<BodyTag> = Arena::new();
        (0..n).map(|_| a.insert(BodyTag)).collect()
    }

    #[test]
    fn is_flexible_reflects_kind() {
        let v = ids(2);
        let mut t = ComponentTree::new();
        assert!(t.add(v[0], None, SubAssemblyKind::Rigid));
        assert!(t.add(v[1], Some(v[0]), SubAssemblyKind::Flexible));
        assert!(!t.is_flexible(v[0]));
        assert!(t.is_flexible(v[1]));
    }

    #[test]
    fn is_flexible_unknown_id_is_false() {
        let v = ids(1);
        let t = ComponentTree::new();
        assert!(!t.is_flexible(v[0]));
    }

    #[test]
    fn flatten_preorder_deterministic() {
        let v = ids(4);
        let mut t = ComponentTree::new();
        assert!(t.add(v[0], None, SubAssemblyKind::Rigid));
        assert!(t.add(v[1], Some(v[0]), SubAssemblyKind::Rigid));
        assert!(t.add(v[2], Some(v[0]), SubAssemblyKind::Flexible));
        assert!(t.add(v[3], Some(v[1]), SubAssemblyKind::Rigid));
        assert_eq!(t.flatten(), vec![v[0], v[1], v[3], v[2]]);
        assert_eq!(t.flatten(), t.flatten());
    }

    #[test]
    fn add_duplicate_or_missing_parent_rejected() {
        let v = ids(2);
        let mut t = ComponentTree::new();
        assert!(t.add(v[0], None, SubAssemblyKind::Rigid));
        assert!(!t.add(v[0], None, SubAssemblyKind::Rigid));
        assert!(!t.add(v[1], Some(v[1]), SubAssemblyKind::Rigid));
        assert_eq!(t.len(), 1);
    }

    #[test]
    fn flatten_deep_chain_is_iterative() {
        // 10k узлов цепочкой: без рекурсии стек не переполняется.
        // 10k-node chain: no recursion, the stack does not overflow.
        let v = ids(10_000);
        let mut t = ComponentTree::new();
        assert!(t.add(v[0], None, SubAssemblyKind::Rigid));
        for i in 1..v.len() {
            assert!(t.add(v[i], Some(v[i - 1]), SubAssemblyKind::Rigid));
        }
        assert_eq!(t.flatten().len(), 10_000);
    }

    #[test]
    fn empty_tree_defaults() {
        let t = ComponentTree::new();
        assert!(t.is_empty());
        assert!(t.flatten().is_empty());
    }
}
