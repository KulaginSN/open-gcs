// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/dependency.rs
// Назначение: граф зависимостей параметров, топосортировка и поиск циклов.
// Purpose   : parameter dependency graph, topological sort and cycle detection.
//
// Математика: MATH.md §13 (Кан/Тарьян итеративно, O(V+E))
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::compile::{Op, Program};
use crate::table::ParamTable;
use ogcs_core::{DetMap, Error, ParamId, Result, SmallVec};
use std::collections::BTreeSet;

/// Граф зависимостей параметров. / Parameter dependency graph.
///
/// Представление (минимальное работоспособное, D-018): `edges[i][0]` — собственный
/// `ParamId` узла `i`; `edges[i][1..]` — параметры, от которых он зависит. Узлы
/// перечислены в порядке возрастания индексов слотов арены.
/// Representation (minimal workable, D-018): `edges[i][0]` is node `i`'s own
/// `ParamId`; `edges[i][1..]` are the parameters it depends on. Nodes are listed in
/// ascending arena slot order.
///
/// # Детерминизм / Determinism
/// Списки зависимостей дедуплицируются и сортируются по `ParamId`.
/// Dependency lists are deduplicated and sorted by `ParamId`.
#[derive(Debug, Clone)]
pub struct DepGraph {
    /// Строки: собственный идентификатор и зависимости.
    /// Rows: own identifier and dependencies.
    edges: Vec<SmallVec<ParamId, 4>>,
}

impl DepGraph {
    /// Строит граф из таблицы: зависимости извлекаются из `LoadParam` программ.
    /// Builds the graph from a table: dependencies are extracted from programs' `LoadParam`.
    ///
    /// # Сложность / Complexity
    /// O(числа параметров + инструкций), без рекурсии.
    /// O(number of parameters + instructions), no recursion.
    pub fn build(t: &ParamTable) -> Self {
        // Карта индекс слота → ParamId для живых параметров.
        // Map slot index → ParamId for live parameters.
        let mut slot_id: DetMap<usize, ParamId> = DetMap::new();
        for (id, _) in t.params.iter() {
            slot_id.insert(id.index(), id);
        }
        let mut edges: Vec<SmallVec<ParamId, 4>> = Vec::new();
        for (id, p) in t.params.iter() {
            let mut row: SmallVec<ParamId, 4> = SmallVec::new();
            row.push(id);
            if let Some(prog) = &p.expr {
                let mut deps: SmallVec<ParamId, 4> = SmallVec::new();
                for op in &prog.code {
                    if let Op::LoadParam(idx) = op {
                        if let Some(&dep) = slot_id.get(&(*idx as usize)) {
                            if !deps.contains(&dep) {
                                deps.push(dep);
                            }
                        }
                    }
                }
                deps.sort();
                row.extend(deps);
            }
            edges.push(row);
        }
        Self { edges }
    }

    /// Алгоритм Кана: возвращает (топопорядок, остаток в циклах/после них).
    /// Kahn's algorithm: returns (topological order, remainder in/after cycles).
    ///
    /// Готовые узлы выбираются по возрастанию индекса (`BTreeSet`) — детерминизм.
    /// Ready nodes are chosen in ascending index order (`BTreeSet`) — determinism.
    fn kahn(&self) -> (Vec<ParamId>, Vec<ParamId>) {
        let n = self.edges.len();
        let mut ids: Vec<ParamId> = Vec::new();
        let mut id_to_idx: DetMap<ParamId, usize> = DetMap::new();
        for (i, row) in self.edges.iter().enumerate() {
            if let Some(&id) = row.first() {
                id_to_idx.insert(id, i);
                ids.push(id);
            }
        }
        let mut indeg: Vec<usize> = vec![0; n];
        let mut dependents: Vec<Vec<usize>> = vec![Vec::new(); n];
        for i in 0..n {
            for dep in self.edges[i].iter().skip(1) {
                if let Some(&j) = id_to_idx.get(dep) {
                    indeg[i] = indeg[i].saturating_add(1);
                    dependents[j].push(i);
                }
            }
        }
        let mut ready: BTreeSet<usize> = BTreeSet::new();
        for i in 0..n {
            if indeg[i] == 0 {
                ready.insert(i);
            }
        }
        let mut order: Vec<ParamId> = Vec::new();
        while let Some(i) = ready.iter().next().copied() {
            ready.remove(&i);
            if let Some(&id) = ids.get(i) {
                order.push(id);
            }
            for &j in &dependents[i] {
                indeg[j] = indeg[j].saturating_sub(1);
                if indeg[j] == 0 {
                    ready.insert(j);
                }
            }
        }
        let leftover: Vec<ParamId> = (0..n)
            .filter(|&i| indeg[i] > 0)
            .filter_map(|i| ids.get(i).copied())
            .collect();
        (order, leftover)
    }

    /// Топологический порядок параметров (зависимые раньше зависящих).
    /// Topological order of parameters (dependencies before dependents).
    ///
    /// # Математика / Math
    /// `MATH.md` §13: алгоритм Кана, O(V+E), итеративно.
    /// `MATH.md` §13: Kahn's algorithm, O(V+E), iterative.
    ///
    /// # Ошибки / Errors
    /// `Error::ExprCycle` со списком узлов, не вошедших в порядок (циклы и их следствия).
    /// `Error::ExprCycle` with the nodes left out of the order (cycles and their consequences).
    pub fn topo_order(&self) -> Result<Vec<ParamId>> {
        let (order, leftover) = self.kahn();
        if leftover.is_empty() {
            Ok(order)
        } else {
            Err(Error::ExprCycle(leftover))
        }
    }

    /// Находит представительные циклы среди оставшихся узлов.
    /// Finds representative cycles among the leftover nodes.
    ///
    /// Для каждого узла в цикле идёт по первой зависимости до повторения; один
    /// представитель на компоненту. Обход итеративный, детерминированный.
    /// For each node in a cycle it follows the first dependency until a repeat; one
    /// representative per component. The walk is iterative and deterministic.
    ///
    /// # Сложность / Complexity
    /// O(V+E), без рекурсии. / O(V+E), no recursion.
    pub fn cycles(&self) -> Vec<Vec<ParamId>> {
        let n = self.edges.len();
        let mut ids: Vec<ParamId> = Vec::new();
        let mut id_to_idx: DetMap<ParamId, usize> = DetMap::new();
        for (i, row) in self.edges.iter().enumerate() {
            if let Some(&id) = row.first() {
                id_to_idx.insert(id, i);
                ids.push(id);
            }
        }
        let (_, leftover) = self.kahn();
        let mut in_leftover: Vec<bool> = vec![false; n];
        for id in &leftover {
            if let Some(&i) = id_to_idx.get(id) {
                in_leftover[i] = true;
            }
        }
        let mut assigned: Vec<bool> = vec![false; n];
        let mut result: Vec<Vec<ParamId>> = Vec::new();
        for start in 0..n {
            if !in_leftover[start] || assigned[start] {
                continue;
            }
            let mut path: Vec<usize> = Vec::new();
            let mut pos: DetMap<usize, usize> = DetMap::new();
            let mut cur = start;
            loop {
                if let Some(&p) = pos.get(&cur) {
                    let cyc: Vec<ParamId> = path[p..]
                        .iter()
                        .filter_map(|&k| ids.get(k).copied())
                        .collect();
                    for &k in &path[p..] {
                        assigned[k] = true;
                    }
                    result.push(cyc);
                    break;
                }
                if !in_leftover[cur] || assigned[cur] {
                    break;
                }
                pos.insert(cur, path.len());
                path.push(cur);
                let next = self.edges[cur]
                    .iter()
                    .skip(1)
                    .filter_map(|d| id_to_idx.get(d).copied())
                    .find(|&j| in_leftover[j]);
                match next {
                    Some(j) => cur = j,
                    None => break,
                }
            }
        }
        result
    }
}

/// Делит параметры на ациклическую часть и программы циклов.
/// Splits parameters into the acyclic part and the cycle programs.
///
/// Ациклическая часть (в топопорядке) считается ДО геометрии; программы оставшихся
/// параметров оборачиваются в уравнения крейтом `ogcs-constraints` (D-009).
/// The acyclic part (in topological order) is computed BEFORE geometry; the remaining
/// parameters' programs are wrapped into equations by `ogcs-constraints` (D-009).
///
/// # Математика / Math
/// `MATH.md` §13: Кан отделяет упорядочиваемые узлы от циклических.
/// `MATH.md` §13: Kahn separates orderable nodes from cyclic ones.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
pub fn split_acyclic(t: &ParamTable) -> (Vec<ParamId>, Vec<Program>) {
    let g = DepGraph::build(t);
    let (order, leftover) = g.kahn();
    let mut programs: Vec<Program> = Vec::new();
    for id in &leftover {
        if let Some(p) = t.params.get(*id) {
            if let Some(prog) = &p.expr {
                programs.push(prog.clone());
            }
        }
    }
    (order, programs)
}

#[cfg(test)]
mod tests {
    use super::{split_acyclic, DepGraph};
    use crate::ast::{BinOp, Expr};
    use crate::compile::compile;
    use crate::table::{Param, ParamTable};
    use crate::units::Dim;
    use ogcs_core::{Error, ParamId};

    fn free(t: &mut ParamTable, name: &str) -> ParamId {
        t.params.insert(Param {
            name: name.into(),
            value: 0.0,
            expr: None,
            dim: Dim::default(),
        })
    }

    fn set_expr(t: &mut ParamTable, id: ParamId, e: &Expr) {
        let prog = compile(e, t).unwrap();
        t.params.get_mut(id).unwrap().expr = Some(prog);
    }

    #[test]
    fn topo_order_chain_dependencies_first() {
        let mut t = ParamTable::default();
        let c = free(&mut t, "c");
        let b = free(&mut t, "b");
        let a = free(&mut t, "a");
        // a = b + 1, b = c + 1. / a = b+1, b = c+1.
        set_expr(
            &mut t,
            b,
            &Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(c)),
                Box::new(Expr::Const(1.0)),
            ),
        );
        set_expr(
            &mut t,
            a,
            &Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(b)),
                Box::new(Expr::Const(1.0)),
            ),
        );
        let order = DepGraph::build(&t).topo_order().unwrap();
        let pos = |id: ParamId| order.iter().position(|&x| x == id).unwrap();
        assert!(pos(c) < pos(b));
        assert!(pos(b) < pos(a));
    }

    #[test]
    fn topo_order_cycle_errors() {
        let mut t = ParamTable::default();
        let a = free(&mut t, "a");
        let b = free(&mut t, "b");
        set_expr(
            &mut t,
            a,
            &Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(b)),
                Box::new(Expr::Const(1.0)),
            ),
        );
        set_expr(
            &mut t,
            b,
            &Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(a)),
                Box::new(Expr::Const(1.0)),
            ),
        );
        assert!(matches!(
            DepGraph::build(&t).topo_order(),
            Err(Error::ExprCycle(_))
        ));
    }

    #[test]
    fn cycles_finds_self_loop() {
        let mut t = ParamTable::default();
        let a = free(&mut t, "a");
        set_expr(
            &mut t,
            a,
            &Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(a)),
                Box::new(Expr::Const(1.0)),
            ),
        );
        let cyc = DepGraph::build(&t).cycles();
        assert_eq!(cyc.len(), 1);
        assert!(cyc[0].contains(&a));
    }

    #[test]
    fn cycles_finds_two_node_cycle() {
        let mut t = ParamTable::default();
        let a = free(&mut t, "a");
        let b = free(&mut t, "b");
        set_expr(&mut t, a, &Expr::Param(b));
        set_expr(&mut t, b, &Expr::Param(a));
        let cyc = DepGraph::build(&t).cycles();
        assert!(!cyc.is_empty());
        assert!(cyc[0].contains(&a) && cyc[0].contains(&b));
    }

    #[test]
    fn split_acyclic_separates_cycle_programs() {
        let mut t = ParamTable::default();
        let free_p = free(&mut t, "free");
        let a = free(&mut t, "a");
        let b = free(&mut t, "b");
        set_expr(&mut t, a, &Expr::Param(b));
        set_expr(&mut t, b, &Expr::Param(a));
        let (order, programs) = split_acyclic(&t);
        assert!(order.contains(&free_p));
        assert!(!order.contains(&a));
        assert_eq!(programs.len(), 2);
    }

    #[test]
    fn empty_table_topo_is_empty() {
        let t = ParamTable::default();
        assert!(DepGraph::build(&t).topo_order().unwrap().is_empty());
        assert!(DepGraph::build(&t).cycles().is_empty());
    }

    #[test]
    fn topo_order_is_deterministic() {
        let mut t = ParamTable::default();
        let x = free(&mut t, "x");
        let y = free(&mut t, "y");
        let z = free(&mut t, "z");
        set_expr(
            &mut t,
            z,
            &Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(x)),
                Box::new(Expr::Param(y)),
            ),
        );
        let g = DepGraph::build(&t);
        assert_eq!(g.topo_order().unwrap(), g.topo_order().unwrap());
    }
}
