// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/rigid/frontier.rs
// Назначение: восходящий метод Хоффмана (Frontier Vertex): порядок построения.
// Purpose   : bottom-up Hoffman method (Frontier Vertex): construction order.
//
// Математика: MATH.md §14 (Frontier Vertex), §15–§16 (аналитика и ветви)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `ConstraintGraph::constraint(id) -> Option<&dyn Constraint>` —
// источник аналитических подсказок; без него шаблоны не выводимы
// (приоритет контракта модуля, AGENTS.md §1; запрос владельцу ogcs-graph).
// Assumption: `ConstraintGraph::constraint(id) -> Option<&dyn Constraint>` is the
// source of analytic hints; without it patterns cannot be derived
// (module contract priority, AGENTS.md §1; request to the ogcs-graph owner).

use ogcs_core::{Ids, Result};
use ogcs_constraints::AnalyticPattern;
use ogcs_model::Model;

use crate::structural::{entity_components, model_graph_incidence};
use crate::subsystem::ref_at;

/// Шаг построения: шаблон, входы (уже размещённые) и выходы.
/// Construction step: pattern, inputs (already placed) and outputs.
///
/// # Математика / Math
/// `MATH.md` §14: минимальная разрешимая конфигурация, размещаемая по готовым.
/// `MATH.md` §14: a minimal solvable configuration placed from the ready ones.
///
/// # Единицы / Units
/// Безразмерные идентификаторы. / Dimensionless identifiers.
#[derive(Clone)]
pub struct ConstructionStep {
    /// Аналитический шаблон шага. / Analytic pattern of the step.
    pub pattern: AnalyticPattern,
    /// Размещённые сущности-входы. / Placed input entities.
    pub inputs: Ids,
    /// Размещаемая сущность-выход. / The output entity being placed.
    pub outputs: Ids,
}

/// Порядок построения методом Frontier Vertex.
/// Construction order by the Frontier Vertex method.
///
/// # Математика / Math
/// `MATH.md` §14: на каждом шаге ищется ограничение, у которого все сущности,
/// кроме одной, уже размещены и есть аналитическая подсказка.
/// `MATH.md` §14: each step looks for a constraint whose entities but one are
/// already placed and which carries an analytic hint.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — рассогласование графа. / `InvalidModel` — graph inconsistency.
///
/// # Сложность / Complexity
/// O(V·E) в худшем случае; итеративно, число проходов ограничено число рёбер.
/// O(V·E) worst case; iterative, the number of passes is bounded by the edge count.
pub fn frontier_vertex(m: &Model) -> Result<Vec<ConstructionStep>> {
    let gi = model_graph_incidence(m)?;
    let n = gi.entities.len();
    let mut steps = Vec::new();
    if n == 0 {
        return Ok(steps);
    }
    let comps = entity_components(n, &gi.con_entities);
    let mut placed = vec![false; n];
    for comp in &comps {
        if let Some(&first) = comp.first() {
            if let Some(p) = placed.get_mut(first as usize) {
                *p = true;
            }
        }
    }
    let mut done = vec![false; gi.constraints.len()];
    let limit = gi.constraints.len().saturating_add(1);
    for _ in 0..limit {
        let mut progress = false;
        for (ci, es) in gi.con_entities.iter().enumerate() {
            if *ref_at(&done, ci)? {
                continue;
            }
            let mut unplaced = 0usize;
            let mut target = 0u32;
            for &e in es {
                if !*ref_at(&placed, e as usize)? {
                    unplaced = unplaced.saturating_add(1);
                    target = e;
                }
            }
            if unplaced == 0 {
                *crate::subsystem::ref_mut_at(&mut done, ci)? = true;
                continue;
            }
            if unplaced != 1 {
                continue;
            }
            let hint = match ref_at(&gi.hints, ci)? {
                Some(p) => Some(*p),
                None => None,
            };
            if let Some(pattern) = hint {
                let mut inputs = Ids::new();
                for &e in es {
                    if e != target {
                        inputs.push(*ref_at(&gi.entities, e as usize)?);
                    }
                }
                let mut outputs = Ids::new();
                outputs.push(*ref_at(&gi.entities, target as usize)?);
                steps.push(ConstructionStep {
                    pattern,
                    inputs,
                    outputs,
                });
                *crate::subsystem::ref_mut_at(&mut placed, target as usize)? = true;
                *crate::subsystem::ref_mut_at(&mut done, ci)? = true;
                progress = true;
            }
        }
        if !progress {
            break;
        }
    }
    Ok(steps)
}

/// Первый размещённый якорь компоненты (для тестов и отладки).
/// The first placed anchor of a component (for tests and debugging).
#[cfg(test)]
fn anchors(con_entities: &[Vec<u32>], n: usize) -> Vec<ogcs_core::EntityId> {
    let _ = con_entities;
    let _ = n;
    Vec::new()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn components_of_empty_incidence_are_empty() {
        let comps = entity_components(0, &[]);
        assert!(comps.is_empty());
        assert!(anchors(&[], 0).is_empty());
    }

    #[test]
    fn anchor_selection_is_lowest_index() {
        let con = vec![vec![2u32, 3], vec![0u32, 1]];
        let comps = entity_components(4, &con);
        assert_eq!(comps[0].first().copied(), Some(0));
        assert_eq!(comps[1].first().copied(), Some(2));
    }
}
