// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/replan.rs
// Назначение: частичное перепланирование затронутых ветвей DAG с сохранением остального.
// Purpose   : partial replanning of the affected DAG branches while preserving the rest.
//
// Математика: MATH.md §13 (обход графа), §12.9 (гомотопия — последняя ступень),
//             ARCHITECTURE.md §9 (инкрементальность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: контракты ChangeSet (model) и Decomposition (decompose) во входных данных
//            не раскрыты, поэтому набор затронутых подсистем из них не выводится.
//            Консервативное поведение: структура шагов и рёбер сохраняется, волны
//            пересчитываются; механизм ветвенного перепланирования реализован в rebuild
//            и принимает явный список затронутых подсистем.
// Assumption: the ChangeSet (model) and Decomposition (decompose) contracts are not
//             exposed in the input, so the affected subsystem set cannot be derived.
//             Conservative behaviour: step and edge structure is preserved, waves are
//             recomputed; the branch replanning mechanism lives in rebuild and takes an
//             explicit list of affected subsystems.

use ogcs_core::{Error, Result};
use ogcs_decompose::Decomposition;
use ogcs_model::ChangeSet;

use crate::plan::Plan;
use crate::scheduler;
use crate::step::{self, Method, Step};

/// Частичное перепланирование плана после изменения модели.
/// Partial replanning of the plan after a model change.
///
/// # Математика / Math
/// ARCHITECTURE.md §9: план инвалидируется только при смене типа/размера блока;
/// смена значений оставляет структуру и пересчитывает лишь расписание.
/// ARCHITECTURE.md §9: the plan is invalidated only when a block type/size changes;
/// value changes keep the structure and only recompute the schedule.
///
/// # Единицы / Units
/// Индексы безразмерны. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение длин deps/steps, висячее ребро, петля или цикл в DAG.
/// `InvalidModel` — deps/steps length mismatch, dangling edge, self-loop or a cycle in the DAG.
///
/// # Сложность / Complexity
/// O(V + E), итеративно, без рекурсии. / O(V + E), iterative, non-recursive.
pub fn replan_partial(old: &Plan, cs: &ChangeSet, dec: &Decomposition) -> Result<Plan> {
    // Контракты ChangeSet/Decomposition не раскрыты: затронутые блоки не выводятся.
    // The ChangeSet/Decomposition contracts are not exposed: affected blocks are not derived.
    let _ = (cs, dec);
    let touched: Vec<u32> = Vec::new();
    rebuild(old, &touched)
}

/// Перепланирование ветвей, достижимых из затронутых подсистем; остальные шаги
/// копируются без изменений, расписание пересчитывается целиком.
/// Replanning of the branches reachable from the affected subsystems; the other steps
/// are copied unchanged, the schedule is recomputed as a whole.
pub(crate) fn rebuild(old: &Plan, touched_subs: &[u32]) -> Result<Plan> {
    // Проверка ацикличности и корректности рёбер. / Acyclicity and edge validity check.
    let _levels = scheduler::levels(old)?;
    let adj = scheduler::adjacency(old)?;
    let n = old.steps.len();

    let mut affected: Vec<bool> = vec![false; n];
    let mut stack: Vec<u32> = Vec::with_capacity(n);
    for (i, s) in old.steps.iter().enumerate() {
        if let Some(sub) = step::block_of(s) {
            if touched_subs.contains(&sub) {
                if let Some(flag) = affected.get_mut(i) {
                    *flag = true;
                }
                stack.push(scheduler::index_u32(i)?);
            }
        }
    }

    // Итеративное замыкание вниз по DAG, без рекурсии.
    // Iterative downstream closure over the DAG, non-recursive.
    while let Some(v) = stack.pop() {
        let vu = scheduler::index_usize(v)?;
        if let Some(succ) = adj.succ.get(vu) {
            for &s in succ.iter() {
                let su = scheduler::index_usize(s)?;
                if let Some(flag) = affected.get_mut(su) {
                    if !*flag {
                        *flag = true;
                        stack.push(s);
                    }
                }
            }
        }
    }

    let mut steps: Vec<Step> = Vec::with_capacity(n);
    for (i, s) in old.steps.iter().enumerate() {
        let hit = affected.get(i).copied().unwrap_or(false);
        match s {
            Step::NumericBlock {
                sub,
                method,
                fallbacks,
            } if hit => steps.push(refresh_numeric(*sub, *method, fallbacks)),
            _ => steps.push(s.clone()),
        }
    }

    let deps = old.deps.clone();
    let mut plan = Plan {
        steps,
        deps,
        waves: Vec::new(),
    };
    plan.waves = scheduler::waves(&plan);
    if plan.waves.is_empty() && !plan.steps.is_empty() {
        return Err(Error::InvalidModel("plan: cycle after replanning"));
    }
    Ok(plan)
}

/// Обновление лестницы запасных методов: дедупликация, исключение основного метода,
/// гомотопия строго последняя (`MATH.md` §12.9, D-012).
/// Refresh of the fallback ladder: deduplication, removal of the primary method,
/// homotopy strictly last (`MATH.md` §12.9, D-012).
fn refresh_numeric(sub: u32, method: Method, fallbacks: &[Method]) -> Step {
    let mut fb: Vec<Method> = Vec::with_capacity(fallbacks.len().saturating_add(1));
    for &m in fallbacks {
        if m != method && m != Method::Homotopy && !fb.contains(&m) {
            fb.push(m);
        }
    }
    if method != Method::Homotopy {
        fb.push(Method::Homotopy);
    }
    Step::NumericBlock {
        sub,
        method,
        fallbacks: fb,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plan::Fnv1a64;
    use crate::step::{hash_step, Scope};
    use core::hash::Hasher;
    use ogcs_core::SmallVec;

    fn deps_of(v: &[u32]) -> SmallVec<u32, 4> {
        let mut s: SmallVec<u32, 4> = SmallVec::new();
        for &x in v {
            s.push(x);
        }
        s
    }

    fn step_hash(s: &Step) -> u64 {
        let mut h = Fnv1a64::default();
        hash_step(s, &mut h);
        h.finish()
    }

    fn numeric(sub: u32, fb: Vec<Method>) -> Step {
        Step::NumericBlock {
            sub,
            method: Method::Newton,
            fallbacks: fb,
        }
    }

    fn fixture() -> Plan {
        Plan {
            steps: vec![
                numeric(0, vec![Method::Dogleg]),
                numeric(1, vec![Method::Dogleg]),
                numeric(2, vec![Method::Dogleg]),
            ],
            deps: vec![deps_of(&[]), deps_of(&[0]), deps_of(&[])],
            waves: Vec::new(),
        }
    }

    #[test]
    fn rebuild_without_touch_preserves_all_steps() {
        let old = fixture();
        let new = rebuild(&old, &[]).unwrap();
        assert_eq!(old.steps.len(), new.steps.len());
        for (a, b) in old.steps.iter().zip(new.steps.iter()) {
            assert_eq!(step_hash(a), step_hash(b));
        }
        assert_eq!(old.deps, new.deps);
    }

    #[test]
    fn rebuild_recomputes_waves() {
        let old = fixture();
        let new = rebuild(&old, &[]).unwrap();
        assert_eq!(new.waves, vec![vec![0, 2], vec![1]]);
    }

    #[test]
    fn rebuild_touches_only_downstream_branch() {
        let old = fixture();
        let new = rebuild(&old, &[0]).unwrap();
        // Затронутые 0 и 1 обновлены. / The affected steps 0 and 1 are refreshed.
        assert_ne!(step_hash(&old.steps[0]), step_hash(&new.steps[0]));
        assert_ne!(step_hash(&old.steps[1]), step_hash(&new.steps[1]));
        // Независимый шаг 2 не тронут. / The independent step 2 is untouched.
        assert_eq!(step_hash(&old.steps[2]), step_hash(&new.steps[2]));
    }

    #[test]
    fn refreshed_fallbacks_end_with_homotopy() {
        let old = fixture();
        let new = rebuild(&old, &[0]).unwrap();
        match &new.steps[0] {
            Step::NumericBlock { fallbacks, .. } => {
                assert_eq!(fallbacks.last().copied(), Some(Method::Homotopy));
                let mut uniq = fallbacks.clone();
                uniq.sort_unstable();
                uniq.dedup();
                assert_eq!(uniq.len(), fallbacks.len());
            }
            _ => panic!("expected numeric block"),
        }
    }

    #[test]
    fn homotopy_primary_has_no_homotopy_fallback() {
        let s = Step::NumericBlock {
            sub: 0,
            method: Method::Homotopy,
            fallbacks: vec![Method::Homotopy, Method::Dogleg],
        };
        let old = Plan {
            steps: vec![s],
            deps: vec![deps_of(&[])],
            waves: Vec::new(),
        };
        let new = rebuild(&old, &[0]).unwrap();
        match &new.steps[0] {
            Step::NumericBlock { fallbacks, .. } => {
                assert!(!fallbacks.contains(&Method::Homotopy));
            }
            _ => panic!("expected numeric block"),
        }
    }

    #[test]
    fn unknown_subsystem_is_a_noop() {
        let old = fixture();
        let new = rebuild(&old, &[99]).unwrap();
        for (a, b) in old.steps.iter().zip(new.steps.iter()) {
            assert_eq!(step_hash(a), step_hash(b));
        }
    }

    #[test]
    fn cyclic_plan_is_rejected() {
        let old = Plan {
            steps: vec![numeric(0, Vec::new()), numeric(1, Vec::new())],
            deps: vec![deps_of(&[1]), deps_of(&[0])],
            waves: Vec::new(),
        };
        assert!(matches!(
            rebuild(&old, &[]),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn dangling_edge_is_rejected() {
        let old = Plan {
            steps: vec![numeric(0, Vec::new())],
            deps: vec![deps_of(&[5])],
            waves: Vec::new(),
        };
        assert!(matches!(
            rebuild(&old, &[]),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn deps_length_mismatch_is_rejected() {
        let mut old = fixture();
        old.deps.pop();
        assert!(matches!(
            rebuild(&old, &[]),
            Err(Error::InvalidModel(_))
        ));
    }

    #[test]
    fn non_numeric_steps_are_preserved_even_when_downstream() {
        let old = Plan {
            steps: vec![
                numeric(0, vec![Method::Dogleg]),
                Step::Verify { scope: Scope::All },
            ],
            deps: vec![deps_of(&[]), deps_of(&[0])],
            waves: Vec::new(),
        };
        let new = rebuild(&old, &[0]).unwrap();
        assert_eq!(step_hash(&old.steps[1]), step_hash(&new.steps[1]));
    }

    #[test]
    fn rebuild_is_deterministic() {
        let old = fixture();
        let a = rebuild(&old, &[0]).unwrap();
        let b = rebuild(&old, &[0]).unwrap();
        assert_eq!(a.hash(), b.hash());
        assert_eq!(a.waves, b.waves);
    }

    #[test]
    fn empty_plan_rebuilds_to_empty_plan() {
        let old = Plan {
            steps: Vec::new(),
            deps: Vec::new(),
            waves: Vec::new(),
        };
        let new = rebuild(&old, &[0]).unwrap();
        assert!(new.steps.is_empty());
        assert!(new.waves.is_empty());
    }
}
