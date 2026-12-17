// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/scheduler.rs
// Назначение: уровни DAG (параллельные волны) и детерминированное распределение по потокам.
// Purpose   : DAG levels (parallel waves) and deterministic assignment to threads.
//
// Математика: MATH.md §13 (топологический порядок, O(V+E)), §19 (бюджеты)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Все обходы итеративны (алгоритм Кана), без рекурсии; порядок — по возрастанию индексов.
// All traversals are iterative (Kahn's algorithm), non-recursive; the order is ascending indices.
// Циклы ограничены размером плана (O(V+E)), поэтому Budget/Clock в сигнатурах не требуются.
// Loops are bounded by the plan size (O(V+E)), hence Budget/Clock are not required in signatures.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use ogcs_core::{Error, Result, SmallVec};

use crate::plan::Plan;

/// Списки преемников и входящие степени плана. / Successor lists and in-degrees of a plan.
pub(crate) struct Adjacency {
    /// succ[i] — шаги, зависящие от шага i. / succ[i] — steps depending on step i.
    pub(crate) succ: Vec<SmallVec<u32, 4>>,
    /// indeg[i] — число различных предшественников шага i.
    /// indeg[i] — number of distinct predecessors of step i.
    pub(crate) indeg: Vec<usize>,
}

/// Параллельное расписание: волны и номер потока для каждого шага.
/// Parallel schedule: waves and the lane index for every step.
///
/// # Математика / Math
/// `MATH.md` §13: топологические уровни; ARCHITECTURE.md §10: слияние строго по ID.
/// `MATH.md` §13: topological levels; ARCHITECTURE.md §10: merging strictly by ID.
///
/// # Единицы / Units
/// Индексы безразмерны. / Indices are dimensionless.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Schedule {
    /// Волны независимых шагов. / Waves of independent steps.
    pub waves: Vec<Vec<u32>>,
    /// assignment[i] — поток шага i; длина равна числу шагов.
    /// assignment[i] — the lane of step i; the length equals the number of steps.
    pub assignment: Vec<usize>,
}

/// Разбиение плана на параллельные волны (уровни DAG).
/// Splitting the plan into parallel waves (DAG levels).
///
/// # Математика / Math
/// `MATH.md` §13: топологическая сортировка O(V+E); шаг попадает в волну после всех
/// своих предшественников.
/// `MATH.md` §13: topological sort O(V+E); a step enters a wave after all its predecessors.
///
/// # Ошибки / Errors
/// Сигнатура тотальна: при некорректном DAG (несовпадение длин, висячее ребро,
/// петля, цикл) возвращается пустой вектор — признак невалидного плана.
/// The signature is total: for an invalid DAG (length mismatch, dangling edge, self-loop,
/// cycle) an empty vector is returned as the invalid-plan marker.
///
/// # Сложность / Complexity
/// O(V + E), итеративно, без рекурсии. / O(V + E), iterative, non-recursive.
pub fn waves(plan: &Plan) -> Vec<Vec<u32>> {
    match levels(plan) {
        Ok(w) => w,
        Err(_) => Vec::new(),
    }
}

/// Детерминированное расписание: волны не зависят от числа потоков, распределение
/// шагов по потокам — круговое по возрастанию индексов внутри волны.
/// Deterministic schedule: waves do not depend on the thread count, the lane assignment
/// is round-robin in ascending index order inside a wave.
///
/// # Математика / Math
/// ARCHITECTURE.md §10 и D-016: результат побитово идентичен при 1..N потоках,
/// так как волны фиксированы, а слияние результатов идёт по ID блоков.
/// ARCHITECTURE.md §10 and D-016: the result is bitwise identical for 1..N threads
/// because the waves are fixed and results are merged by block ID.
///
/// # Единицы / Units
/// threads — счётчик; 0 трактуется как 1. / threads is a count; 0 is treated as 1.
///
/// # Ошибки / Errors
/// Ошибок нет: невалидный план даёт пустые волны и нулевое распределение.
/// No errors: an invalid plan yields empty waves and a zeroed assignment.
///
/// # Сложность / Complexity
/// O(V + E), без рекурсии. / O(V + E), non-recursive.
pub fn schedule(plan: &Plan, threads: usize) -> Schedule {
    let w = waves(plan);
    let mut assignment: Vec<usize> = vec![0usize; plan.steps.len()];
    let lanes = effective_lanes(threads);
    if lanes > 1 {
        for wave in w.iter() {
            for (pos, &s) in wave.iter().enumerate() {
                let Ok(su) = usize::try_from(s) else { continue };
                if let Some(slot) = assignment.get_mut(su) {
                    // lanes >= 1 гарантировано effective_lanes. / lanes >= 1 is guaranteed by effective_lanes.
                    *slot = pos % lanes;
                }
            }
        }
    }
    #[cfg(feature = "debug-checks")]
    {
        if !waves_are_consistent(plan, &w) {
            return Schedule {
                waves: Vec::new(),
                assignment: vec![0usize; plan.steps.len()],
            };
        }
    }
    Schedule {
        waves: w,
        assignment,
    }
}

/// Число потоков с учётом feature-флага: без `parallel` всегда однопоточная ветвь.
/// Lane count honouring the feature flag: without `parallel` always the single-thread branch.
fn effective_lanes(threads: usize) -> usize {
    #[cfg(feature = "parallel")]
    {
        threads.max(1)
    }
    #[cfg(not(feature = "parallel"))]
    {
        let _ = threads;
        1
    }
}

/// Проверка топологичности волн под `debug-checks`.
/// Topological consistency check of the waves under `debug-checks`.
#[cfg(feature = "debug-checks")]
fn waves_are_consistent(plan: &Plan, w: &[Vec<u32>]) -> bool {
    let n = plan.steps.len();
    let mut level_of: Vec<usize> = vec![usize::MAX; n];
    let mut seen: usize = 0;
    for (li, wave) in w.iter().enumerate() {
        for &s in wave.iter() {
            let Ok(su) = usize::try_from(s) else {
                return false;
            };
            let Some(slot) = level_of.get_mut(su) else {
                return false;
            };
            if *slot != usize::MAX {
                return false;
            }
            *slot = li;
            seen = seen.saturating_add(1);
        }
    }
    if seen != n {
        return false;
    }
    for (i, ds) in plan.deps.iter().enumerate() {
        let Some(&li) = level_of.get(i) else {
            return false;
        };
        for &p in ds.iter() {
            let Ok(pu) = usize::try_from(p) else {
                return false;
            };
            let Some(&pl) = level_of.get(pu) else {
                return false;
            };
            if pl >= li {
                return false;
            }
        }
    }
    true
}

/// Насыщающее преобразование индекса usize → u32 с типизированной ошибкой.
/// Checked usize → u32 index conversion with a typed error.
pub(crate) fn index_u32(i: usize) -> Result<u32> {
    u32::try_from(i).map_err(|_| Error::InvalidModel("plan: step index does not fit u32"))
}

/// Преобразование индекса u32 → usize с типизированной ошибкой.
/// Checked u32 → usize index conversion with a typed error.
pub(crate) fn index_usize(i: u32) -> Result<usize> {
    usize::try_from(i).map_err(|_| Error::InvalidModel("plan: step index does not fit usize"))
}

/// Построение списков преемников с проверкой рёбер; дубликаты рёбер схлопываются.
/// Building successor lists with edge validation; duplicate edges are collapsed.
pub(crate) fn adjacency(plan: &Plan) -> Result<Adjacency> {
    let n = plan.steps.len();
    if plan.deps.len() != n {
        return Err(Error::InvalidModel(
            "plan: deps length does not match steps",
        ));
    }
    let mut succ: Vec<SmallVec<u32, 4>> = Vec::with_capacity(n);
    for _ in 0..n {
        succ.push(SmallVec::new());
    }
    let mut indeg: Vec<usize> = vec![0usize; n];
    for (i, ds) in plan.deps.iter().enumerate() {
        let idx = index_u32(i)?;
        let mut seen: SmallVec<u32, 4> = SmallVec::new();
        for &p in ds.iter() {
            let pu = index_usize(p)?;
            if pu >= n || pu == i {
                return Err(Error::InvalidModel(
                    "plan: dependency out of range or self-loop",
                ));
            }
            if seen.contains(&p) {
                continue;
            }
            seen.push(p);
            match succ.get_mut(pu) {
                Some(s) => s.push(idx),
                None => return Err(Error::InvalidModel("plan: successor slot missing")),
            }
            match indeg.get_mut(i) {
                Some(d) => *d = d.saturating_add(1),
                None => return Err(Error::InvalidModel("plan: in-degree slot missing")),
            }
        }
    }
    Ok(Adjacency { succ, indeg })
}

/// Уровни DAG по Кану; внутри уровня индексы упорядочены по возрастанию.
/// Kahn levels of the DAG; indices inside a level are in ascending order.
pub(crate) fn levels(plan: &Plan) -> Result<Vec<Vec<u32>>> {
    let Adjacency { succ, mut indeg } = adjacency(plan)?;
    let n = plan.steps.len();
    let mut ready: BinaryHeap<Reverse<u32>> = BinaryHeap::new();
    for (i, &d) in indeg.iter().enumerate() {
        if d == 0 {
            ready.push(Reverse(index_u32(i)?));
        }
    }
    let mut out: Vec<Vec<u32>> = Vec::new();
    let mut done: usize = 0;
    // Итеративный обход без рекурсии. / Iterative, non-recursive traversal.
    while !ready.is_empty() {
        let mut level: Vec<u32> = ready.drain().map(|Reverse(i)| i).collect();
        level.sort_unstable();
        let mut next: BinaryHeap<Reverse<u32>> = BinaryHeap::new();
        for &i in level.iter() {
            let iu = index_usize(i)?;
            if let Some(ss) = succ.get(iu) {
                for &s in ss.iter() {
                    let su = index_usize(s)?;
                    if let Some(d) = indeg.get_mut(su) {
                        *d = d.saturating_sub(1);
                        if *d == 0 {
                            next.push(Reverse(s));
                        }
                    }
                }
            }
            done = done.saturating_add(1);
        }
        out.push(level);
        ready = next;
    }
    if done != n {
        return Err(Error::InvalidModel("plan: cycle in step DAG"));
    }
    Ok(out)
}

/// Топологический порядок шагов (склейка уровней). / Topological order of steps (flattened levels).
pub(crate) fn topo_order(plan: &Plan) -> Result<Vec<u32>> {
    let ls = levels(plan)?;
    let mut out: Vec<u32> = Vec::with_capacity(plan.steps.len());
    for level in ls {
        out.extend(level);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::{Scope, Step};
    use proptest::prelude::*;

    // Константы LCG (Numerical Recipes) для приватного генератора тестов.
    // LCG constants (Numerical Recipes) for the private test generator.
    const LCG_MULT: u64 = 6_364_136_223_846_793_005;
    const LCG_INC: u64 = 1_442_695_040_888_963_407;
    const MAX_TEST_NODES: u64 = 24;
    const EDGE_MOD: u64 = 4;

    fn deps_of(v: &[u32]) -> SmallVec<u32, 4> {
        let mut s: SmallVec<u32, 4> = SmallVec::new();
        for &x in v {
            s.push(x);
        }
        s
    }

    fn verify() -> Step {
        Step::Verify { scope: Scope::All }
    }

    fn plan_with(deps: Vec<SmallVec<u32, 4>>) -> Plan {
        let n = deps.len();
        Plan {
            steps: vec![verify(); n],
            deps,
            waves: Vec::new(),
        }
    }

    fn diamond() -> Plan {
        plan_with(vec![
            deps_of(&[]),
            deps_of(&[0]),
            deps_of(&[0]),
            deps_of(&[1, 2]),
        ])
    }

    fn lcg_next(state: &mut u64) -> u64 {
        *state = state.wrapping_mul(LCG_MULT).wrapping_add(LCG_INC);
        *state
    }

    // Приватный генератор случайного DAG (рёбра только вперёд).
    // Private random DAG generator (forward-only edges).
    fn local_random_dag(seed: u64) -> Plan {
        let mut state = seed;
        let n = 1usize + (lcg_next(&mut state) % MAX_TEST_NODES) as usize;
        let mut deps: Vec<SmallVec<u32, 4>> = Vec::with_capacity(n);
        for i in 0..n {
            let mut d: SmallVec<u32, 4> = SmallVec::new();
            for j in 0..i {
                if lcg_next(&mut state) % EDGE_MOD == 0 {
                    d.push(j as u32);
                }
            }
            deps.push(d);
        }
        plan_with(deps)
    }

    fn covers_all(plan: &Plan, w: &[Vec<u32>]) -> bool {
        let mut seen: Vec<bool> = vec![false; plan.steps.len()];
        for wave in w {
            for &s in wave {
                let Ok(su) = usize::try_from(s) else {
                    return false;
                };
                let Some(flag) = seen.get_mut(su) else {
                    return false;
                };
                if *flag {
                    return false;
                }
                *flag = true;
            }
        }
        seen.iter().all(|&b| b)
    }

    fn deps_precede(plan: &Plan, w: &[Vec<u32>]) -> bool {
        let mut level_of: Vec<usize> = vec![usize::MAX; plan.steps.len()];
        for (li, wave) in w.iter().enumerate() {
            for &s in wave {
                let Ok(su) = usize::try_from(s) else {
                    return false;
                };
                if let Some(slot) = level_of.get_mut(su) {
                    *slot = li;
                }
            }
        }
        for (i, ds) in plan.deps.iter().enumerate() {
            let Some(&li) = level_of.get(i) else {
                return false;
            };
            for &p in ds.iter() {
                let Ok(pu) = usize::try_from(p) else {
                    return false;
                };
                let Some(&pl) = level_of.get(pu) else {
                    return false;
                };
                if pl >= li {
                    return false;
                }
            }
        }
        true
    }

    #[test]
    fn empty_plan_has_no_waves() {
        let p = plan_with(Vec::new());
        assert!(waves(&p).is_empty());
        let s = schedule(&p, 4);
        assert!(s.assignment.is_empty());
    }

    #[test]
    fn chain_produces_one_step_per_wave() {
        let p = plan_with(vec![deps_of(&[]), deps_of(&[0]), deps_of(&[1])]);
        assert_eq!(waves(&p), vec![vec![0], vec![1], vec![2]]);
    }

    #[test]
    fn independent_steps_share_one_wave() {
        let p = plan_with(vec![deps_of(&[]), deps_of(&[]), deps_of(&[])]);
        assert_eq!(waves(&p), vec![vec![0, 1, 2]]);
    }

    #[test]
    fn diamond_levels_are_topological() {
        let p = diamond();
        let w = waves(&p);
        assert_eq!(w, vec![vec![0], vec![1, 2], vec![3]]);
        assert!(covers_all(&p, &w));
        assert!(deps_precede(&p, &w));
    }

    #[test]
    fn duplicate_edges_are_collapsed() {
        let p = plan_with(vec![deps_of(&[]), deps_of(&[0, 0, 0])]);
        assert_eq!(waves(&p), vec![vec![0], vec![1]]);
    }

    #[test]
    fn cycle_yields_empty_waves() {
        let p = plan_with(vec![deps_of(&[1]), deps_of(&[0])]);
        assert!(waves(&p).is_empty());
        assert!(levels(&p).is_err());
    }

    #[test]
    fn self_loop_yields_empty_waves() {
        let p = plan_with(vec![deps_of(&[0])]);
        assert!(waves(&p).is_empty());
    }

    #[test]
    fn dangling_dependency_yields_empty_waves() {
        let p = plan_with(vec![deps_of(&[]), deps_of(&[7])]);
        assert!(waves(&p).is_empty());
    }

    #[test]
    fn deps_length_mismatch_yields_empty_waves() {
        let mut p = diamond();
        p.deps.pop();
        assert!(waves(&p).is_empty());
    }

    #[test]
    fn topo_order_matches_flattened_waves() {
        let p = diamond();
        let order = topo_order(&p).unwrap();
        let flat: Vec<u32> = waves(&p).into_iter().flatten().collect();
        assert_eq!(order, flat);
    }

    #[test]
    fn schedule_waves_do_not_depend_on_thread_count() {
        let p = diamond();
        let s1 = schedule(&p, 1);
        let s4 = schedule(&p, 4);
        let s16 = schedule(&p, 16);
        assert_eq!(s1.waves, s4.waves);
        assert_eq!(s1.waves, s16.waves);
    }

    #[test]
    fn schedule_assignment_is_within_lane_count() {
        let p = diamond();
        let s = schedule(&p, 4);
        let lanes = if cfg!(feature = "parallel") { 4 } else { 1 };
        assert_eq!(s.assignment.len(), p.steps.len());
        assert!(s.assignment.iter().all(|&a| a < lanes));
    }

    #[test]
    fn zero_threads_behaves_as_single_thread() {
        let p = diamond();
        let s0 = schedule(&p, 0);
        let s1 = schedule(&p, 1);
        assert_eq!(s0, s1);
    }

    #[test]
    fn schedule_is_deterministic_for_same_inputs() {
        let p = diamond();
        assert_eq!(schedule(&p, 3), schedule(&p, 3));
    }

    #[test]
    fn invalid_plan_schedule_has_zero_assignment() {
        let p = plan_with(vec![deps_of(&[1]), deps_of(&[0])]);
        let s = schedule(&p, 4);
        assert!(s.waves.is_empty());
        assert_eq!(s.assignment, vec![0, 0]);
    }

    #[test]
    #[ignore]
    // Запуск / run: cargo test -p ogcs-planner -- --ignored
    fn long_chain_of_100k_steps_does_not_recurse() {
        const N: usize = 100_000;
        let mut deps: Vec<SmallVec<u32, 4>> = Vec::with_capacity(N);
        deps.push(deps_of(&[]));
        for i in 1..N {
            deps.push(deps_of(&[(i as u32).saturating_sub(1)]));
        }
        let p = plan_with(deps);
        let w = waves(&p);
        assert_eq!(w.len(), N);
        assert!(p.critical_path_cost() > 0);
    }

    proptest! {
        #[test]
        fn random_dag_waves_are_topological(seed in 0u64..10_000) {
            let p = local_random_dag(seed);
            let w = waves(&p);
            prop_assert!(covers_all(&p, &w));
            prop_assert!(deps_precede(&p, &w));
            let s1 = schedule(&p, 1);
            let s4 = schedule(&p, 4);
            prop_assert_eq!(s1.waves, s4.waves);
        }
    }
}
