// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/plan.rs
// Назначение: DAG шагов плана, структурный хеш, доступ к шагу, стоимость критического пути.
// Purpose   : the plan step DAG, structural hash, step access, critical path cost.
//
// Математика: MATH.md §10 (хеш структуры), §13 (топологический порядок), §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Соглашение: deps[i] — индексы шагов-предшественников шага i (рёбра «до»).
// Convention: deps[i] holds indices of predecessor steps of step i ("must run before").
//
// Допущение: Plan не хранит BlockInfo, поэтому critical_path_cost использует номинальную
//            оценку стоимости шага (NOMINAL_INFO из cost_model).
// Assumption: Plan carries no BlockInfo, so critical_path_cost uses a nominal per-step
//             cost estimate (NOMINAL_INFO from cost_model).

use core::hash::Hasher;

use ogcs_core::SmallVec;

use crate::cost_model::{estimate_cost, NOMINAL_INFO};
use crate::scheduler;
use crate::step::{hash_step, Scope, Step};

/// Начальное значение FNV-1a 64 (стандартный offset basis).
/// FNV-1a 64 initial value (the standard offset basis).
pub(crate) const FNV_OFFSET_BASIS: u64 = 0xcbf2_9ce4_8422_2325;
/// Простой множитель FNV-1a 64 (стандартный prime).
/// FNV-1a 64 prime multiplier (the standard prime).
pub(crate) const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

/// Детерминированный хешер FNV-1a с фиксированным зерном и порядком байтов little-endian.
/// Deterministic FNV-1a hasher with a fixed seed and little-endian byte order.
///
/// Порядок байтов фиксирован явно, чтобы хеш не зависел от endianness платформы.
/// The byte order is fixed explicitly so the hash does not depend on platform endianness.
pub(crate) struct Fnv1a64 {
    /// Текущее состояние хеша. / Current hash state.
    state: u64,
}

impl Default for Fnv1a64 {
    fn default() -> Self {
        Self {
            state: FNV_OFFSET_BASIS,
        }
    }
}

impl Fnv1a64 {
    /// Подмешивание байтов. / Mix bytes into the state.
    fn mix(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.state ^= u64::from(b);
            self.state = self.state.wrapping_mul(FNV_PRIME);
        }
    }
}

impl Hasher for Fnv1a64 {
    fn finish(&self) -> u64 {
        self.state
    }

    fn write(&mut self, bytes: &[u8]) {
        self.mix(bytes);
    }

    fn write_u8(&mut self, i: u8) {
        self.mix(&i.to_le_bytes());
    }

    fn write_u16(&mut self, i: u16) {
        self.mix(&i.to_le_bytes());
    }

    fn write_u32(&mut self, i: u32) {
        self.mix(&i.to_le_bytes());
    }

    fn write_u64(&mut self, i: u64) {
        self.mix(&i.to_le_bytes());
    }

    fn write_u128(&mut self, i: u128) {
        self.mix(&i.to_le_bytes());
    }

    fn write_usize(&mut self, i: usize) {
        let v = u64::try_from(i).unwrap_or(u64::MAX);
        self.mix(&v.to_le_bytes());
    }

    fn write_i8(&mut self, i: i8) {
        self.mix(&i.to_le_bytes());
    }

    fn write_i16(&mut self, i: i16) {
        self.mix(&i.to_le_bytes());
    }

    fn write_i32(&mut self, i: i32) {
        self.mix(&i.to_le_bytes());
    }

    fn write_i64(&mut self, i: i64) {
        self.mix(&i.to_le_bytes());
    }

    fn write_i128(&mut self, i: i128) {
        self.mix(&i.to_le_bytes());
    }

    fn write_isize(&mut self, i: isize) {
        let v = i64::try_from(i).unwrap_or(i64::MAX);
        self.mix(&v.to_le_bytes());
    }
}

/// Запасной шаг для неверного индекса: проверка ничего не меняет и безопасна.
/// Fallback step for an invalid index: a verification that changes nothing and is safe.
const FALLBACK_STEP: Step = Step::Verify { scope: Scope::All };

/// Исполняемый план: шаги, рёбра зависимостей и параллельные волны.
/// Executable plan: steps, dependency edges and parallel waves.
///
/// # Математика / Math
/// `MATH.md` §13: топологический порядок BTF; §19: стоимость по блокам, не по всей системе.
/// `MATH.md` §13: BTF topological order; §19: cost per block, never for the whole system.
///
/// # Единицы / Units
/// Индексы безразмерны; стоимости — в условных микросекундах модели стоимости.
/// Indices are dimensionless; costs are in nominal microseconds of the cost model.
///
/// # Ошибки / Errors
/// Методы тотальны: неверный индекс даёт запасной шаг, цикл — насыщенную оценку.
/// The methods are total: an invalid index yields the fallback step, a cycle a saturated estimate.
#[derive(Clone, Debug)]
pub struct Plan {
    /// Шаги в порядке создания; индекс шага — его идентификатор внутри плана.
    /// Steps in creation order; a step index is its identifier inside the plan.
    pub steps: Vec<Step>,
    /// deps[i] — предшественники шага i; длина обязана совпадать с steps.
    /// deps[i] — predecessors of step i; the length must match steps.
    pub deps: Vec<SmallVec<u32, 4>>,
    /// Волны: шаги одной волны независимы и исполняются параллельно.
    /// Waves: steps of one wave are independent and execute in parallel.
    pub waves: Vec<Vec<u32>>,
}

impl Plan {
    /// Структурный хеш плана: шаги и рёбра, без числовых значений и без волн.
    /// Structural hash of the plan: steps and edges, without numeric values and without waves.
    ///
    /// # Математика / Math
    /// `MATH.md` §10: ключ кэша — структура, а не значения (ARCHITECTURE.md §9).
    /// `MATH.md` §10: the cache key is the structure, not the values (ARCHITECTURE.md §9).
    ///
    /// Канонизация: список предшественников сортируется и дедуплицируется, поэтому
    /// порядок перечисления рёбер не влияет на ключ.
    /// Canonicalisation: the predecessor list is sorted and deduplicated, so the edge
    /// enumeration order does not affect the key.
    ///
    /// # Сложность / Complexity
    /// O(V + E), без рекурсии. / O(V + E), non-recursive.
    pub fn hash(&self) -> u64 {
        let mut h = Fnv1a64::default();
        h.write_usize(self.steps.len());
        for (i, s) in self.steps.iter().enumerate() {
            h.write_usize(i);
            hash_step(s, &mut h);
            let mut d: SmallVec<u32, 4> = self.deps.get(i).cloned().unwrap_or_default();
            d.sort_unstable();
            d.dedup();
            h.write_usize(d.len());
            for &p in d.iter() {
                h.write_u32(p);
            }
        }
        h.finish()
    }

    /// Шаг по индексу; при выходе за границы — безопасный запасной шаг `Verify(All)`.
    /// Step by index; out of range yields the safe fallback step `Verify(All)`.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: паники запрещены, неверный индекс не прерывает конвейер.
    /// No errors: panics are forbidden, an invalid index does not break the pipeline.
    pub fn step(&self, i: u32) -> &Step {
        let idx = match usize::try_from(i) {
            Ok(v) => v,
            Err(_) => return &FALLBACK_STEP,
        };
        self.steps.get(idx).unwrap_or(&FALLBACK_STEP)
    }

    /// Стоимость критического пути DAG в микросекундах (нижняя оценка времени при
    /// неограниченном числе потоков).
    /// Critical path cost of the DAG in microseconds (a lower bound on the runtime with
    /// an unbounded number of threads).
    ///
    /// # Математика / Math
    /// `MATH.md` §19: стоимость считается по шагам/блокам;最长的 путь — максимум по путям.
    /// `MATH.md` §19: cost is per step/block; the longest path is the maximum over paths.
    ///
    /// # Сложность / Complexity
    /// O(V + E), итеративно (топологический порядок Кана). / O(V + E), iterative (Kahn order).
    ///
    /// # Ошибки / Errors
    /// При некорректном DAG возвращается насыщенная сумма стоимостей всех шагов —
    /// конечная консервативная верхняя оценка вместо паники.
    /// For an invalid DAG the saturated sum of all step costs is returned — a finite
    /// conservative upper bound instead of a panic.
    pub fn critical_path_cost(&self) -> u64 {
        let order = match scheduler::topo_order(self) {
            Ok(o) => o,
            Err(_) => return self.total_cost_saturated(),
        };
        let mut finish: Vec<u64> = vec![0u64; self.steps.len()];
        let mut best: u64 = 0;
        for i in order {
            let k = match usize::try_from(i) {
                Ok(v) => v,
                Err(_) => continue,
            };
            let mut base: u64 = 0;
            if let Some(ds) = self.deps.get(k) {
                for &p in ds.iter() {
                    let pu = match usize::try_from(p) {
                        Ok(v) => v,
                        Err(_) => continue,
                    };
                    if let Some(&f) = finish.get(pu) {
                        base = base.max(f);
                    }
                }
            }
            let c = self
                .steps
                .get(k)
                .map(|s| estimate_cost(s, &NOMINAL_INFO).micros)
                .unwrap_or(0);
            let f = base.saturating_add(c);
            if let Some(slot) = finish.get_mut(k) {
                *slot = f;
            }
            best = best.max(f);
        }
        best
    }

    /// Насыщенная сумма стоимостей всех шагов (оценка для повреждённого DAG).
    /// Saturated sum of all step costs (an estimate for a damaged DAG).
    fn total_cost_saturated(&self) -> u64 {
        let mut acc: u64 = 0;
        for s in self.steps.iter() {
            acc = acc.saturating_add(estimate_cost(s, &NOMINAL_INFO).micros);
        }
        acc
    }

    /// Волны шагов (индексы шагов плана).
    /// Step waves (plan step indices).
    pub fn waves(&self) -> &[Vec<u32>] {
        self.waves.as_slice()
    }
}

/// Строит план по декомпозиции: один `NumericBlock` на подсистему в порядке
/// `decomposition.order`; рёбра — по общим переменным ранее построенных шагов.
/// Builds a plan from a decomposition: one `NumericBlock` per subsystem in
/// `decomposition.order`; edges follow shared variables of earlier steps.
///
/// # Ошибки / Errors
/// `InvalidModel` при несогласованной декомпозиции (подсистема не найдена).
/// `InvalidModel` on an inconsistent decomposition (missing subsystem).
pub fn build_plan(
    _m: &ogcs_model::Model,
    dec: &ogcs_decompose::Decomposition,
    a: &ogcs_analysis::Analysis,
) -> ogcs_core::Result<Plan> {
    use ogcs_core::{DetMap, VarId};

    use crate::step::Method;
    use crate::strategy::{choose_method, BlockInfo, SolveHistory};

    let mut steps: Vec<Step> = Vec::with_capacity(dec.order.len());
    let mut deps: Vec<SmallVec<u32, 4>> = Vec::with_capacity(dec.order.len());
    let mut var_last: DetMap<VarId, u32> = DetMap::new();
    let cond = a.rank.cond_estimate;
    for &sid in &dec.order {
        let Some(sub) = dec.subsystems.iter().find(|s| s.id == sid) else {
            return Err(ogcs_core::Error::InvalidModel("plan: subsystem not found"));
        };
        let info = BlockInfo {
            size: sub.vars.len(),
            nnz: sub.vars.len().saturating_mul(sub.eqs.len()),
            square: sub.is_square(),
            condition: cond,
            has_ineq: false,
            has_soft: false,
        };
        let hist = SolveHistory {
            last_method: Method::LevenbergMarquardt,
            last_iters: 0,
            failures: 0,
        };
        let (method, fallbacks) = choose_method(sub, &info, &hist);
        let mut d: SmallVec<u32, 4> = SmallVec::new();
        for v in sub.vars.iter() {
            if let Some(&prev) = var_last.get(v) {
                if !d.contains(&prev) {
                    d.push(prev);
                }
            }
        }
        d.sort_unstable();
        let idx = steps.len() as u32;
        for v in sub.vars.iter() {
            var_last.insert(*v, idx);
        }
        steps.push(Step::NumericBlock {
            sub: sid,
            method,
            fallbacks,
        });
        deps.push(d);
    }
    let mut plan = Plan {
        steps,
        deps,
        waves: Vec::new(),
    };
    plan.waves = scheduler::waves(&plan);
    Ok(plan)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::Method;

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

    fn numeric(sub: u32, m: Method) -> Step {
        Step::NumericBlock {
            sub,
            method: m,
            fallbacks: vec![Method::Homotopy],
        }
    }

    fn chain() -> Plan {
        Plan {
            steps: vec![verify(), verify(), verify()],
            deps: vec![deps_of(&[]), deps_of(&[0]), deps_of(&[1])],
            waves: Vec::new(),
        }
    }

    fn parallel() -> Plan {
        Plan {
            steps: vec![verify(), verify(), verify()],
            deps: vec![deps_of(&[]), deps_of(&[]), deps_of(&[])],
            waves: Vec::new(),
        }
    }

    #[test]
    fn hash_is_stable_across_calls() {
        let p = chain();
        assert_eq!(p.hash(), p.hash());
    }

    #[test]
    fn hash_ignores_waves_field() {
        let mut a = chain();
        let mut b = chain();
        a.waves = vec![vec![0], vec![1], vec![2]];
        b.waves = vec![vec![0, 1, 2]];
        assert_eq!(a.hash(), b.hash());
    }

    #[test]
    fn hash_ignores_edge_enumeration_order() {
        let mut a = Plan {
            steps: vec![verify(), verify(), verify()],
            deps: vec![deps_of(&[]), deps_of(&[]), deps_of(&[0, 1])],
            waves: Vec::new(),
        };
        let b = Plan {
            steps: vec![verify(), verify(), verify()],
            deps: vec![deps_of(&[]), deps_of(&[]), deps_of(&[1, 0])],
            waves: Vec::new(),
        };
        assert_eq!(a.hash(), b.hash());
        a.deps[2] = deps_of(&[1, 1, 0]);
        assert_eq!(a.hash(), b.hash());
    }

    #[test]
    fn hash_changes_with_method() {
        let mut a = Plan {
            steps: vec![numeric(0, Method::Newton)],
            deps: vec![deps_of(&[])],
            waves: Vec::new(),
        };
        let h0 = a.hash();
        a.steps[0] = numeric(0, Method::LevenbergMarquardt);
        assert_ne!(h0, a.hash());
    }

    #[test]
    fn hash_changes_with_edges() {
        let a = chain();
        let b = parallel();
        assert_ne!(a.hash(), b.hash());
    }

    #[test]
    fn step_returns_requested_step() {
        let p = Plan {
            steps: vec![numeric(5, Method::Dogleg)],
            deps: vec![deps_of(&[])],
            waves: Vec::new(),
        };
        match p.step(0) {
            Step::NumericBlock { sub, method, .. } => {
                assert_eq!(*sub, 5);
                assert_eq!(*method, Method::Dogleg);
            }
            _ => panic!("unexpected step kind"),
        }
    }

    #[test]
    fn step_out_of_range_returns_safe_fallback() {
        let p = chain();
        assert!(matches!(p.step(99), Step::Verify { scope: Scope::All }));
        assert!(matches!(
            p.step(u32::MAX),
            Step::Verify { scope: Scope::All }
        ));
    }

    #[test]
    fn critical_path_of_chain_is_sum_of_costs() {
        let p = chain();
        let unit = estimate_cost(&verify(), &NOMINAL_INFO).micros;
        assert_eq!(p.critical_path_cost(), unit.saturating_mul(3));
    }

    #[test]
    fn critical_path_of_parallel_steps_is_single_cost() {
        let p = parallel();
        let unit = estimate_cost(&verify(), &NOMINAL_INFO).micros;
        assert_eq!(p.critical_path_cost(), unit);
    }

    #[test]
    fn critical_path_of_empty_plan_is_zero() {
        let p = Plan {
            steps: Vec::new(),
            deps: Vec::new(),
            waves: Vec::new(),
        };
        assert_eq!(p.critical_path_cost(), 0);
        assert_eq!(p.hash(), p.hash());
    }

    #[test]
    fn critical_path_of_cyclic_plan_is_finite_upper_bound() {
        let p = Plan {
            steps: vec![verify(), verify()],
            deps: vec![deps_of(&[1]), deps_of(&[0])],
            waves: Vec::new(),
        };
        let unit = estimate_cost(&verify(), &NOMINAL_INFO).micros;
        assert_eq!(p.critical_path_cost(), unit.saturating_mul(2));
    }

    #[test]
    fn critical_path_of_diamond_uses_longest_branch() {
        let p = Plan {
            steps: vec![verify(), verify(), verify(), verify()],
            deps: vec![deps_of(&[]), deps_of(&[0]), deps_of(&[0]), deps_of(&[1, 2])],
            waves: Vec::new(),
        };
        let unit = estimate_cost(&verify(), &NOMINAL_INFO).micros;
        assert_eq!(p.critical_path_cost(), unit.saturating_mul(3));
    }

    #[test]
    fn fnv_hasher_is_endian_independent() {
        let mut a = Fnv1a64::default();
        a.write_u32(0x0102_0304);
        let mut b = Fnv1a64::default();
        b.write(&[0x04, 0x03, 0x02, 0x01]);
        assert_eq!(a.finish(), b.finish());
    }
}
