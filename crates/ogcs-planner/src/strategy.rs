// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/strategy.rs
// Назначение: выбор метода блока по размеру, обусловленности и истории сходимости.
// Purpose   : block method selection by size, conditioning and convergence history.
//
// Математика: MATH.md §12.1 (Newton), §12.3 (LM), §12.4 (Dogleg), §12.6 (min-norm),
//             §12.7 (L-BFGS), §12.8 (active set), §12.9 (гомотопия), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: контракт Subsystem не раскрыт во входных данных, поэтому решение принимается
//            по BlockInfo и SolveHistory; параметр sub сохранён в сигнатуре контракта.
// Assumption: the Subsystem contract is not exposed in the input, so the decision uses
//             BlockInfo and SolveHistory; the sub parameter is kept in the contract signature.
// Допущение: пороги обусловленности COND_WELL/COND_MODERATE — именованные умолчания,
//            калибруются бенчмарком (DECISIONS.md Q-003); COND_SINGULAR = 1/TAU_RANK.
// Assumption: the conditioning thresholds COND_WELL/COND_MODERATE are named defaults
//             calibrated by benchmark (DECISIONS.md Q-003); COND_SINGULAR = 1/TAU_RANK.

use ogcs_decompose::Subsystem;

use crate::step::Method;

/// Порог плотного решателя, `MATH.md` §20: DENSE_LIMIT = 64.
/// Dense solver threshold, `MATH.md` §20: DENSE_LIMIT = 64.
pub(crate) const DENSE_LIMIT: usize = 64;
/// Лимит итераций Ньютона, `MATH.md` §20: NEWTON_MAX_ITERS = 20.
/// Newton iteration limit, `MATH.md` §20: NEWTON_MAX_ITERS = 20.
pub(crate) const NEWTON_MAX_ITERS: u32 = 20;
/// Лимит итераций LM (Precise), `MATH.md` §20: LM_MAX_ITERS = 50.
/// LM iteration limit (Precise), `MATH.md` §20: LM_MAX_ITERS = 50.
pub(crate) const LM_MAX_ITERS: u32 = 50;
/// Лимит шагов продолжения, `MATH.md` §20: HOMOTOPY_MAX_STEPS = 64.
/// Continuation step limit, `MATH.md` §20: HOMOTOPY_MAX_STEPS = 64.
pub(crate) const HOMOTOPY_MAX_STEPS: u32 = 64;
/// Память L-BFGS, `MATH.md` §20: LBFGS_M = 10.
/// L-BFGS memory depth, `MATH.md` §20: LBFGS_M = 10.
pub(crate) const LBFGS_M: u32 = 10;
/// Порог численного ранга, `MATH.md` §20: TAU_RANK = 1e-12.
/// Numerical rank threshold, `MATH.md` §20: TAU_RANK = 1e-12.
pub(crate) const TAU_RANK: f64 = 1.0e-12;

/// Хорошо обусловленный блок: Ньютон допустим (`MATH.md` §12.1).
/// Well-conditioned block: Newton is admissible (`MATH.md` §12.1).
const COND_WELL: f64 = 1.0e3;
/// Умеренная обусловленность: доверительная область Dogleg (`MATH.md` §12.4).
/// Moderate conditioning: the Dogleg trust region (`MATH.md` §12.4).
const COND_MODERATE: f64 = 1.0e6;
/// Численно вырожденный блок: κ ≥ 1/τ_rank (`MATH.md` §9, §20).
/// Numerically singular block: κ ≥ 1/τ_rank (`MATH.md` §9, §20).
const COND_SINGULAR: f64 = 1.0 / TAU_RANK;
/// Признак разреженности: ненулей на переменную не больше этого числа.
/// Sparsity criterion: at most this many nonzeros per variable.
const SPARSE_NNZ_PER_VAR: usize = 8;
/// Тёплый старт: не более стольких итераций в прошлый раз (`MATH.md` §19: 1–3).
/// Warm start: at most this many iterations last time (`MATH.md` §19: 1–3).
const WARM_START_ITERS: u32 = 3;
/// Сколько отказов дают одну ступень эскалации.
/// How many failures make one escalation rung.
const FAILURES_PER_RUNG: u8 = 2;
/// Максимум ступеней эскалации за один вызов (длина лестницы).
/// Maximum escalation rungs per call (the ladder length).
const MAX_ESCALATION_RUNGS: u32 = 3;
/// Жёсткая граница цикла построения лестницы. / Hard bound of the ladder-building loop.
const LADDER_MAX_STEPS: u32 = 8;

/// Сведения о блоке, нужные для выбора метода и оценки стоимости.
/// Block facts required for method selection and cost estimation.
///
/// # Математика / Math
/// `MATH.md` §9: κ = σ₁/σₙ; §12: выбор метода по форме и обусловленности.
/// `MATH.md` §9: κ = σ₁/σₙ; §12: method choice by shape and conditioning.
///
/// # Единицы / Units
/// size и nnz — счётчики; condition безразмерна. / size and nnz are counts; condition is dimensionless.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BlockInfo {
    /// Число неизвестных блока. / Number of unknowns in the block.
    pub size: usize,
    /// Число ненулевых элементов якобиана. / Number of Jacobian nonzeros.
    pub nnz: usize,
    /// Квадратный ли блок (число уравнений равно числу неизвестных).
    /// Whether the block is square (equations equal unknowns).
    pub square: bool,
    /// Оценка числа обусловленности; неfinite трактуется как вырождение.
    /// Condition number estimate; a non-finite value is treated as singular.
    pub condition: f64,
    /// Есть ли неравенства (`MATH.md` §12.8). / Whether inequalities are present (`MATH.md` §12.8).
    pub has_ineq: bool,
    /// Есть ли мягкие ограничения (`MATH.md` §6). / Whether soft constraints are present (`MATH.md` §6).
    pub has_soft: bool,
}

/// История решения блока для эскалации и тёплого старта.
/// Block solve history used for escalation and warm start.
///
/// # Математика / Math
/// `MATH.md` §12.12: стагнация, перезапуск; §12.9: гомотопия последней ступенью.
/// `MATH.md` §12.12: stagnation, restart; §12.9: homotopy as the last rung.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SolveHistory {
    /// Метод прошлого запуска. / Method of the previous run.
    pub last_method: Method,
    /// Число итераций прошлого запуска. / Iteration count of the previous run.
    pub last_iters: u32,
    /// Число подряд идущих отказов. / Number of consecutive failures.
    pub failures: u8,
}

/// Выбор основного метода и упорядоченной лестницы запасных методов для блока.
/// Selection of the primary method and the ordered ladder of fallbacks for a block.
///
/// # Математика / Math
/// `MATH.md` §12.1–§12.9; лестница ARCHITECTURE.md §8: Newton → Dogleg/LM → LM → гомотопия.
/// `MATH.md` §12.1–§12.9; the ladder of ARCHITECTURE.md §8: Newton → Dogleg/LM → LM → homotopy.
///
/// # Единицы / Units
/// Все пороги безразмерны; допуски ранга — из `MATH.md` §20.
/// All thresholds are dimensionless; rank tolerances come from `MATH.md` §20.
///
/// # Ошибки / Errors
/// Ошибок нет: функция тотальна, NaN/∞ обусловленности трактуется как вырождение.
/// No errors: the function is total; NaN/∞ conditioning is treated as a degeneracy.
///
/// # Вырождения / Degeneracies
/// Пустой блок (size = 0) — тривиальный Ньютон без запасных методов.
/// An empty block (size = 0) — trivial Newton with no fallbacks.
///
/// # Сложность / Complexity
/// O(1), без аллокаций в цикле построения лестницы (≤ 8 шагов).
/// O(1), no allocations inside the ladder loop (≤ 8 steps).
pub fn choose_method(
    sub: &Subsystem,
    info: &BlockInfo,
    h: &SolveHistory,
) -> (Method, Vec<Method>) {
    // Контракт Subsystem не раскрыт: структурные подсказки блока недоступны.
    // The Subsystem contract is not exposed: structural block hints are unavailable.
    let _ = sub;
    select(info, h)
}

/// Чистая логика выбора, отделённая от непрозрачного типа Subsystem.
/// Pure selection logic separated from the opaque Subsystem type.
fn select(info: &BlockInfo, h: &SolveHistory) -> (Method, Vec<Method>) {
    if info.size == 0 {
        return (Method::Newton, Vec::new());
    }
    let mut primary = base_method(info);
    if h.failures == 0 && h.last_iters <= WARM_START_ITERS && warm_allowed(h.last_method, info) {
        primary = h.last_method;
    }
    let rungs = escalation_rungs(h);
    let mut k: u32 = 0;
    while k < rungs {
        primary = next_rung(primary);
        k = k.saturating_add(1);
    }
    let fallbacks = ladder_after(primary, info);
    (primary, fallbacks)
}

/// Базовый метод по форме блока и обусловленности.
/// Base method from the block shape and conditioning.
fn base_method(info: &BlockInfo) -> Method {
    if info.has_ineq {
        return Method::ActiveSet;
    }
    if !info.square {
        return Method::MinimumNorm;
    }
    if !info.condition.is_finite() || info.condition >= COND_SINGULAR {
        return Method::LevenbergMarquardt;
    }
    if info.size > DENSE_LIMIT {
        let sparse = info.nnz <= info.size.saturating_mul(SPARSE_NNZ_PER_VAR);
        if sparse && info.condition <= COND_WELL {
            return Method::Lbfgs;
        }
        return Method::LevenbergMarquardt;
    }
    if info.has_soft {
        return Method::LevenbergMarquardt;
    }
    if info.condition <= COND_WELL {
        Method::Newton
    } else if info.condition <= COND_MODERATE {
        Method::Dogleg
    } else {
        Method::LevenbergMarquardt
    }
}

/// Допустим ли метод как тёплый старт для данного блока.
/// Whether a method is admissible as a warm start for this block.
fn warm_allowed(m: Method, info: &BlockInfo) -> bool {
    match m {
        Method::Newton => {
            info.square
                && !info.has_ineq
                && !info.has_soft
                && info.size <= DENSE_LIMIT
                && info.condition.is_finite()
                && info.condition <= COND_WELL
        }
        Method::Dogleg => {
            info.square && !info.has_ineq && !info.has_soft && info.size <= DENSE_LIMIT
        }
        Method::LevenbergMarquardt => !info.has_ineq,
        Method::MinimumNorm => !info.square && !info.has_ineq,
        Method::Lbfgs => !info.has_ineq && info.size > DENSE_LIMIT,
        Method::ActiveSet => info.has_ineq,
        Method::Homotopy => false,
    }
}

/// Лимит итераций метода для детектора стагнации.
/// Iteration limit of a method for the stagnation detector.
fn iteration_cap(m: Method) -> u32 {
    match m {
        Method::Newton => NEWTON_MAX_ITERS,
        Method::Homotopy => HOMOTOPY_MAX_STEPS,
        _ => LM_MAX_ITERS,
    }
}

/// Сколько ступеней эскалации накоплено по истории.
/// How many escalation rungs the history has accumulated.
fn escalation_rungs(h: &SolveHistory) -> u32 {
    let per_failures = u32::from(h.failures) / u32::from(FAILURES_PER_RUNG);
    let stagnation = u32::from(h.last_iters >= iteration_cap(h.last_method));
    per_failures
        .saturating_add(stagnation)
        .min(MAX_ESCALATION_RUNGS)
}

/// Следующая ступень лестницы; гомотопия — поглощающее состояние.
/// The next rung of the ladder; homotopy is the absorbing state.
fn next_rung(m: Method) -> Method {
    match m {
        Method::Newton => Method::Dogleg,
        Method::Dogleg => Method::LevenbergMarquardt,
        Method::LevenbergMarquardt => Method::Homotopy,
        Method::MinimumNorm => Method::LevenbergMarquardt,
        Method::Lbfgs => Method::LevenbergMarquardt,
        Method::ActiveSet => Method::LevenbergMarquardt,
        Method::Homotopy => Method::Homotopy,
    }
}

/// Упорядоченные запасные методы после основного, гомотопия всегда последняя.
/// Ordered fallbacks after the primary method, homotopy always last.
fn ladder_after(primary: Method, info: &BlockInfo) -> Vec<Method> {
    if primary == Method::Homotopy {
        return Vec::new();
    }
    let mut out: Vec<Method> = Vec::new();
    let mut cur = next_rung(primary);
    let mut guard: u32 = 0;
    while guard < LADDER_MAX_STEPS {
        if cur != primary && !out.contains(&cur) {
            out.push(cur);
        }
        if cur == Method::Homotopy {
            break;
        }
        cur = next_rung(cur);
        guard = guard.saturating_add(1);
    }
    if !info.square && primary != Method::MinimumNorm && !out.contains(&Method::MinimumNorm) {
        let pos = out
            .iter()
            .position(|&m| m == Method::Homotopy)
            .unwrap_or(out.len());
        out.insert(pos, Method::MinimumNorm);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info(size: usize, square: bool, condition: f64) -> BlockInfo {
        BlockInfo {
            size,
            nnz: size.saturating_mul(4),
            square,
            condition,
            has_ineq: false,
            has_soft: false,
        }
    }

    fn fresh() -> SolveHistory {
        SolveHistory {
            last_method: Method::Newton,
            last_iters: 0,
            failures: 0,
        }
    }

    #[test]
    fn small_well_conditioned_square_block_uses_newton() {
        let (m, fb) = select(&info(6, true, 1.0), &fresh());
        assert_eq!(m, Method::Newton);
        assert_eq!(fb.last().copied(), Some(Method::Homotopy));
    }

    #[test]
    fn moderate_conditioning_uses_dogleg() {
        let (m, _) = select(&info(6, true, 1.0e4), &fresh());
        assert_eq!(m, Method::Dogleg);
    }

    #[test]
    fn bad_conditioning_uses_lm() {
        let (m, _) = select(&info(6, true, 1.0e8), &fresh());
        assert_eq!(m, Method::LevenbergMarquardt);
    }

    #[test]
    fn singular_conditioning_uses_lm() {
        let (m, _) = select(&info(6, true, 1.0e13), &fresh());
        assert_eq!(m, Method::LevenbergMarquardt);
    }

    #[test]
    fn non_finite_conditioning_is_treated_as_singular() {
        let (m, _) = select(&info(6, true, f64::NAN), &fresh());
        assert_eq!(m, Method::LevenbergMarquardt);
        let (m2, _) = select(&info(6, true, f64::INFINITY), &fresh());
        assert_eq!(m2, Method::LevenbergMarquardt);
    }

    #[test]
    fn non_square_block_uses_minimum_norm() {
        let (m, fb) = select(&info(6, false, 1.0), &fresh());
        assert_eq!(m, Method::MinimumNorm);
        assert_eq!(fb.last().copied(), Some(Method::Homotopy));
    }

    #[test]
    fn inequalities_use_active_set() {
        let mut i = info(6, true, 1.0);
        i.has_ineq = true;
        let (m, _) = select(&i, &fresh());
        assert_eq!(m, Method::ActiveSet);
    }

    #[test]
    fn soft_constraints_use_weighted_lm() {
        let mut i = info(6, true, 1.0);
        i.has_soft = true;
        let (m, _) = select(&i, &fresh());
        assert_eq!(m, Method::LevenbergMarquardt);
    }

    #[test]
    fn large_sparse_block_uses_lbfgs() {
        let mut i = info(1000, true, 1.0);
        i.nnz = 4000;
        let (m, _) = select(&i, &fresh());
        assert_eq!(m, Method::Lbfgs);
    }

    #[test]
    fn large_dense_block_uses_lm() {
        let mut i = info(1000, true, 1.0);
        i.nnz = 900_000;
        let (m, _) = select(&i, &fresh());
        assert_eq!(m, Method::LevenbergMarquardt);
    }

    #[test]
    fn empty_block_is_trivial() {
        let (m, fb) = select(&info(0, true, 1.0), &fresh());
        assert_eq!(m, Method::Newton);
        assert!(fb.is_empty());
    }

    #[test]
    fn warm_start_reuses_successful_method() {
        let h = SolveHistory {
            last_method: Method::LevenbergMarquardt,
            last_iters: 2,
            failures: 0,
        };
        let (m, _) = select(&info(6, true, 1.0), &h);
        assert_eq!(m, Method::LevenbergMarquardt);
    }

    #[test]
    fn warm_start_rejects_inadmissible_method() {
        let h = SolveHistory {
            last_method: Method::Newton,
            last_iters: 1,
            failures: 0,
        };
        let (m, _) = select(&info(6, false, 1.0), &h);
        assert_eq!(m, Method::MinimumNorm);
    }

    #[test]
    fn failures_escalate_the_ladder() {
        let h = SolveHistory {
            last_method: Method::Newton,
            last_iters: 3,
            failures: 4,
        };
        let (m, _) = select(&info(6, true, 1.0), &h);
        assert_eq!(m, Method::LevenbergMarquardt);
    }

    #[test]
    fn many_failures_end_at_homotopy() {
        let h = SolveHistory {
            last_method: Method::Newton,
            last_iters: 3,
            failures: 200,
        };
        let (m, fb) = select(&info(6, true, 1.0), &h);
        assert_eq!(m, Method::Homotopy);
        assert!(fb.is_empty());
    }

    #[test]
    fn iteration_cap_counts_as_stagnation() {
        let h = SolveHistory {
            last_method: Method::Newton,
            last_iters: NEWTON_MAX_ITERS,
            failures: 0,
        };
        let (m, _) = select(&info(6, true, 1.0), &h);
        assert_eq!(m, Method::Dogleg);
    }

    #[test]
    fn fallbacks_are_unique_and_end_with_homotopy() {
        let cases = [
            info(6, true, 1.0),
            info(6, true, 1.0e4),
            info(6, true, 1.0e9),
            info(6, false, 1.0),
            info(1000, true, 1.0),
        ];
        for i in cases.iter() {
            let (m, fb) = select(i, &fresh());
            assert!(!fb.contains(&m));
            let mut uniq = fb.clone();
            uniq.sort_unstable();
            uniq.dedup();
            assert_eq!(uniq.len(), fb.len());
            if !fb.is_empty() {
                assert_eq!(fb.last().copied(), Some(Method::Homotopy));
            }
        }
    }

    #[test]
    fn underdetermined_fallbacks_keep_minimum_norm() {
        let h = SolveHistory {
            last_method: Method::MinimumNorm,
            last_iters: LM_MAX_ITERS,
            failures: 2,
        };
        let (m, fb) = select(&info(6, false, 1.0), &h);
        assert_eq!(m, Method::Homotopy);
        assert!(fb.is_empty());
        let h2 = SolveHistory {
            last_method: Method::MinimumNorm,
            last_iters: 1,
            failures: 2,
        };
        let (m2, fb2) = select(&info(6, false, 1.0), &h2);
        assert_eq!(m2, Method::LevenbergMarquardt);
        assert!(fb2.contains(&Method::MinimumNorm));
        assert_eq!(fb2.last().copied(), Some(Method::Homotopy));
    }

    #[test]
    fn selection_is_deterministic() {
        let i = info(6, true, 1.0e4);
        let h = fresh();
        assert_eq!(select(&i, &h), select(&i, &h));
    }
}
