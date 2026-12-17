// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/cost_model.rs
// Назначение: оценка стоимости шага в флопах и микросекундах по размеру блока и методу.
// Purpose   : step cost estimation in flops and microseconds from block size and method.
//
// Математика: MATH.md §19 (сложности), §9 (плотные O(k³)), §10 (разреженные ≈O(n^1.5)),
//             §20 (лимиты итераций)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: FLOPS_PER_MICRO, стоимости элементарных операций и число раундов активного
//            набора — именованные умолчания модели стоимости, калибруются бенчмарком
//            (DECISIONS.md Q-003, D-020). Это оценки для планирования, не измерения.
// Assumption: FLOPS_PER_MICRO, elementary operation costs and the active-set round count
//             are named cost-model defaults calibrated by benchmark (DECISIONS.md Q-003,
//             D-020). These are planning estimates, not measurements.
// Допущение: шаги RigidPlacement и Analytic не покрыты unit-тестами, потому что
//            Transform3/AnalyticPattern нельзя построить без контрактов их владельцев.
// Assumption: RigidPlacement and Analytic steps are not covered by unit tests because
//             Transform3/AnalyticPattern cannot be constructed without their owners' contracts.

use crate::step::{Method, Step};
use crate::strategy::{
    BlockInfo, DENSE_LIMIT, HOMOTOPY_MAX_STEPS, LBFGS_M, LM_MAX_ITERS, NEWTON_MAX_ITERS,
};

/// Консервативная скалярная производительность: 1000 флопов за микросекунду (≈1 GFLOP/s).
/// Conservative scalar throughput: 1000 flops per microsecond (≈1 GFLOP/s).
const FLOPS_PER_MICRO: u64 = 1_000;
/// Накладные расходы на шаг (диспетчеризация, слияние по ID).
/// Per-step overhead (dispatch, merge by ID).
const STEP_OVERHEAD_MICROS: u64 = 1;
/// Флопы на один ненулевой элемент при сборке аналитического якобиана.
/// Flops per nonzero when assembling an analytic Jacobian.
const JAC_FLOPS_PER_NNZ: u64 = 4;
/// Флопы на один ненулевой элемент при вычислении невязок.
/// Flops per nonzero when evaluating residuals.
const RESIDUAL_FLOPS_PER_NNZ: u64 = 2;
/// Флопы на одно уравнение при распространении значений.
/// Flops per equation during value propagation.
const PROPAGATE_FLOPS_PER_EQ: u64 = 8;
/// Флопы замкнутого аналитического шаблона (`MATH.md` §19: микросекунды).
/// Flops of a closed-form analytic pattern (`MATH.md` §19: microseconds).
const ANALYTIC_FLOPS: u64 = 200;
/// Базовые флопы жёсткого размещения (SVD 3×3 по Kabsch, `MATH.md` §15).
/// Base flops of a rigid placement (3×3 SVD by Kabsch, `MATH.md` §15).
const RIGID_BASE_FLOPS: u64 = 512;
/// Флопы на точку кластера при накоплении матрицы Kabsch.
/// Flops per cluster point when accumulating the Kabsch matrix.
const RIGID_FLOPS_PER_POINT: u64 = 48;
/// Числитель плотной факторизации: 2/3·k³ (`MATH.md` §9).
/// Dense factorisation numerator: 2/3·k³ (`MATH.md` §9).
const DENSE_CUBE_NUM: u64 = 2;
/// Знаменатель плотной факторизации. / Dense factorisation denominator.
const DENSE_CUBE_DEN: u64 = 3;
/// Флопы на ненулевой элемент при формировании JᵀJ (`MATH.md` §10).
/// Flops per nonzero when forming JᵀJ (`MATH.md` §10).
const GRAM_FLOPS_PER_NNZ: u64 = 2;
/// Флопы применения весов на переменную (`MATH.md` §12.6).
/// Flops of applying weights per variable (`MATH.md` §12.6).
const WEIGHT_APPLY_FLOPS: u64 = 2;
/// Число пересмотров рабочего набора (`MATH.md` §12.8).
/// Number of active-set revisions (`MATH.md` §12.8).
const ACTIVE_SET_ROUNDS: u64 = 3;
/// Итераций корректора на шаг продолжения (`MATH.md` §12.9: >6 → шаг пополам).
/// Corrector iterations per continuation step (`MATH.md` §12.9: >6 → halve the step).
const HOMOTOPY_CORRECTOR_ITERS: u64 = 6;
/// Множитель двухцикловой рекурсии L-BFGS (`MATH.md` §12.7).
/// Multiplier of the L-BFGS two-loop recursion (`MATH.md` §12.7).
const LBFGS_LOOPS: u64 = 2;

/// Номинальный блок для оценки стоимости, когда BlockInfo неизвестен (минимальный 2×2).
/// Nominal block used when BlockInfo is unknown (the minimal 2×2 case).
pub(crate) const NOMINAL_INFO: BlockInfo = BlockInfo {
    size: 2,
    nnz: 4,
    square: true,
    condition: 1.0,
    has_ineq: false,
    has_soft: false,
};

/// Оценка стоимости шага: флопы и производные от них микросекунды.
/// Step cost estimate: flops and the microseconds derived from them.
///
/// # Математика / Math
/// `MATH.md` §19: плотный блок O(k³) при k ≤ DENSE_LIMIT, разреженный ≈ O(n^1.5);
/// аналитический шаблон — микросекунды; вся система целиком не оценивается.
/// `MATH.md` §19: dense block O(k³) for k ≤ DENSE_LIMIT, sparse ≈ O(n^1.5);
/// an analytic pattern takes microseconds; the whole system is never estimated.
///
/// # Единицы / Units
/// flops — счётчик операций; micros — условные микросекунды модели стоимости.
/// flops is an operation count; micros are nominal microseconds of the cost model.
///
/// # Ошибки / Errors
/// Ошибок нет: вся арифметика насыщающая, деление только на ненулевую константу.
/// No errors: all arithmetic saturates, division is by a nonzero constant only.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cost {
    /// Оценка числа операций с плавающей точкой. / Estimated floating-point operation count.
    pub flops: u64,
    /// Оценка времени в микросекундах. / Estimated time in microseconds.
    pub micros: u64,
}

/// Оценка стоимости шага для блока с описанием `info`.
/// Cost estimate of a step for a block described by `info`.
///
/// # Математика / Math
/// `MATH.md` §19 и §20: лимиты итераций методов задают верхнюю оценку числа факторизаций.
/// `MATH.md` §19 and §20: method iteration limits bound the number of factorisations.
///
/// # Единицы / Units
/// См. `Cost`. / See `Cost`.
///
/// # Ошибки / Errors
/// Ошибок нет: насыщающая арифметика, отсутствие паник при огромных размерах.
/// No errors: saturating arithmetic, no panics for huge sizes.
///
/// # Сложность / Complexity
/// O(1) на шаг. / O(1) per step.
pub fn estimate_cost(step: &Step, info: &BlockInfo) -> Cost {
    let flops = match step {
        Step::Propagate { eqs } => u64_of(eqs.len()).saturating_mul(PROPAGATE_FLOPS_PER_EQ),
        Step::Analytic { .. } => ANALYTIC_FLOPS,
        Step::RigidPlacement { .. } => {
            RIGID_BASE_FLOPS.saturating_add(u64_of(info.size).saturating_mul(RIGID_FLOPS_PER_POINT))
        }
        Step::NumericBlock { method, .. } => numeric_flops(*method, info),
        Step::Verify { .. } => u64_of(info.nnz)
            .saturating_mul(RESIDUAL_FLOPS_PER_NNZ)
            .saturating_add(u64_of(info.size)),
    };
    let micros = STEP_OVERHEAD_MICROS.saturating_add(flops / FLOPS_PER_MICRO);
    Cost { flops, micros }
}

/// Насыщающее преобразование usize → u64. / Saturating usize → u64 conversion.
fn u64_of(v: usize) -> u64 {
    u64::try_from(v).unwrap_or(u64::MAX)
}

/// Стоимость плотной факторизации 2/3·k³. / Dense factorisation cost 2/3·k³.
fn dense_factor_flops(n: u64) -> u64 {
    n.saturating_mul(n)
        .saturating_mul(n)
        .saturating_mul(DENSE_CUBE_NUM)
        / DENSE_CUBE_DEN
}

/// Стоимость разреженной факторизации ≈ n^1.5 (2D-сетки, `MATH.md` §19).
/// Sparse factorisation cost ≈ n^1.5 (2D meshes, `MATH.md` §19).
fn sparse_factor_flops(n: u64) -> u64 {
    let nf = n as f64;
    let est = nf * nf.sqrt();
    if est.is_finite() {
        est as u64
    } else {
        u64::MAX
    }
}

/// Верхняя оценка флопов численного метода на блоке.
/// Upper bound of the flops of a numerical method on a block.
fn numeric_flops(method: Method, info: &BlockInfo) -> u64 {
    let n = u64_of(info.size);
    let nnz = u64_of(info.nnz);
    if n == 0 {
        return 0;
    }
    let jac = nnz.saturating_mul(JAC_FLOPS_PER_NNZ);
    let gram = nnz.saturating_mul(GRAM_FLOPS_PER_NNZ);
    let factor = if info.size <= DENSE_LIMIT {
        dense_factor_flops(n)
    } else {
        sparse_factor_flops(n)
    };
    let per_iter = jac.saturating_add(gram).saturating_add(factor);
    match method {
        Method::Newton => {
            u64::from(NEWTON_MAX_ITERS).saturating_mul(jac.saturating_add(factor))
        }
        Method::Dogleg | Method::LevenbergMarquardt => {
            u64::from(LM_MAX_ITERS).saturating_mul(per_iter)
        }
        Method::MinimumNorm => u64::from(LM_MAX_ITERS)
            .saturating_mul(per_iter.saturating_add(n.saturating_mul(WEIGHT_APPLY_FLOPS))),
        Method::Lbfgs => u64::from(LM_MAX_ITERS).saturating_mul(
            jac.saturating_add(
                u64::from(LBFGS_M)
                    .saturating_mul(n)
                    .saturating_mul(LBFGS_LOOPS),
            ),
        ),
        Method::ActiveSet => ACTIVE_SET_ROUNDS
            .saturating_mul(u64::from(LM_MAX_ITERS))
            .saturating_mul(per_iter),
        Method::Homotopy => u64::from(HOMOTOPY_MAX_STEPS)
            .saturating_mul(HOMOTOPY_CORRECTOR_ITERS)
            .saturating_mul(per_iter),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::Scope;

    fn info(size: usize, nnz: usize) -> BlockInfo {
        BlockInfo {
            size,
            nnz,
            square: true,
            condition: 1.0,
            has_ineq: false,
            has_soft: false,
        }
    }

    fn numeric(m: Method) -> Step {
        Step::NumericBlock {
            sub: 0,
            method: m,
            fallbacks: vec![Method::Homotopy],
        }
    }

    #[test]
    fn numeric_step_has_positive_cost() {
        let c = estimate_cost(&numeric(Method::LevenbergMarquardt), &info(8, 32));
        assert!(c.flops > 0);
        assert!(c.micros >= STEP_OVERHEAD_MICROS);
    }

    #[test]
    fn empty_propagate_costs_only_overhead() {
        let s = Step::Propagate { eqs: Vec::new() };
        let c = estimate_cost(&s, &info(4, 8));
        assert_eq!(c.flops, 0);
        assert_eq!(c.micros, STEP_OVERHEAD_MICROS);
    }

    #[test]
    fn verify_cost_grows_with_nnz() {
        let s = Step::Verify { scope: Scope::All };
        let a = estimate_cost(&s, &info(4, 8));
        let b = estimate_cost(&s, &info(4, 800));
        assert!(b.flops > a.flops);
        assert!(b.micros >= a.micros);
    }

    #[test]
    fn dense_cost_grows_with_block_size() {
        let s = numeric(Method::LevenbergMarquardt);
        let a = estimate_cost(&s, &info(8, 32));
        let b = estimate_cost(&s, &info(64, 256));
        assert!(b.flops > a.flops);
    }

    #[test]
    fn sparse_branch_is_used_above_dense_limit() {
        let c = estimate_cost(&numeric(Method::LevenbergMarquardt), &info(1000, 4000));
        assert!(c.flops > 0);
        assert!(c.micros > STEP_OVERHEAD_MICROS);
    }

    #[test]
    fn homotopy_is_more_expensive_than_lm() {
        let i = info(16, 64);
        let lm = estimate_cost(&numeric(Method::LevenbergMarquardt), &i);
        let hm = estimate_cost(&numeric(Method::Homotopy), &i);
        assert!(hm.flops > lm.flops);
    }

    #[test]
    fn lbfgs_avoids_factorisation_cost() {
        let i = info(1000, 4000);
        let lb = estimate_cost(&numeric(Method::Lbfgs), &i);
        let lm = estimate_cost(&numeric(Method::LevenbergMarquardt), &i);
        assert!(lb.flops < lm.flops);
    }

    #[test]
    fn active_set_costs_more_than_single_lm_run() {
        let i = info(16, 64);
        let lm = estimate_cost(&numeric(Method::LevenbergMarquardt), &i);
        let aset = estimate_cost(&numeric(Method::ActiveSet), &i);
        assert!(aset.flops > lm.flops);
    }

    #[test]
    fn minimum_norm_adds_weight_application() {
        let i = info(16, 64);
        let lm = estimate_cost(&numeric(Method::LevenbergMarquardt), &i);
        let mn = estimate_cost(&numeric(Method::MinimumNorm), &i);
        assert!(mn.flops > lm.flops);
    }

    #[test]
    fn zero_size_block_has_no_numeric_flops() {
        let c = estimate_cost(&numeric(Method::LevenbergMarquardt), &info(0, 0));
        assert_eq!(c.flops, 0);
        assert_eq!(c.micros, STEP_OVERHEAD_MICROS);
    }

    #[test]
    fn huge_sizes_saturate_without_panic() {
        let c = estimate_cost(&numeric(Method::Homotopy), &info(usize::MAX, usize::MAX));
        assert!(c.flops > 0);
        assert!(c.micros > 0);
    }

    #[test]
    fn nominal_info_is_small_and_square() {
        assert!(NOMINAL_INFO.square);
        assert!(NOMINAL_INFO.size <= DENSE_LIMIT);
    }

    #[test]
    fn cost_is_deterministic() {
        let s = numeric(Method::ActiveSet);
        let i = info(12, 48);
        assert_eq!(estimate_cost(&s, &i), estimate_cost(&s, &i));
    }

    #[test]
    fn micros_are_monotone_in_flops() {
        let i = info(32, 128);
        let a = estimate_cost(&numeric(Method::Newton), &i);
        let b = estimate_cost(&numeric(Method::LevenbergMarquardt), &i);
        assert!(a.flops <= b.flops);
        assert!(a.micros <= b.micros);
    }
}
