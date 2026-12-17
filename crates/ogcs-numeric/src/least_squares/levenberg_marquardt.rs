// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/least_squares/levenberg_marquardt.rs
// Назначение: метод Левенберга–Марквардта с геодезическим ускорением
//             и масштабированием Марквардта — основной нелинейный решатель.
// Purpose   : Levenberg–Marquardt with geodesic acceleration and Marquardt
//             scaling — the primary nonlinear solver.
//
// Математика: MATH.md §12.3 (LM, ρ, λ, ν, геодезика), §12.11 (масштабирование),
//             §12.12 (сходимость), §11 (разность для f̈), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{Budget, Error, Result, SolveStatus};

use crate::convergence::{check_convergence, default_criteria, IterState};
use crate::linear::{damped_normal_step, v_at, v_set, LinScratch};
use crate::problem::{
    clamp, cost, dims, dot, eval, exhausted, norm2, norm_inf, numerical, rel_step, stats, Problem,
    SolveStats, BUDGET_CHECK_EVERY, EPS_GUARD, FD_H_REL,
};
use crate::stagnation::{Stagnation, StagnationDetector};
use crate::workspace::{assemble, spmv, tspmv, Workspace};

/// Начальный параметр LM, `MATH.md` §20: LM_LAMBDA0 = 1e-3.
/// Initial LM parameter, `MATH.md` §20: LM_LAMBDA0 = 1e-3.
pub(crate) const LM_LAMBDA0: f64 = 1.0e-3;
/// Множитель роста ν, `MATH.md` §20: LM_NU = 2.
/// The ν growth factor, `MATH.md` §20: LM_NU = 2.
pub(crate) const LM_NU: f64 = 2.0;
/// Лимит итераций LM (Precise), `MATH.md` §20: LM_MAX_ITERS = 50.
/// LM iteration cap (Precise), `MATH.md` §20: LM_MAX_ITERS = 50.
pub(crate) const LM_MAX_ITERS: u32 = 50;
/// Порог приёма геодезической поправки, `MATH.md` §20: GEODESIC_RATIO = 0.75.
/// Geodesic correction acceptance threshold, `MATH.md` §20: GEODESIC_RATIO = 0.75.
pub(crate) const GEODESIC_RATIO: f64 = 0.75;
/// Минимальный множитель уменьшения λ (`MATH.md` §12.3: max(1/3, …)).
/// Minimum λ reduction factor (`MATH.md` §12.3: max(1/3, …)).
const LM_MIN_GAIN: f64 = 1.0 / 3.0;
/// Верхняя граница λ (умолчание, защита от бесконечного роста).
/// Upper bound of λ (a default guarding against unbounded growth).
const LAMBDA_MAX: f64 = 1.0e14;

/// Настройки LM. / LM options.
///
/// # Математика / Math
/// `MATH.md` §12.3, §20. / `MATH.md` §12.3, §20.
///
/// # Единицы / Units
/// λ безразмерна (масштабирование Марквардта делает её безразмерной по построению).
/// λ is dimensionless (Marquardt scaling makes it dimensionless by construction).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LmOptions {
    /// Начальное λ. / Initial λ.
    pub lambda0: f64,
    /// Множитель роста λ при отказе. / λ growth factor on rejection.
    pub lambda_up: f64,
    /// Множитель уменьшения λ при успехе. / λ reduction factor on success.
    pub lambda_down: f64,
    /// Лимит итераций. / Iteration cap.
    pub max_iters: u32,
    /// Геодезическое ускорение. / Geodesic acceleration.
    pub geodesic: bool,
    /// Масштабирование Марквардта `D = diag(JᵀJ)`. / Marquardt scaling `D = diag(JᵀJ)`.
    pub marquardt_scaling: bool,
}

impl Default for LmOptions {
    /// Настройки по умолчанию (`MATH.md` §20): `λ0 = 1e-3`, `ν = 2`,
    /// уменьшение `1/3`, 50 итераций, геодезика и масштабирование Марквардта.
    /// Default options (`MATH.md` §20): λ0 = 1e-3, ν = 2, reduction 1/3,
    /// 50 iterations, geodesic acceleration and Marquardt scaling enabled.
    fn default() -> Self {
        Self {
            lambda0: LM_LAMBDA0,
            lambda_up: LM_NU,
            lambda_down: LM_MIN_GAIN,
            max_iters: LM_MAX_ITERS,
            geodesic: true,
            marquardt_scaling: true,
        }
    }
}

/// Основной нелинейный решатель: Левенберг–Марквардт.
/// The primary nonlinear solver: Levenberg–Marquardt.
///
/// # Математика / Math
/// `MATH.md` §12.3: `(JᵀJ + λD)δ = −JᵀF`; `ρ = (f(x) − f(x+δ))/pred`,
/// `pred = −δᵀJᵀF − ½δᵀJᵀJδ`; при ρ > 0 λ ← λ·max(1/3, 1 − (2ρ−1)³), ν ← 2;
/// иначе λ ← λν, ν ← 2ν. Геодезика: `f̈` центральной разностью, `J δ₂ = −½f̈`,
/// приём при `‖δ₂‖/‖δ‖ ≤ 0.75`, `x ← x + δ + ½δ₂`.
/// `MATH.md` §12.3: the damped system, the ρ test, the λ/ν updates and the geodesic
/// correction as described above.
///
/// # Единицы / Units
/// Сходимость проверяется в исходных (немасштабированных) величинах (§12.11).
/// Convergence is checked in unscaled quantities (§12.11).
///
/// # Ошибки / Errors
/// `InvalidModel` — неверные настройки, несовпадение размерностей, NaN;
/// `Numerical` — расходимость или исчерпание демпфирования.
/// `InvalidModel` — invalid options, dimension mismatch, NaN;
/// `Numerical` — divergence or damping exhaustion.
///
/// # Вырождения / Degeneracies
/// Пустой блок решён; нулевой столбец якобиана демпфируется единичным весом.
/// An empty block is solved; a zero Jacobian column is damped with a unit weight.
///
/// # Сложность / Complexity
/// O(iters · (nnz + k³)) при k ≤ DENSE_LIMIT, иначе matrix-free CG; итеративно,
/// все буферы выделяются до цикла.
/// O(iters · (nnz + k³)) for k ≤ DENSE_LIMIT, otherwise matrix-free CG; iterative,
/// all buffers are allocated before the loop.
pub fn levenberg_marquardt(
    p: &dyn Problem,
    x: &mut [f64],
    ws: &mut Workspace,
    opt: &LmOptions,
    b: &Budget,
) -> Result<SolveStats> {
    let (n, m) = dims(p, x)?;
    if !opt.lambda0.is_finite()
        || opt.lambda0 <= 0.0
        || !opt.lambda_up.is_finite()
        || opt.lambda_up <= 1.0
        || !opt.lambda_down.is_finite()
        || opt.lambda_down <= 0.0
        || opt.lambda_down >= 1.0
    {
        return Err(Error::InvalidModel("numeric: invalid LM options"));
    }
    if n == 0 {
        return Ok(stats(0, 0.0, 0.0, 0, SolveStatus::Solved));
    }
    ws.x.clear();
    ws.x.extend_from_slice(x);
    ws.r.resize(m, 0.0);
    ws.dx.resize(n, 0.0);
    ws.g.resize(n, 0.0);
    ws.trial.resize(n, 0.0);

    let mut scratch = LinScratch::new(m, n);
    let mut order: Vec<usize> = Vec::new();
    let mut best: Vec<f64> = x.to_vec();
    let mut best_cost = f64::INFINITY;
    let mut det = StagnationDetector::default();
    let crit = default_criteria();
    let budget_iters = b.max_iters;
    let limit = opt.max_iters.min(budget_iters);
    let mut lambda = opt.lambda0;
    let mut nu = LM_NU;
    let mut it: u32 = 0;
    let mut fact: u32 = 0;
    let mut prev = f64::INFINITY;
    let mut step = 0.0;
    let mut has_step = false;

    let status = loop {
        // MSRV 1.80: `u32::is_multiple_of` стабилизирован только в 1.87.
        // MSRV 1.80: `u32::is_multiple_of` is only stable since 1.87.
        #[allow(clippy::manual_is_multiple_of)]
        if it % BUDGET_CHECK_EVERY == 0 && exhausted(b, it) {
            break SolveStatus::Timeout;
        }
        if it >= limit {
            break SolveStatus::Timeout;
        }
        eval(p, &ws.x, &mut ws.r)?;
        let rn = norm2(&ws.r);
        let f = cost(&ws.r);
        if f < best_cost {
            best_cost = f;
            best.copy_from_slice(&ws.x);
        }
        if rn <= crit.residual_abs {
            break SolveStatus::Solved;
        }
        let state = IterState {
            residual: rn,
            prev_residual: prev,
            step,
            gradient: norm_inf(&ws.g),
        };
        if it > 0 && has_step && check_convergence(&state, &crit).is_some() {
            break SolveStatus::Solved;
        }
        let x_now = std::mem::take(&mut ws.x);
        let asm = assemble(p, &x_now, ws, &mut order);
        ws.x = x_now;
        asm?;
        tspmv(&ws.csr, &ws.r, &mut ws.g);
        it = it.saturating_add(1);

        if damped_normal_step(
            &ws.csr,
            &ws.r,
            lambda,
            opt.marquardt_scaling,
            &mut ws.dx,
            &mut scratch,
        )
        .is_err()
        {
            lambda *= nu;
            nu *= LM_NU;
            if lambda > LAMBDA_MAX {
                break SolveStatus::Timeout;
            }
            continue;
        }
        fact = fact.saturating_add(1);

        spmv(&ws.csr, &ws.dx, &mut scratch.y);
        let pred = -dot(&ws.dx, &ws.g) - 0.5 * dot(&scratch.y, &scratch.y);
        for i in 0..n {
            let v = v_at(&ws.x, i) + v_at(&ws.dx, i);
            v_set(&mut ws.trial, i, v);
        }
        clamp(&mut ws.trial, p.bounds());
        eval(p, &ws.trial, &mut scratch.z)?;
        let f_new = cost(&scratch.z);
        let rho = if pred > EPS_GUARD {
            (f - f_new) / pred
        } else {
            0.0
        };

        if rho > 0.0 && f_new < f {
            if opt.geodesic {
                let dn = norm2(&ws.dx);
                if dn > EPS_GUARD {
                    let h = FD_H_REL * (1.0 + norm2(&ws.x)) / dn;
                    for i in 0..n {
                        let xi = v_at(&ws.x, i);
                        let di = v_at(&ws.dx, i);
                        v_set(&mut scratch.xp, i, xi + h * di);
                        v_set(&mut scratch.xm, i, xi - h * di);
                    }
                    eval(p, &scratch.xp, &mut scratch.y)?;
                    eval(p, &scratch.xm, &mut scratch.z)?;
                    let inv_h2 = 1.0 / (h * h).max(EPS_GUARD);
                    for i in 0..m {
                        let acc = (v_at(&scratch.y, i) - 2.0 * v_at(&ws.r, i)
                            + v_at(&scratch.z, i))
                            * inv_h2;
                        v_set(&mut scratch.rm, i, 0.5 * acc);
                    }
                    let rm = std::mem::take(&mut scratch.rm);
                    let mut dx2 = std::mem::take(&mut scratch.dx2);
                    let solved = damped_normal_step(
                        &ws.csr,
                        &rm,
                        lambda,
                        opt.marquardt_scaling,
                        &mut dx2,
                        &mut scratch,
                    )
                    .is_ok();
                    scratch.rm = rm;
                    if solved {
                        fact = fact.saturating_add(1);
                        if norm2(&dx2) <= GEODESIC_RATIO * dn {
                            for i in 0..n {
                                let cur = v_at(&ws.trial, i);
                                v_set(&mut ws.trial, i, cur + 0.5 * v_at(&dx2, i));
                            }
                            clamp(&mut ws.trial, p.bounds());
                        }
                    }
                    scratch.dx2 = dx2;
                }
            }
            step = rel_step(&ws.dx, &ws.x);
            has_step = true;
            ws.x.copy_from_slice(&ws.trial);
            let gain = (1.0 - (2.0 * rho - 1.0).powi(3)).max(LM_MIN_GAIN);
            lambda = (lambda * gain).max(EPS_GUARD);
            nu = LM_NU;
            prev = rn;
            if let Stagnation::Diverging = det.observe(f_new, &ws.x) {
                for (i, v) in x.iter_mut().enumerate() {
                    *v = best.get(i).copied().unwrap_or(0.0);
                }
                return Err(numerical("numeric: LM diverged"));
            }
        } else {
            lambda *= nu;
            nu *= LM_NU;
            if lambda > LAMBDA_MAX {
                break SolveStatus::Timeout;
            }
        }
    };
    finish(p, x, ws, &best, status, it, step, fact)
}

/// Завершение решателя: возврат лучшего частичного шага и заполнение статистики.
/// Solver finalisation: returning the best partial step and filling the statistics.
///
/// `Timeout` возвращает лучшую достигнутую точку (`ENGINEERING.md` A5).
/// `Timeout` returns the best reached point (`ENGINEERING.md` A5).
#[allow(clippy::too_many_arguments)]
pub(crate) fn finish(
    p: &dyn Problem,
    x: &mut [f64],
    ws: &mut Workspace,
    best: &[f64],
    status: SolveStatus,
    iters: u32,
    step: f64,
    factorizations: u32,
) -> Result<SolveStats> {
    if status == SolveStatus::Timeout {
        for (i, v) in ws.x.iter_mut().enumerate() {
            *v = best.get(i).copied().unwrap_or(0.0);
        }
    }
    eval(p, &ws.x, &mut ws.r)?;
    let rn = norm2(&ws.r);
    for (i, v) in x.iter_mut().enumerate() {
        *v = ws.x.get(i).copied().unwrap_or(0.0);
    }
    Ok(stats(iters, rn, step, factorizations, status))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::{budget, Fixture};

    fn opt() -> LmOptions {
        LmOptions {
            lambda0: LM_LAMBDA0,
            lambda_up: LM_NU,
            lambda_down: 1.0 / 3.0,
            max_iters: LM_MAX_ITERS,
            geodesic: true,
            marquardt_scaling: true,
        }
    }

    #[test]
    fn warm_start_converges_in_few_iterations() {
        let p = Fixture::nonlinear();
        let mut x = vec![1.8, 2.9];
        let mut ws = p.ws();
        let s = levenberg_marquardt(&p, &mut x, &mut ws, &opt(), &budget(200)).unwrap();
        assert_eq!(s.status, SolveStatus::Solved);
        assert!(s.iters <= 8);
        assert!(s.residual_norm <= 1.0e-8);
    }

    #[test]
    fn cold_start_converges_on_nonlinear_block() {
        let p = Fixture::nonlinear();
        let mut x = p.start(-3.0);
        let mut ws = p.ws();
        let s = levenberg_marquardt(&p, &mut x, &mut ws, &opt(), &budget(400)).unwrap();
        assert!(s.residual_norm <= 1.0e-6);
        assert!(x.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn nearly_singular_jacobian_stays_finite() {
        let p = Fixture::singular();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = levenberg_marquardt(&p, &mut x, &mut ws, &opt(), &budget(200)).unwrap();
        assert!(s.residual_norm.is_finite());
        assert!(x.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn exhausted_budget_returns_best_partial() {
        let p = Fixture::nonlinear();
        let mut x = p.start(50.0);
        let mut ws = p.ws();
        let s = levenberg_marquardt(&p, &mut x, &mut ws, &opt(), &budget(1)).unwrap();
        assert_eq!(s.status, SolveStatus::Timeout);
        assert!(s.residual_norm.is_finite());
    }

    #[test]
    fn invalid_options_are_rejected() {
        let p = Fixture::square();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let mut bad = opt();
        bad.lambda0 = -1.0;
        assert!(levenberg_marquardt(&p, &mut x, &mut ws, &bad, &budget(10)).is_err());
    }

    #[test]
    fn underdetermined_block_is_handled() {
        let p = Fixture::under();
        let mut x = p.start(0.0);
        let mut ws = p.ws();
        let s = levenberg_marquardt(&p, &mut x, &mut ws, &opt(), &budget(200)).unwrap();
        assert!(s.residual_norm <= 1.0e-6);
    }

    #[test]
    fn geodesic_and_plain_variants_are_deterministic() {
        let p = Fixture::nonlinear();
        for geo in [true, false] {
            let mut o = opt();
            o.geodesic = geo;
            let mut a = p.start(0.5);
            let mut b = p.start(0.5);
            let mut wa = p.ws();
            let mut wb = p.ws();
            levenberg_marquardt(&p, &mut a, &mut wa, &o, &budget(200)).unwrap();
            levenberg_marquardt(&p, &mut b, &mut wb, &o, &budget(200)).unwrap();
            assert_eq!(
                a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                b.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
            );
        }
    }
}
