// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/line_search.rs
// Назначение: поиск шага Армихо с откатом и условия Вольфе.
// Purpose   : Armijo backtracking line search and the Wolfe conditions.
//
// Математика: MATH.md §12.10 (Armijo c₁ = 1e-4, Wolfe c₂ = 0.9, ρ = 0.5),
//             §11 (конечная разность для наклона), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: armijo_backtracking не получает градиент, наклон gᵀd оценивается прямой
//            разностью (MATH.md §11); α_min и лимит итераций — именованные умолчания.
// Assumption: armijo_backtracking receives no gradient, the slope gᵀd is estimated by a
//             forward difference (MATH.md §11); α_min and the iteration cap are named defaults.

use ogcs_core::{Error, Result, SmallVec};

use crate::problem::{all_finite, compensated_sum, norm2, EPS_GUARD, FD_H_REL};

/// Константа Армихо, `MATH.md` §20: ARMIJO_C1 = 1e-4.
/// The Armijo constant, `MATH.md` §20: ARMIJO_C1 = 1e-4.
const ARMIJO_C1: f64 = 1.0e-4;
/// Константа кривизны Вольфе, `MATH.md` §20: WOLFE_C2 = 0.9.
/// The Wolfe curvature constant, `MATH.md` §20: WOLFE_C2 = 0.9.
const WOLFE_C2: f64 = 0.9;
/// Множитель отката, `MATH.md` §20: BACKTRACK_RHO = 0.5.
/// The backtracking factor, `MATH.md` §20: BACKTRACK_RHO = 0.5.
const BACKTRACK_RHO: f64 = 0.5;
/// Минимальная длина шага (умолчание, калибруется). / Minimum step length (a calibrated default).
const ALPHA_MIN: f64 = 1.0e-12;
/// Максимальная длина шага при расширении (умолчание). / Maximum step length when expanding (default).
const ALPHA_MAX: f64 = 1.0e6;
/// Лимит итераций поиска шага (умолчание). / Line search iteration cap (a default).
const LINE_SEARCH_MAX_ITERS: u32 = 64;
/// Вместимость стекового буфера — порог плотных блоков. / Stack buffer capacity — the dense block limit.
const INLINE_BUF: usize = 64;

/// Наклон `gᵀd` прямой конечной разностью (`MATH.md` §11).
/// The slope `gᵀd` by a forward finite difference (`MATH.md` §11).
pub(crate) fn slope_fd(cost: &mut dyn FnMut(&[f64]) -> f64, x: &[f64], d: &[f64]) -> f64 {
    let dn = norm2(d);
    if dn <= EPS_GUARD {
        return 0.0;
    }
    let h = FD_H_REL * (1.0 + norm2(x)) / dn;
    let mut probe: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, x.len());
    for (i, slot) in probe.iter_mut().enumerate() {
        let xi = x.get(i).copied().unwrap_or(0.0);
        let di = d.get(i).copied().unwrap_or(0.0);
        *slot = xi + h * di;
    }
    let f0 = cost(x);
    let f1 = cost(&probe);
    if !f0.is_finite() || !f1.is_finite() {
        return 0.0;
    }
    (f1 - f0) / h
}

/// Поиск шага Армихо с откатом: `f(x+αd) ≤ f(x) + c₁·α·gᵀd`.
/// Armijo backtracking: `f(x+αd) ≤ f(x) + c₁·α·gᵀd`.
///
/// # Математика / Math
/// `MATH.md` §12.10: `α ← ρα`, `ρ = 0.5`, до `α_min`.
/// `MATH.md` §12.10: `α ← ρα`, `ρ = 0.5`, down to `α_min`.
///
/// # Единицы / Units
/// α безразмерна; f — в квадрате единиц невязки.
/// α is dimensionless; f is in squared residual units.
///
/// # Ошибки / Errors
/// Ошибок нет: функция тотальна и возвращает `ALPHA_MIN` при отсутствии улучшения.
/// No errors: the function is total and returns `ALPHA_MIN` when no improvement is found.
///
/// # Сложность / Complexity
/// O(LINE_SEARCH_MAX_ITERS · cost), без рекурсии и без кучи для малых блоков.
/// O(LINE_SEARCH_MAX_ITERS · cost), non-recursive and heap-free for small blocks.
pub fn armijo_backtracking(
    cost: &mut dyn FnMut(&[f64]) -> f64,
    x: &[f64],
    d: &[f64],
    a0: f64,
) -> f64 {
    if x.len() != d.len() || !all_finite(x) || !all_finite(d) || !a0.is_finite() || a0 <= 0.0 {
        return ALPHA_MIN;
    }
    let f0 = cost(x);
    if !f0.is_finite() {
        return ALPHA_MIN;
    }
    let slope = slope_fd(cost, x, d);
    let mut alpha = a0.min(ALPHA_MAX);
    let mut trial: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, x.len());
    let mut it: u32 = 0;
    while it < LINE_SEARCH_MAX_ITERS && alpha > ALPHA_MIN {
        for (i, slot) in trial.iter_mut().enumerate() {
            let xi = x.get(i).copied().unwrap_or(0.0);
            let di = d.get(i).copied().unwrap_or(0.0);
            *slot = xi + alpha * di;
        }
        let f1 = cost(&trial);
        if f1.is_finite() && f1 <= f0 + ARMIJO_C1 * alpha * slope {
            return alpha;
        }
        alpha *= BACKTRACK_RHO;
        it = it.saturating_add(1);
    }
    ALPHA_MIN
}

/// Поиск шага по условиям Вольфе (Армихо + кривизна).
/// Line search satisfying the Wolfe conditions (Armijo plus curvature).
///
/// # Математика / Math
/// `MATH.md` §12.10: `f(x+αd) ≤ f(x) + c₁α gᵀd` и `|g(x+αd)ᵀd| ≤ c₂|gᵀd|`.
/// `MATH.md` §12.10: `f(x+αd) ≤ f(x) + c₁α gᵀd` and `|g(x+αd)ᵀd| ≤ c₂|gᵀd|`.
///
/// # Единицы / Units
/// α безразмерна. / α is dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей, неконечные данные или направление
/// не является направлением спуска.
/// `InvalidModel` — dimension mismatch, non-finite data or a non-descent direction.
///
/// # Сложность / Complexity
/// O(LINE_SEARCH_MAX_ITERS · (cost + grad)), итеративно.
/// O(LINE_SEARCH_MAX_ITERS · (cost + grad)), iterative.
pub fn wolfe(
    cost: &dyn Fn(&[f64]) -> f64,
    grad: &dyn Fn(&[f64], &mut [f64]),
    x: &[f64],
    d: &[f64],
) -> Result<f64> {
    if x.len() != d.len() || !all_finite(x) || !all_finite(d) {
        return Err(Error::InvalidModel("numeric: wolfe dimension mismatch"));
    }
    let mut g0: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, x.len());
    grad(x, &mut g0);
    let slope = compensated_sum(g0.iter().zip(d.iter()).map(|(a, b)| a * b));
    if !slope.is_finite() || slope >= 0.0 {
        return Err(Error::InvalidModel(
            "numeric: wolfe needs a descent direction",
        ));
    }
    let f0 = cost(x);
    if !f0.is_finite() {
        return Err(Error::InvalidModel("numeric: wolfe cost is not finite"));
    }
    let mut trial: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, x.len());
    let mut gt: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, x.len());
    let mut alpha = 1.0f64;
    let mut it: u32 = 0;
    while it < LINE_SEARCH_MAX_ITERS {
        for (i, slot) in trial.iter_mut().enumerate() {
            let xi = x.get(i).copied().unwrap_or(0.0);
            let di = d.get(i).copied().unwrap_or(0.0);
            *slot = xi + alpha * di;
        }
        let f1 = cost(&trial);
        if !f1.is_finite() {
            alpha *= BACKTRACK_RHO;
            it = it.saturating_add(1);
            continue;
        }
        if f1 > f0 + ARMIJO_C1 * alpha * slope {
            alpha *= BACKTRACK_RHO;
            it = it.saturating_add(1);
            continue;
        }
        grad(&trial, &mut gt);
        let st = compensated_sum(gt.iter().zip(d.iter()).map(|(a, b)| a * b));
        if st.abs() <= WOLFE_C2 * slope.abs() {
            return Ok(alpha);
        }
        if st < 0.0 {
            alpha = (alpha / BACKTRACK_RHO).min(ALPHA_MAX);
        } else {
            alpha *= BACKTRACK_RHO;
        }
        if alpha <= ALPHA_MIN {
            return Ok(ALPHA_MIN);
        }
        it = it.saturating_add(1);
    }
    Ok(alpha.max(ALPHA_MIN))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn quad(x: &[f64]) -> f64 {
        0.5 * compensated_sum(x.iter().map(|v| v * v))
    }

    fn quad_grad(x: &[f64], g: &mut [f64]) {
        for (i, slot) in g.iter_mut().enumerate() {
            *slot = x.get(i).copied().unwrap_or(0.0);
        }
    }

    #[test]
    fn armijo_accepts_full_step_on_quadratic() {
        let x = [1.0, 2.0];
        let d = [-1.0, -2.0];
        let a = armijo_backtracking(&mut |v: &[f64]| quad(v), &x, &d, 1.0);
        assert!(a > 0.5 && a <= 1.0);
    }

    #[test]
    fn armijo_backtracks_on_uphill_direction() {
        let x = [1.0];
        let d = [1.0];
        let a = armijo_backtracking(&mut |v: &[f64]| quad(v), &x, &d, 1.0);
        assert!(a <= 1.0);
        assert!(a > 0.0);
    }

    #[test]
    fn armijo_is_total_on_bad_input() {
        let x = [1.0];
        let d = [1.0, 2.0];
        assert_eq!(
            armijo_backtracking(&mut |v: &[f64]| quad(v), &x, &d, 1.0),
            ALPHA_MIN
        );
        assert_eq!(
            armijo_backtracking(&mut |v: &[f64]| quad(v), &x, &x, -1.0),
            ALPHA_MIN
        );
    }

    #[test]
    fn armijo_is_deterministic() {
        let x = [1.0, -3.0];
        let d = [-1.0, 3.0];
        assert_eq!(
            armijo_backtracking(&mut |v: &[f64]| quad(v), &x, &d, 1.0).to_bits(),
            armijo_backtracking(&mut |v: &[f64]| quad(v), &x, &d, 1.0).to_bits()
        );
    }

    #[test]
    fn wolfe_finds_curvature_satisfying_step() {
        let x = [2.0, -1.0];
        let d = [-2.0, 1.0];
        let a = wolfe(&quad, &quad_grad, &x, &d).unwrap();
        assert!(a > 0.0);
        let trial = [x[0] + a * d[0], x[1] + a * d[1]];
        let mut g = [0.0; 2];
        quad_grad(&trial, &mut g);
        let st = g[0] * d[0] + g[1] * d[1];
        let s0 = x[0] * d[0] + x[1] * d[1];
        assert!(st.abs() <= WOLFE_C2 * s0.abs() + 1.0e-9);
    }

    #[test]
    fn wolfe_rejects_ascent_direction() {
        let x = [1.0];
        let d = [1.0];
        assert!(wolfe(&quad, &quad_grad, &x, &d).is_err());
    }

    #[test]
    fn slope_fd_matches_analytic_slope() {
        let x = [1.0, 2.0];
        let d = [-1.0, -2.0];
        let s = slope_fd(&mut |v: &[f64]| quad(v), &x, &d);
        assert!((s + 5.0).abs() <= 1.0e-4);
    }
}
