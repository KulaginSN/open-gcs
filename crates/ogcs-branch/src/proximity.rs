// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-branch (уровень 5)
// Файл   : src/proximity.rs
// Назначение: взвешенная близость кандидата к прежнему состоянию и выбор ближайшего.
// Purpose   : weighted proximity of a candidate to the previous state and nearest choice.
//
// Математика: MATH.md §16 (argmin ‖W(x_cand − x_prev)‖), §8 (устойчивая норма),
//             §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `w` — диагональ матрицы `W` (по одному весу на переменную);
// отсутствующие веса принимаются равными 1, отсутствующие компоненты `prev` — 0.
// Сравнение углов через `angle_diff` выполняется вызывающим выбором весов и
// приведением разностей: состав переменных в контракт не передаётся.
// Assumption: `w` is the diagonal of `W` (one weight per variable); missing weights
// default to 1, missing `prev` components to 0. Angle comparison via `angle_diff`
// is performed by the caller through weights and wrapped differences: the variable
// kinds are not passed by the contract.

use ogcs_analytic::BranchSet;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
const EPS_GUARD: f64 = 1e-300;

/// Взвешенное расстояние кандидата до прежнего состояния.
/// Weighted distance from a candidate to the previous state.
///
/// # Математика / Math
/// `MATH.md` §16: `‖W(x_cand − x_prev)‖`; норма вычисляется с вынесением масштаба
/// (устойчиво к переполнению, `MATH.md` §8).
/// `MATH.md` §16: `‖W(x_cand − x_prev)‖`; the norm is computed with scale factoring
/// (overflow-safe, `MATH.md` §8).
///
/// # Единицы / Units
/// Веса приводят компоненты к сопоставимым единицам; результат безразмерный.
/// Weights bring components to comparable units; the result is dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: неконечные данные дают `f64::INFINITY` (кандидат не выбирается).
/// Returns no errors: non-finite data yields `f64::INFINITY` (the candidate is never chosen).
///
/// # Сложность / Complexity
/// O(n), без аллокаций. / O(n), allocation-free.
pub fn distance_to_prev(cand: &[f64], prev: &[f64], w: &[f64]) -> f64 {
    let n = cand.len().min(prev.len());
    let mut scale = 0.0f64;
    for i in 0..n {
        let d = weighted_delta(cand, prev, w, i);
        if !d.is_finite() {
            return f64::INFINITY;
        }
        scale = scale.max(d.abs());
    }
    if scale <= EPS_GUARD {
        return 0.0;
    }
    let mut acc = 0.0f64;
    for i in 0..n {
        let t = weighted_delta(cand, prev, w, i) / scale;
        acc += t * t;
    }
    scale * acc.sqrt()
}

/// Индекс ближайшего кандидата. / Index of the nearest candidate.
///
/// # Математика / Math
/// `MATH.md` §16: `argmin ‖W(x_cand − x_prev)‖`; при равенстве берётся первый
/// (строгое сравнение, детерминизм D-016).
/// `MATH.md` §16: `argmin ‖W(x_cand − x_prev)‖`; ties keep the first candidate
/// (strict comparison, determinism D-016).
///
/// # Единицы / Units
/// Индекс безразмерен. / The index is dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: пустой набор даёт 0, вызывающий обязан проверить пустоту.
/// Returns no errors: an empty set yields 0, the caller must check for emptiness.
///
/// # Сложность / Complexity
/// O(числа кандидатов × n), без аллокаций. / O(candidates × n), allocation-free.
pub fn choose_nearest(set: &BranchSet, prev: &[f64], w: &[f64]) -> usize {
    let mut best = 0usize;
    let mut best_d = f64::INFINITY;
    for (i, cand) in set.candidates.iter().enumerate() {
        let d = distance_to_prev(cand, prev, w);
        if d < best_d {
            best = i;
            best_d = d;
        }
    }
    best
}

/// Взвешенная разность компонент. / Weighted component difference.
fn weighted_delta(cand: &[f64], prev: &[f64], w: &[f64], i: usize) -> f64 {
    let c = match cand.get(i) {
        Some(&v) => v,
        None => return 0.0,
    };
    let p = match prev.get(i) {
        Some(&v) => v,
        None => return 0.0,
    };
    let weight = match w.get(i) {
        Some(&v) if v.is_finite() => v,
        _ => 1.0,
    };
    weight * (c - p)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_core::SmallVec;

    fn set(cands: &[&[f64]]) -> BranchSet {
        let mut candidates: SmallVec<Vec<f64>, 8> = SmallVec::new();
        for c in cands {
            candidates.push(c.to_vec());
        }
        BranchSet { candidates }
    }

    #[test]
    fn zero_distance_for_identical_state() {
        let d = distance_to_prev(&[1.0, 2.0], &[1.0, 2.0], &[]);
        assert_eq!(d, 0.0);
    }

    #[test]
    fn weights_scale_components() {
        let d = distance_to_prev(&[3.0, 0.0], &[0.0, 0.0], &[2.0, 1.0]);
        assert!((d - 6.0).abs() < 1e-12);
    }

    #[test]
    fn missing_weights_default_to_one() {
        let d = distance_to_prev(&[3.0, 4.0], &[0.0, 0.0], &[1.0]);
        assert!((d - 5.0).abs() < 1e-12);
    }

    #[test]
    fn nearest_candidate_is_selected() {
        let s = set(&[&[10.0, 0.0], &[1.0, 0.0], &[-5.0, 0.0]]);
        assert_eq!(choose_nearest(&s, &[0.0, 0.0], &[]), 1);
    }

    #[test]
    fn ties_keep_first_candidate() {
        let s = set(&[&[1.0], &[-1.0]]);
        assert_eq!(choose_nearest(&s, &[0.0], &[]), 0);
    }

    #[test]
    fn empty_set_returns_zero() {
        let s = BranchSet {
            candidates: SmallVec::new(),
        };
        assert_eq!(choose_nearest(&s, &[0.0], &[]), 0);
    }

    #[test]
    fn non_finite_candidate_is_never_chosen() {
        let s = set(&[&[f64::NAN], &[2.0]]);
        assert_eq!(choose_nearest(&s, &[0.0], &[]), 1);
    }
}
