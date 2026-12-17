// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/restart.rs
// Назначение: политика перезапуска и seeded-возмущение вдоль заданных направлений.
// Purpose   : restart policy and seeded perturbation along given directions.
//
// Математика: MATH.md §12.12 (перезапуск: возмущение вдоль направлений малых σ,
//             гомотопия от текущего состояния, другой старт), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: dirs — плотная матрица направлений по строкам с n столбцами; при пустых
//            направлениях выполняется покоординатное seeded-возмущение.
// Assumption: dirs is a row-major matrix of directions with n columns; with no directions
//             a coordinate-wise seeded perturbation is applied.

use crate::problem::{all_finite, EPS_GUARD};

/// Константы SplitMix64 — фиксированный seed, детерминированный поток.
/// SplitMix64 constants — a fixed seed, a deterministic stream.
const SPLITMIX_MUL1: u64 = 0xbf58_476d_1ce4_e5b9;
const SPLITMIX_MUL2: u64 = 0x94d0_49bb_1331_11eb;
const SPLITMIX_ADD: u64 = 0x9e37_79b9_7f4a_7c15;
const SPLITMIX_SH1: u32 = 30;
const SPLITMIX_SH2: u32 = 27;
const SPLITMIX_SH3: u32 = 31;
/// Маска 53 бит для равномерного двойного в [0,1). / 53-bit mask for a uniform double in [0,1).
const MANTISSA_MASK: u64 = (1u64 << 53) - 1;
/// Делитель для перевода в [0,1). / Divisor to map into [0,1).
const MANTISSA_SCALE: f64 = (1u64 << 53) as f64;

/// Политика перезапуска блока. / Block restart policy.
///
/// # Математика / Math
/// `MATH.md` §12.12. / `MATH.md` §12.12.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RestartPolicy {
    /// Возмущение вдоль направлений малых сингулярных чисел.
    /// Perturbation along directions of small singular values.
    Perturb,
    /// Гомотопия от текущего состояния. / Homotopy from the current state.
    HomotopyFromCurrent,
    /// Другой стартовый пункт. / A different starting point.
    AlternateStart,
}

impl Default for RestartPolicy {
    /// Политика по умолчанию: возмущение вдоль малых сингулярных направлений.
    /// `MATH.md` §12.12: минимальное возмущение сохраняет ветвь решения.
    /// The default policy: perturbation along small singular directions.
    /// `MATH.md` §12.12: the smallest perturbation keeps the solution branch.
    fn default() -> Self {
        Self::Perturb
    }
}

/// Один шаг SplitMix64. / One SplitMix64 step.
fn next_u64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(SPLITMIX_ADD);
    let mut z = *state;
    z = (z ^ (z >> SPLITMIX_SH1)).wrapping_mul(SPLITMIX_MUL1);
    z = (z ^ (z >> SPLITMIX_SH2)).wrapping_mul(SPLITMIX_MUL2);
    z ^ (z >> SPLITMIX_SH3)
}

/// Равномерное ξ ∈ [−1, 1). / A uniform ξ ∈ [−1, 1).
fn next_xi(state: &mut u64) -> f64 {
    let u = (next_u64(state) & MANTISSA_MASK) as f64 / MANTISSA_SCALE;
    2.0 * u - 1.0
}

/// Возмущение точки вдоль направлений (seeded, детерминировано).
/// Perturbation of the point along directions (seeded, deterministic).
///
/// # Математика / Math
/// `MATH.md` §12.12: перезапуск возмущением вдоль направлений малых σ.
/// `MATH.md` §12.12: restart by perturbation along small-σ directions.
///
/// # Единицы / Units
/// `scale` — в единицах переменных; `dirs` безразмерны.
/// `scale` is in variable units; `dirs` are dimensionless.
///
/// # Ошибки / Errors
/// Ошибок нет: неконечные входы и нулевой масштаб оставляют точку без изменений.
/// No errors: non-finite inputs and a zero scale leave the point unchanged.
///
/// # Сложность / Complexity
/// O(n · rows), без рекурсии и без аллокаций. / O(n · rows), non-recursive and allocation-free.
pub fn perturbed_restart(x: &mut [f64], scale: f64, dirs: &[f64], seed: u64) {
    let n = x.len();
    if n == 0 || !scale.is_finite() || scale.abs() <= EPS_GUARD || !all_finite(x) {
        return;
    }
    if !all_finite(dirs) {
        return;
    }
    let rows = dirs.len() / n;
    let mut state = seed;
    if rows == 0 {
        for v in x.iter_mut() {
            *v += scale * next_xi(&mut state);
        }
        return;
    }
    let mut coeffs: [f64; 8] = [0.0; 8];
    let mut used = 0usize;
    while used < rows {
        let take = (rows - used).min(coeffs.len());
        for slot in coeffs.iter_mut().take(take) {
            *slot = next_xi(&mut state);
        }
        for (i, v) in x.iter_mut().enumerate() {
            let mut acc = 0.0;
            for (t, &c) in coeffs.iter().enumerate().take(take) {
                let d = dirs
                    .get((used.saturating_add(t)).saturating_mul(n).saturating_add(i))
                    .copied()
                    .unwrap_or(0.0);
                acc += c * d;
            }
            *v += scale * acc;
        }
        used = used.saturating_add(take);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_seed_gives_bitwise_identical_perturbation() {
        let mut a = vec![1.0, 2.0];
        let mut b = vec![1.0, 2.0];
        let dirs = vec![1.0, 0.0, 0.0, 1.0];
        perturbed_restart(&mut a, 1.0e-3, &dirs, 42);
        perturbed_restart(&mut b, 1.0e-3, &dirs, 42);
        assert_eq!(
            a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            b.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn different_seed_changes_the_point() {
        let mut a = vec![1.0, 2.0];
        let mut b = vec![1.0, 2.0];
        perturbed_restart(&mut a, 1.0e-2, &[], 1);
        perturbed_restart(&mut b, 1.0e-2, &[], 2);
        assert_ne!(a, b);
    }

    #[test]
    fn perturbation_stays_within_scale() {
        let mut x = vec![0.0, 0.0];
        let dirs = vec![1.0, 0.0];
        perturbed_restart(&mut x, 0.5, &dirs, 7);
        assert!(x[0].abs() <= 0.5 + 1.0e-12);
        assert_eq!(x[1], 0.0);
    }

    #[test]
    fn zero_scale_and_empty_point_are_noops() {
        let mut x = vec![1.0];
        perturbed_restart(&mut x, 0.0, &[], 3);
        assert_eq!(x, vec![1.0]);
        let mut e: Vec<f64> = Vec::new();
        perturbed_restart(&mut e, 1.0, &[], 3);
        assert!(e.is_empty());
    }

    #[test]
    fn non_finite_inputs_are_ignored() {
        let mut x = vec![f64::NAN];
        perturbed_restart(&mut x, 1.0, &[], 3);
        assert!(x[0].is_nan());
        let mut y = vec![1.0];
        perturbed_restart(&mut y, f64::INFINITY, &[], 3);
        assert_eq!(y, vec![1.0]);
    }
}
