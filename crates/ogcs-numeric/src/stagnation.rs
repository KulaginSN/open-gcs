// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/stagnation.rs
// Назначение: детектор стагнации, циклов и расходимости по окну итераций.
// Purpose   : stagnation, cycle and divergence detector over an iteration window.
//
// Математика: MATH.md §12.12 (окно STAGNATION_WINDOW, порог κ, повтор хеша x,
//             монотонный рост ‖F‖), §20 (STAGNATION_WINDOW = 5, STAGNATION_KAPPA = 1e-3)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::SmallVec;

use crate::problem::EPS_GUARD;

/// Окно детектора, `MATH.md` §20: STAGNATION_WINDOW = 5.
/// Detector window, `MATH.md` §20: STAGNATION_WINDOW = 5.
const STAGNATION_WINDOW: usize = 5;
/// Порог относительного прогресса, `MATH.md` §20: STAGNATION_KAPPA = 1e-3.
/// Relative progress threshold, `MATH.md` §20: STAGNATION_KAPPA = 1e-3.
const STAGNATION_KAPPA: f64 = 1.0e-3;
/// Начальное зерно FNV-1a (фиксировано, детерминизм). / FNV-1a offset basis (fixed, deterministic).
const FNV_OFFSET_BASIS: u64 = 0xcbf2_9ce4_8422_2325;
/// Простой множитель FNV-1a. / The FNV-1a prime.
const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;
/// Число подряд идущих ростов для вердикта «расходимость».
/// Number of consecutive growths for the diverging verdict.
const DIVERGING_RUN: usize = 3;

/// Вердикт детектора стагнации. / The stagnation detector verdict.
///
/// # Математика / Math
/// `MATH.md` §12.12. / `MATH.md` §12.12.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stagnation {
    /// Прогресс нормальный. / Progress is normal.
    None,
    /// Медленный прогресс по окну. / Slow progress over the window.
    SlowProgress,
    /// Повтор состояния (цикл). / A repeated state (a cycle).
    Cycle,
    /// Монотонный рост мерита. / Monotone growth of the merit.
    Diverging,
}

/// Детектор стагнации по окну стоимостей и хешам состояния.
/// Stagnation detector over a window of costs and state hashes.
///
/// # Математика / Math
/// `MATH.md` §12.12: окно, порог κ, повтор хеша x, монотонный рост.
/// `MATH.md` §12.12: window, threshold κ, repeated x hash, monotone growth.
///
/// # Единицы / Units
/// cost = ½‖F‖² в квадрате единиц невязки. / cost = ½‖F‖² in squared residual units.
///
/// # Ошибки / Errors
/// Ошибок нет. / No errors.
#[derive(Clone, Debug, Default)]
pub struct StagnationDetector {
    /// Окно стоимостей. / The cost window.
    history: SmallVec<f64, 8>,
    /// Окно хешей состояния. / The state hash window.
    x_hashes: SmallVec<u64, 8>,
}

/// Детерминированный хеш состояния по битам (`FIXED_SEED`).
/// Deterministic state hash over bits (`FIXED_SEED`).
fn hash_state(x: &[f64]) -> u64 {
    let mut h = FNV_OFFSET_BASIS;
    for v in x.iter() {
        for b in v.to_bits().to_le_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(FNV_PRIME);
        }
    }
    h
}

impl StagnationDetector {
    /// Наблюдение очередной итерации. / Observing the next iteration.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.12: цикл → повтор хеша; расходимость → рост k итераций;
    /// стагнация → падение f < κ·f за окно.
    /// `MATH.md` §12.12: cycle → repeated hash; divergence → growth over k iterations;
    /// stagnation → a drop f < κ·f over the window.
    ///
    /// # Единицы / Units
    /// cost безразмерна относительно единиц невязки. / cost is relative to residual units.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: неконечная стоимость трактуется как расходимость.
    /// No errors: a non-finite cost is treated as divergence.
    ///
    /// # Сложность / Complexity
    /// O(‖x‖ + STAGNATION_WINDOW), без аллокаций после заполнения окна.
    /// O(‖x‖ + STAGNATION_WINDOW), allocation-free once the window is filled.
    pub fn observe(&mut self, cost: f64, x: &[f64]) -> Stagnation {
        if !cost.is_finite() {
            self.history.clear();
            self.x_hashes.clear();
            return Stagnation::Diverging;
        }
        let h = hash_state(x);
        let repeated = self.x_hashes.contains(&h);
        if self.history.len() >= STAGNATION_WINDOW {
            self.history.remove(0);
        }
        if self.x_hashes.len() >= STAGNATION_WINDOW {
            self.x_hashes.remove(0);
        }
        self.history.push(cost);
        self.x_hashes.push(h);

        if repeated {
            return Stagnation::Cycle;
        }
        if self.history.len() >= DIVERGING_RUN {
            let mut growing = true;
            let mut k = self.history.len().saturating_sub(DIVERGING_RUN);
            while k.saturating_add(1) < self.history.len() {
                let a = self.history.get(k).copied().unwrap_or(0.0);
                let b = self
                    .history
                    .get(k.saturating_add(1))
                    .copied()
                    .unwrap_or(0.0);
                if b <= a {
                    growing = false;
                    break;
                }
                k = k.saturating_add(1);
            }
            if growing {
                return Stagnation::Diverging;
            }
        }
        if self.history.len() >= STAGNATION_WINDOW {
            let first = self.history.first().copied().unwrap_or(0.0);
            let last = self.history.last().copied().unwrap_or(0.0);
            if first > EPS_GUARD && (first - last) < STAGNATION_KAPPA * first {
                return Stagnation::SlowProgress;
            }
        }
        Stagnation::None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn steady_progress_reports_none() {
        let mut d = StagnationDetector::default();
        let mut verdict = Stagnation::None;
        for k in 0..4 {
            let c = 1.0 / (1.0 + f64::from(k));
            verdict = d.observe(c, &[f64::from(k)]);
        }
        assert_eq!(verdict, Stagnation::None);
    }

    #[test]
    fn repeated_state_reports_cycle() {
        let mut d = StagnationDetector::default();
        d.observe(1.0, &[1.0, 2.0]);
        let v = d.observe(0.9, &[1.0, 2.0]);
        assert_eq!(v, Stagnation::Cycle);
    }

    #[test]
    fn growing_cost_reports_diverging() {
        let mut d = StagnationDetector::default();
        d.observe(1.0, &[1.0]);
        d.observe(2.0, &[2.0]);
        let v = d.observe(4.0, &[3.0]);
        assert_eq!(v, Stagnation::Diverging);
    }

    #[test]
    fn tiny_progress_reports_slow_progress() {
        let mut d = StagnationDetector::default();
        let mut v = Stagnation::None;
        for k in 0..STAGNATION_WINDOW {
            v = d.observe(1.0 - 1.0e-9 * k as f64, &[k as f64]);
        }
        assert_eq!(v, Stagnation::SlowProgress);
    }

    #[test]
    fn non_finite_cost_reports_diverging() {
        let mut d = StagnationDetector::default();
        assert_eq!(d.observe(f64::NAN, &[0.0]), Stagnation::Diverging);
    }

    #[test]
    fn hash_is_deterministic_and_bit_exact() {
        assert_eq!(hash_state(&[1.0, -0.0]), hash_state(&[1.0, -0.0]));
        assert_ne!(hash_state(&[0.0]), hash_state(&[-0.0]));
    }

    #[test]
    fn window_is_bounded() {
        let mut d = StagnationDetector::default();
        for k in 0..100 {
            d.observe(1.0 / (1.0 + f64::from(k)), &[f64::from(k)]);
        }
        assert!(d.history.len() <= STAGNATION_WINDOW);
        assert!(d.x_hashes.len() <= STAGNATION_WINDOW);
    }
}
