// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/robust/summation.rs
// Назначение: компенсированное суммирование Неймайера без потери младших разрядов.
// Purpose   : Neumaier compensated summation without losing low-order bits.
//
// Математика: MATH.md §8 (компенсированное суммирование: s, c, t = s + x, итог = s + c)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — только core.

/// Компенсированный аккумулятор суммы (алгоритм Неймайера).
/// Compensated sum accumulator (the Neumaier algorithm).
///
/// # Математика / Math
/// `MATH.md` §8: `t = s + x`; если `|s| ≥ |x|`, то `c += (s − t) + x`,
/// иначе `c += (x − t) + s`; `s = t`; итог `= s + c`.
/// `MATH.md` §8: `t = s + x`; if `|s| ≥ |x|` then `c += (s − t) + x`, else
/// `c += (x − t) + s`; `s = t`; the total is `s + c`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// `add` — O(1) без аллокаций; пригодно для горячего цикла.
/// `add` — O(1), allocation-free; suitable for hot loops.
///
/// # Ошибки / Errors
/// Паник нет; NaN распространяется в результат. / No panics; NaN propagates.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct NeumaierSum {
    /// Накопленная сумма. / The accumulated sum.
    sum: f64,
    /// Компенсация потерянных младших разрядов. / Compensation of lost low bits.
    c: f64,
}

impl NeumaierSum {
    /// Нулевой аккумулятор. / A zero accumulator.
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Добавляет слагаемое с компенсацией. / Adds a term with compensation.
    #[inline]
    pub fn add(&mut self, x: f64) {
        let t = self.sum + x;
        if self.sum.abs() >= x.abs() {
            self.c += (self.sum - t) + x;
        } else {
            self.c += (x - t) + self.sum;
        }
        self.sum = t;
    }

    /// Итог с учётом компенсации. / The total including the compensation.
    #[inline]
    pub fn total(&self) -> f64 {
        self.sum + self.c
    }
}

/// Компенсированная сумма среза. / Compensated sum of a slice.
///
/// # Математика / Math
/// `MATH.md` §8: суммирование Неймайера; порядок фиксирован (детерминизм).
/// `MATH.md` §8: Neumaier summation; the order is fixed (determinism).
///
/// # Сложность / Complexity
/// O(n), без аллокаций. / O(n), allocation-free.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
#[inline]
pub fn compensated_sum(xs: &[f64]) -> f64 {
    let mut acc = NeumaierSum::new();
    for &x in xs {
        acc.add(x);
    }
    acc.total()
}

#[cfg(test)]
mod tests {
    use super::{compensated_sum, NeumaierSum};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn neumaier_sum_of_mixed_magnitudes_is_exact() {
        let mut acc = NeumaierSum::new();
        acc.add(1.0e16);
        acc.add(1.0);
        acc.add(-1.0e16);
        assert!(close(acc.total(), 1.0));
    }

    #[test]
    fn neumaier_sum_of_empty_is_zero() {
        let acc = NeumaierSum::new();
        assert!(close(acc.total(), 0.0));
    }

    #[test]
    fn neumaier_new_and_default_agree() {
        assert_eq!(NeumaierSum::new(), NeumaierSum::default());
    }

    #[test]
    fn neumaier_total_is_repeatable() {
        let mut acc = NeumaierSum::new();
        acc.add(0.1);
        acc.add(0.2);
        let first = acc.total();
        assert_eq!(first.to_bits(), acc.total().to_bits());
    }

    #[test]
    fn neumaier_sum_matches_naive_for_small_values() {
        let mut acc = NeumaierSum::new();
        for x in [1.0, 2.0, 3.0, 4.0] {
            acc.add(x);
        }
        assert!(close(acc.total(), 10.0));
    }

    #[test]
    fn neumaier_sum_propagates_nan_without_panic() {
        let mut acc = NeumaierSum::new();
        acc.add(1.0);
        acc.add(f64::NAN);
        assert!(acc.total().is_nan());
    }

    #[test]
    fn compensated_sum_of_mixed_magnitudes_is_exact() {
        assert!(close(compensated_sum(&[1.0e16, 1.0, -1.0e16]), 1.0));
    }

    #[test]
    fn compensated_sum_of_empty_is_zero() {
        assert!(close(compensated_sum(&[]), 0.0));
    }

    #[test]
    fn compensated_sum_beats_naive_on_many_small_terms() {
        let mut xs = alloc::vec![1.0e16];
        for _ in 0..1000 {
            xs.push(1.0);
        }
        xs.push(-1.0e16);
        assert!(close(compensated_sum(&xs), 1000.0));
    }
}
