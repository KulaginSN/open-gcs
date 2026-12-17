// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/vector/vecn.rs
// Назначение: динамический вектор блока — axpy и компенсированное скалярное произведение.
// Purpose   : dynamic block vector — axpy and a compensated dot product.
//
// Математика: MATH.md §8 (компенсированное суммирование Неймайера), §12 (шаги δ)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc.

use crate::robust::summation::NeumaierSum;
use alloc::vec::Vec;

/// Динамический вектор значений блока решателя.
/// Dynamic vector of solver block values.
///
/// # Математика / Math
/// `MATH.md` §8: скалярное произведение накапливается по Неймайеру, что снимает
/// потерю точности при разноразмерных слагаемых.
/// `MATH.md` §8: the dot product accumulates via Neumaier summation, removing
/// precision loss for mixed-magnitude terms.
///
/// # Единицы / Units
/// Безразмерные внутренние величины (масштабированные переменные блока).
/// Dimensionless internal quantities (scaled block variables).
///
/// # Ошибки / Errors
/// Паник нет. При несовпадении длин обрабатывается пересечение индексов;
/// согласование размеров — обязанность вызывающего.
/// No panics. On length mismatch the index intersection is processed; matching
/// sizes is the caller's responsibility.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct VecN(pub Vec<f64>);

impl VecN {
    /// `self ← self + a·x` поэлементно (пересечение индексов).
    /// `self ← self + a·x` element-wise (index intersection).
    ///
    /// # Сложность / Complexity
    /// O(min(len)) без аллокаций. / O(min(len)) without allocations.
    pub fn axpy(&mut self, a: f64, x: &VecN) {
        for (dst, &src) in self.0.iter_mut().zip(x.0.iter()) {
            *dst += a * src;
        }
    }

    /// Скалярное произведение с компенсированным накоплением.
    /// Dot product with compensated accumulation.
    ///
    /// # Сложность / Complexity
    /// O(min(len)) без аллокаций. / O(min(len)) without allocations.
    pub fn dot(&self, o: &VecN) -> f64 {
        let mut acc = NeumaierSum::new();
        for (&a, &b) in self.0.iter().zip(o.0.iter()) {
            acc.add(a * b);
        }
        acc.total()
    }
}

#[cfg(test)]
mod tests {
    use super::VecN;
    use alloc::vec;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn vecn_axpy_accumulates_scaled_vector() {
        let mut y = VecN(vec![1.0, 2.0, 3.0]);
        let x = VecN(vec![0.5, -1.0, 2.0]);
        y.axpy(2.0, &x);
        assert_eq!(y.0, vec![2.0, 0.0, 7.0]);
    }

    #[test]
    fn vecn_axpy_with_shorter_argument_keeps_tail() {
        let mut y = VecN(vec![1.0, 2.0, 3.0]);
        let x = VecN(vec![1.0]);
        y.axpy(1.0, &x);
        assert_eq!(y.0, vec![2.0, 2.0, 3.0]);
    }

    #[test]
    fn vecn_dot_matches_manual_sum() {
        let a = VecN(vec![1.0, 2.0, 3.0]);
        let b = VecN(vec![4.0, -5.0, 6.0]);
        assert!(close(a.dot(&b), 12.0));
    }

    #[test]
    fn vecn_dot_is_compensated_for_mixed_magnitudes() {
        let a = VecN(vec![1.0e16, 1.0, -1.0e16]);
        let b = VecN(vec![1.0, 1.0, 1.0]);
        assert!(close(a.dot(&b), 1.0));
    }

    #[test]
    fn vecn_dot_of_empty_is_zero() {
        let a = VecN::default();
        assert!(close(a.dot(&VecN::default()), 0.0));
    }

    #[test]
    fn vecn_dot_with_shorter_argument_uses_intersection() {
        let a = VecN(vec![1.0, 2.0, 3.0]);
        let b = VecN(vec![1.0, 1.0]);
        assert!(close(a.dot(&b), 3.0));
    }
}
