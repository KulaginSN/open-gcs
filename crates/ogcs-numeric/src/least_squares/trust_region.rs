// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/least_squares/trust_region.rs
// Назначение: доверительная область и построение dogleg-шага по оператору гессиана.
// Purpose   : trust region and dogleg step construction from a Hessian operator.
//
// Математика: MATH.md §12.4 (Dogleg), §12.5 (обновление радиуса), §8 (устойчивый квадрат),
//             §10 (CG), §20 (TR_INIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: LinearOperator предоставляет apply(&[f64], &mut [f64]); иных методов
//            не требуется. Пороги ρ = 0.25/0.75 и множители 0.25/2 — из MATH.md §12.5.
// Assumption: LinearOperator provides apply(&[f64], &mut [f64]); no other methods are
//             needed. The ρ thresholds 0.25/0.75 and factors 0.25/2 come from §12.5.
// Допущение: step — публичная точка входа и выделяет буферы CG на вызов; внутренние
//            решатели используют dogleg_combine с переиспользуемыми буферами.
// Assumption: step is a public entry point and allocates CG buffers per call; internal
//             solvers use dogleg_combine with reusable buffers.

use ogcs_core::SmallVec;
use ogcs_sparse::LinearOperator;

use crate::linear::{cg_solver, v_at, v_set, CgWork};
use crate::problem::{all_finite, dot, norm2, EPS_GUARD};

/// Начальный радиус, `MATH.md` §20: TR_INIT = 1.0.
/// Initial radius, `MATH.md` §20: TR_INIT = 1.0.
pub(crate) const TR_INIT: f64 = 1.0;
/// Нижний порог ρ (`MATH.md` §12.5). / Lower ρ threshold (`MATH.md` §12.5).
const RHO_LOW: f64 = 0.25;
/// Верхний порог ρ (`MATH.md` §12.5). / Upper ρ threshold (`MATH.md` §12.5).
const RHO_HIGH: f64 = 0.75;
/// Множитель сжатия (`MATH.md` §12.5). / Shrink factor (`MATH.md` §12.5).
const TR_SHRINK: f64 = 0.25;
/// Множитель роста (`MATH.md` §12.5). / Growth factor (`MATH.md` §12.5).
const TR_GROW: f64 = 2.0;
/// Минимальный радиус (умолчание). / Minimum radius (a default).
const TR_MIN: f64 = 1.0e-12;
/// Максимальный радиус (умолчание). / Maximum radius (a default).
const TR_MAX: f64 = 1.0e12;
/// Вместимость стековых буферов. / Stack buffer capacity.
const INLINE_BUF: usize = 64;

/// Доверительная область. / Trust region.
///
/// # Математика / Math
/// `MATH.md` §12.5: ρ < 0.25 → Δ ← 0.25Δ; ρ > 0.75 → Δ ← min(2Δ, Δ_max).
/// `MATH.md` §12.5: ρ < 0.25 → Δ ← 0.25Δ; ρ > 0.75 → Δ ← min(2Δ, Δ_max).
///
/// # Единицы / Units
/// Радиус — в масштабированных единицах шага. / The radius is in scaled step units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrustRegion {
    /// Текущий радиус. / The current radius.
    pub radius: f64,
    /// Минимальный радиус. / The minimum radius.
    pub min_radius: f64,
    /// Максимальный радиус. / The maximum radius.
    pub max_radius: f64,
}

impl Default for TrustRegion {
    fn default() -> Self {
        Self {
            radius: TR_INIT,
            min_radius: TR_MIN,
            max_radius: TR_MAX,
        }
    }
}

impl TrustRegion {
    /// Dogleg-шаг внутри радиуса по градиенту и оператору `H ≈ JᵀJ`.
    /// The dogleg step inside the radius from the gradient and the operator `H ≈ JᵀJ`.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.4: точка Коши, шаг Гаусса–Ньютона (CG по оператору), склейка.
    /// `MATH.md` §12.4: the Cauchy point, the Gauss–Newton step (CG on the operator), gluing.
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные. / Internal dimensionless units.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: при некорректных данных шаг обнуляется.
    /// No errors: the step is zeroed for invalid data.
    ///
    /// # Сложность / Complexity
    /// O(CG_MAX_ITERS · apply), итеративно, без рекурсии.
    /// O(CG_MAX_ITERS · apply), iterative, non-recursive.
    pub fn step(&self, g: &[f64], h: &dyn LinearOperator, out: &mut [f64]) {
        let n = out.len();
        for v in out.iter_mut() {
            *v = 0.0;
        }
        if n == 0
            || g.len() != n
            || !all_finite(g)
            || !self.radius.is_finite()
            || self.radius <= 0.0
        {
            return;
        }
        let gn = norm2(g);
        if gn <= EPS_GUARD {
            return;
        }
        let mut hg: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, n);
        h.apply(g, &mut hg);
        let ghg = dot(g, &hg);
        let mut cauchy: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, n);
        let alpha = if ghg > EPS_GUARD {
            gn * gn / ghg
        } else {
            self.radius / gn
        };
        for i in 0..n {
            v_set(&mut cauchy, i, -alpha * v_at(g, i));
        }
        let mut gn_step: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, n);
        let mut rhs: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(0.0, n);
        let diag: SmallVec<f64, INLINE_BUF> = SmallVec::from_elem(1.0, n);
        for i in 0..n {
            v_set(&mut rhs, i, -v_at(g, i));
        }
        let mut work = CgWork::new(n);
        let mut apply = |v: &[f64], o: &mut [f64]| h.apply(v, o);
        if cg_solver(&mut apply, &rhs, &diag, &mut gn_step, &mut work).is_err() {
            for i in 0..n {
                let c = v_at(&cauchy, i);
                v_set(&mut gn_step, i, c);
            }
        }
        dogleg_combine(&cauchy, &gn_step, g, self.radius, out);
    }

    /// Обновление радиуса по отношению фактического и предсказанного снижения.
    /// Radius update from the ratio of actual to predicted reduction.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.5. Неконечное ρ трактуется как отказ (сжатие).
    /// `MATH.md` §12.5. A non-finite ρ is treated as a rejection (shrink).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn accept(&mut self, rho: f64) {
        if !rho.is_finite() || rho < RHO_LOW {
            self.radius *= TR_SHRINK;
        } else if rho > RHO_HIGH {
            self.radius *= TR_GROW;
        }
        if !self.radius.is_finite() {
            self.radius = TR_INIT;
        }
        let lo = self.min_radius.max(EPS_GUARD);
        let hi = self.max_radius.max(lo);
        self.radius = self.radius.clamp(lo, hi);
    }
}

/// Склейка dogleg-кривой (`MATH.md` §12.4). / Gluing the dogleg curve (`MATH.md` §12.4).
///
/// Буферы передаются вызывающим; аллокаций внутри нет.
/// The buffers are supplied by the caller; there are no allocations inside.
pub(crate) fn dogleg_combine(cauchy: &[f64], gn: &[f64], g: &[f64], radius: f64, out: &mut [f64]) {
    let n = out.len();
    for v in out.iter_mut() {
        *v = 0.0;
    }
    if n == 0 || cauchy.len() != n || gn.len() != n || g.len() != n || radius <= 0.0 {
        return;
    }
    let gn_norm = norm2(gn);
    let c_norm = norm2(cauchy);
    let g_norm = norm2(g);
    if gn_norm <= radius {
        out.copy_from_slice(gn);
        return;
    }
    if c_norm >= radius {
        let k = radius / g_norm.max(EPS_GUARD);
        for (i, v) in out.iter_mut().enumerate() {
            *v = -k * v_at(g, i);
        }
        return;
    }
    let mut a = 0.0;
    let mut b = 0.0;
    let mut c = -radius * radius;
    for i in 0..n {
        let ci = v_at(cauchy, i);
        let di = v_at(gn, i) - ci;
        a += di * di;
        b += 2.0 * ci * di;
        c += ci * ci;
    }
    let tau = if a <= EPS_GUARD {
        0.0
    } else {
        let disc = (b * b - 4.0 * a * c).max(0.0);
        let sq = disc.sqrt();
        let r1 = (-b + sq) / (2.0 * a);
        let r2 = (-b - sq) / (2.0 * a);
        if (0.0..=1.0).contains(&r1) {
            r1
        } else if (0.0..=1.0).contains(&r2) {
            r2
        } else {
            0.0
        }
    };
    for (i, v) in out.iter_mut().enumerate() {
        let ci = v_at(cauchy, i);
        *v = ci + tau * (v_at(gn, i) - ci);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct DiagOp(Vec<f64>);

    impl LinearOperator for DiagOp {
        fn apply(&self, x: &[f64], y: &mut [f64]) {
            for (i, v) in y.iter_mut().enumerate() {
                *v = self.0.get(i).copied().unwrap_or(1.0) * x.get(i).copied().unwrap_or(0.0);
            }
        }
        fn dims(&self) -> (usize, usize) {
            (self.0.len(), self.0.len())
        }
    }

    #[test]
    fn default_radius_matches_math_constant() {
        let tr = TrustRegion::default();
        assert_eq!(tr.radius, TR_INIT);
        assert!(tr.min_radius > 0.0 && tr.max_radius > tr.min_radius);
    }

    #[test]
    fn poor_ratio_shrinks_radius() {
        let mut tr = TrustRegion::default();
        let r0 = tr.radius;
        tr.accept(0.1);
        assert!(tr.radius < r0);
    }

    #[test]
    fn good_ratio_grows_radius() {
        let mut tr = TrustRegion::default();
        let r0 = tr.radius;
        tr.accept(0.9);
        assert!(tr.radius > r0);
    }

    #[test]
    fn non_finite_ratio_shrinks() {
        let mut tr = TrustRegion::default();
        let r0 = tr.radius;
        tr.accept(f64::NAN);
        assert!(tr.radius < r0);
    }

    #[test]
    fn radius_stays_within_bounds() {
        let mut tr = TrustRegion {
            radius: 1.0,
            min_radius: 0.5,
            max_radius: 2.0,
        };
        for _ in 0..40 {
            tr.accept(0.9);
        }
        assert!(tr.radius <= 2.0);
        for _ in 0..40 {
            tr.accept(0.0);
        }
        assert!(tr.radius >= 0.5);
    }

    #[test]
    fn step_respects_radius() {
        let tr = TrustRegion {
            radius: 0.1,
            min_radius: TR_MIN,
            max_radius: TR_MAX,
        };
        let g = [1.0, 2.0];
        let op = DiagOp(vec![4.0, 9.0]);
        let mut out = [0.0; 2];
        tr.step(&g, &op, &mut out);
        assert!(norm2(&out) <= tr.radius + 1.0e-9);
    }

    #[test]
    fn full_gauss_newton_step_taken_when_inside_radius() {
        let tr = TrustRegion {
            radius: 2.0,
            min_radius: TR_MIN,
            max_radius: TR_MAX,
        };
        let g = [1.0, 1.0];
        let op = DiagOp(vec![1.0, 1.0]);
        let mut out = [0.0; 2];
        tr.step(&g, &op, &mut out);
        assert!((out[0] + 1.0).abs() <= 1.0e-6);
        assert!((out[1] + 1.0).abs() <= 1.0e-6);
    }

    #[test]
    fn zero_gradient_gives_zero_step() {
        let tr = TrustRegion::default();
        let op = DiagOp(vec![1.0]);
        let mut out = [1.0];
        tr.step(&[0.0], &op, &mut out);
        assert_eq!(out, [0.0]);
    }

    #[test]
    fn combine_is_deterministic() {
        let c = [0.5, 0.0];
        let gn = [2.0, 0.0];
        let g = [1.0, 0.0];
        let mut a = [0.0; 2];
        let mut b = [0.0; 2];
        dogleg_combine(&c, &gn, &g, 1.0, &mut a);
        dogleg_combine(&c, &gn, &g, 1.0, &mut b);
        assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
        assert!(norm2(&a) <= 1.0 + 1.0e-9);
    }
}
