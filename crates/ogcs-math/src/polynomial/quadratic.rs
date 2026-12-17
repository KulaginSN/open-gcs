// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/polynomial/quadratic.rs
// Назначение: устойчивое квадратное уравнение и общий тип множества корней.
// Purpose   : the stable quadratic equation and the shared root-set type.
//
// Математика: MATH.md §8 (D = b²−4ac; q = −½(b + sign(b)√D); x₁ = q/a, x₂ = c/q;
//             при |a| < ε — линейный случай), §20 (EPS_GUARD, TAU_RELATIVE)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use ogcs_core::{SmallVec, EPS_GUARD, TAU_RELATIVE};

/// Действительные корни полинома, по возрастанию.
/// Real polynomial roots, in ascending order.
///
/// Ёмкость 4 — по числу корней квартики; кратные корни возвращаются один раз.
/// The capacity is 4, the number of quartic roots; multiple roots appear once.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Пустой набор означает «действительных корней нет» либо вырождение
/// (тождественно нулевой полином). / An empty set means "no real roots" or a
/// degeneracy (the identically zero polynomial).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Roots {
    /// Корни по возрастанию. / Roots in ascending order.
    pub real: SmallVec<f64, 4>,
}

/// Добавляет конечный корень (внутри крейта).
/// Pushes a finite root (crate-internal).
pub(crate) fn push_finite(roots: &mut Roots, x: f64) {
    if x.is_finite() {
        roots.real.push(x);
    }
}

/// Устойчивая сортировка корней по возрастанию (внутри крейта).
/// Stable ascending sort of the roots (crate-internal).
///
/// Полный порядок через `total_cmp`, сортировка вставками — детерминирована.
/// Total order via `total_cmp`, insertion sort — deterministic.
pub(crate) fn sort_ascending(roots: &mut Roots) {
    let n = roots.real.len();
    for i in 1..n {
        let key = match roots.real.get(i) {
            Some(&v) => v,
            None => continue,
        };
        let mut j = i;
        while j > 0 {
            let prev = match roots.real.get(j - 1) {
                Some(&v) => v,
                None => break,
            };
            if !prev.total_cmp(&key).is_gt() {
                break;
            }
            if let Some(slot) = roots.real.get_mut(j) {
                *slot = prev;
            }
            j -= 1;
        }
        if let Some(slot) = roots.real.get_mut(j) {
            *slot = key;
        }
    }
}

/// Квадратное уравнение `a·x² + b·x + c = 0` без катастрофического сокращения.
/// The quadratic `a·x² + b·x + c = 0` without catastrophic cancellation.
///
/// # Математика / Math
/// `MATH.md` §8: `D = b² − 4ac`; при `|a| < ε` — линейный случай;
/// `q = −½(b + sign(b)·√D)`, `x₁ = q/a`, `x₂ = c/q`.
/// `MATH.md` §8: `D = b² − 4ac`; for `|a| < ε` the linear case;
/// `q = −½(b + sign(b)·√D)`, `x₁ = q/a`, `x₂ = c/q`.
///
/// Порог «малого a» относителен: `|a| ≤ τ_rel·max(|b|, |c|)` (`MATH.md` §1).
/// The "small a" threshold is relative: `|a| ≤ τ_rel·max(|b|, |c|)` (`MATH.md` §1).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// `D < 0` → пусто; `D = 0` → один корень; `a = b = 0` → пусто;
/// неконечные коэффициенты → пусто. Коэффициенты должны быть умеренной
/// величины: переполнение `b²` даёт бесконечный дискриминант.
/// `D < 0` → empty; `D = 0` → one root; `a = b = 0` → empty; non-finite
/// coefficients → empty. Coefficients must be of moderate magnitude: an
/// overflow of `b²` yields an infinite discriminant.
///
/// # Сложность / Complexity
/// O(1), без аллокаций (inline-ёмкость `SmallVec`).
/// O(1), allocation-free (inline capacity of `SmallVec`).
pub fn quadratic(a: f64, b: f64, c: f64) -> Roots {
    let mut roots = Roots::default();
    if !a.is_finite() || !b.is_finite() || !c.is_finite() {
        return roots;
    }
    let scale = b.abs().max(c.abs());
    if a == 0.0 || a.abs() <= TAU_RELATIVE * scale {
        // Линейный случай / the linear case.
        if b.abs() > EPS_GUARD {
            push_finite(&mut roots, -c / b);
        }
        return roots;
    }
    let d = b * b - 4.0 * a * c;
    if d < 0.0 {
        return roots;
    }
    if d == 0.0 {
        push_finite(&mut roots, -b / (2.0 * a));
        return roots;
    }
    let sign_b = if b >= 0.0 { 1.0 } else { -1.0 };
    let q = -0.5 * (b + sign_b * libm::sqrt(d));
    let x1 = q / a;
    if q.abs() > EPS_GUARD {
        let x2 = c / q;
        push_finite(&mut roots, x1);
        push_finite(&mut roots, x2);
    } else {
        push_finite(&mut roots, x1);
    }
    sort_ascending(&mut roots);
    roots
}

#[cfg(test)]
mod tests {
    use super::{quadratic, Roots};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn quadratic_two_distinct_roots_are_sorted() {
        let r = quadratic(1.0, -3.0, 2.0);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], 1.0));
        assert!(close(r.real[1], 2.0));
    }

    #[test]
    fn quadratic_double_root_returns_single_value() {
        let r = quadratic(1.0, -2.0, 1.0);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 1.0));
    }

    #[test]
    fn quadratic_negative_discriminant_is_empty() {
        let r = quadratic(1.0, 0.0, 1.0);
        assert!(r.real.is_empty());
    }

    #[test]
    fn quadratic_zero_leading_falls_back_to_linear() {
        let r = quadratic(0.0, 2.0, -4.0);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 2.0));
    }

    #[test]
    fn quadratic_tiny_leading_uses_linear_branch() {
        let r = quadratic(1.0e-20, 2.0, -4.0);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 2.0));
    }

    #[test]
    fn quadratic_avoids_catastrophic_cancellation() {
        // Наивная формула даёт x₂ = 0; устойчивая — −1e-8.
        // The naive formula gives x₂ = 0; the stable one gives −1e-8.
        let r = quadratic(1.0, 1.0e8, 1.0);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], -1.0e8));
        assert!(close(r.real[1], -1.0e-8));
        let x = r.real[1];
        let resid = (x + 1.0e8) * x + 1.0;
        assert!(resid.abs() <= TAU_RELATIVE * (1.0 + 1.0e8 * x.abs()));
    }

    #[test]
    fn quadratic_discriminant_near_zero_keeps_roots_finite() {
        let r = quadratic(1.0, 2.0, 1.0 - 1.0e-14);
        assert_eq!(r.real.len(), 2);
        for x in r.real.iter() {
            assert!(x.is_finite());
            // (x + 1)² − 1e-14 = 0 → корни около −1.
            // (x + 1)² − 1e-14 = 0 → roots near −1.
            assert!((x + 1.0).abs() <= 1.0e-6);
        }
    }

    #[test]
    fn quadratic_zero_polynomial_is_empty() {
        assert!(quadratic(0.0, 0.0, 0.0).real.is_empty());
        assert!(quadratic(0.0, 0.0, 5.0).real.is_empty());
    }

    #[test]
    fn quadratic_pure_square_has_zero_root() {
        let r = quadratic(1.0, 0.0, 0.0);
        assert_eq!(r.real.len(), 1);
        assert!(close(r.real[0], 0.0));
    }

    #[test]
    fn quadratic_symmetric_roots_have_opposite_signs() {
        let r = quadratic(1.0, 0.0, -4.0);
        assert_eq!(r.real.len(), 2);
        assert!(close(r.real[0], -2.0));
        assert!(close(r.real[1], 2.0));
    }

    #[test]
    fn quadratic_non_finite_input_is_empty() {
        assert!(quadratic(f64::NAN, 1.0, 1.0).real.is_empty());
        assert!(quadratic(1.0, f64::INFINITY, 1.0).real.is_empty());
    }

    #[test]
    fn roots_default_is_empty() {
        let r = Roots::default();
        assert!(r.real.is_empty());
    }
}
