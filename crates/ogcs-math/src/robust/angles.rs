// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/robust/angles.rs
// Назначение: нормализация углов в (−π, π], разность углов и устойчивый atan2.
// Purpose   : angle normalisation into (−π, π], angle difference and a robust atan2.
//
// Математика: MATH.md §8 (wrap_pi = a − 2π·round(a/2π); angle_diff = wrap_pi(a−b);
//             atan2_robust(0,0) → 0), §3 (разности углов нормализуются)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — libm, core.

use core::f64::consts::{PI, TAU};

/// Нормализует угол в `(−π, π]`. / Normalises an angle into `(−π, π]`.
///
/// # Математика / Math
/// `MATH.md` §8: `wrap_pi(a) = a − 2π·round(a/(2π))`; граница `−π` отображается
/// в `+π`, чтобы интервал был полуоткрытым.
/// `MATH.md` §8: `wrap_pi(a) = a − 2π·round(a/(2π))`; the `−π` boundary is mapped
/// to `+π` so the interval is half-open.
///
/// # Единицы / Units
/// Радианы. / Radians.
///
/// # Вырождения / Degeneracies
/// Неконечный аргумент возвращается как есть; при `|a| ≫ 2π` точность теряется
/// из-за сокращения (формула `MATH.md` сохраняется).
/// A non-finite argument is returned unchanged; for `|a| ≫ 2π` precision is lost
/// to cancellation (the `MATH.md` formula is kept).
#[inline]
pub fn wrap_pi(a: f64) -> f64 {
    if !a.is_finite() {
        return a;
    }
    let k = libm::round(a / TAU);
    let mut r = a - TAU * k;
    if r <= -PI {
        r += TAU;
    } else if r > PI {
        r -= TAU;
    }
    r
}

/// Разность углов `a − b`, нормализованная в `(−π, π]`.
/// The angle difference `a − b`, normalised into `(−π, π]`.
///
/// # Математика / Math
/// `MATH.md` §8: `angle_diff = wrap_pi(a − b)`; снимает разрыв на ±π.
/// `MATH.md` §8: `angle_diff = wrap_pi(a − b)`; removes the ±π discontinuity.
///
/// # Единицы / Units
/// Радианы. / Radians.
///
/// # Ошибки / Errors
/// Паник нет; неконечные аргументы дают неконечный результат.
/// No panics; non-finite arguments yield a non-finite result.
#[inline]
pub fn angle_diff(a: f64, b: f64) -> f64 {
    wrap_pi(a - b)
}

/// `atan2(y, x)` с определённым значением в начале координат.
/// `atan2(y, x)` with a defined value at the origin.
///
/// # Математика / Math
/// `MATH.md` §8: при `x = y = 0` возвращается `0`; вырождение фиксирует
/// вызывающий (детектор `Degeneracy` живёт в constraints).
/// `MATH.md` §8: at `x = y = 0` the result is `0`; the caller records the
/// degeneracy (the `Degeneracy` detector lives in constraints).
///
/// # Единицы / Units
/// Радианы, результат в `(−π, π]`. / Radians, the result is in `(−π, π]`.
///
/// # Сложность / Complexity
/// O(1), без аллокаций. / O(1), allocation-free.
#[inline]
pub fn atan2_robust(y: f64, x: f64) -> f64 {
    if x == 0.0 && y == 0.0 {
        return 0.0;
    }
    libm::atan2(y, x)
}

#[cfg(test)]
mod tests {
    use super::{angle_diff, atan2_robust, wrap_pi};
    use core::f64::consts::PI;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn wrap_pi_of_plus_pi_is_pi() {
        assert!(close(wrap_pi(PI), PI));
    }

    #[test]
    fn wrap_pi_of_minus_pi_is_pi() {
        assert!(close(wrap_pi(-PI), PI));
    }

    #[test]
    fn wrap_pi_of_three_pi_is_pi() {
        assert!(close(wrap_pi(3.0 * PI), PI));
    }

    #[test]
    fn wrap_pi_of_zero_and_full_turn_is_zero() {
        assert!(close(wrap_pi(0.0), 0.0));
        assert!(close(wrap_pi(2.0 * PI), 0.0));
    }

    #[test]
    fn wrap_pi_keeps_small_angles() {
        assert!(close(wrap_pi(0.25), 0.25));
        assert!(close(wrap_pi(-0.25), -0.25));
    }

    #[test]
    fn wrap_pi_result_is_in_half_open_interval() {
        for k in -20..20 {
            let a = f64::from(k) * 0.7;
            let r = wrap_pi(a);
            assert!(r > -PI && r <= PI);
        }
    }

    #[test]
    fn wrap_pi_passes_non_finite_through() {
        assert!(wrap_pi(f64::NAN).is_nan());
        assert!(wrap_pi(f64::INFINITY).is_infinite());
    }

    #[test]
    fn angle_diff_crosses_the_seam_continuously() {
        let d = angle_diff(PI - 0.1, -PI + 0.1);
        assert!(close(d, -0.2));
    }

    #[test]
    fn angle_diff_of_equal_angles_is_zero() {
        assert!(close(angle_diff(1.3, 1.3), 0.0));
    }

    #[test]
    fn angle_diff_is_antisymmetric() {
        let a = 0.7;
        let b = -2.1;
        assert!(close(angle_diff(a, b), -angle_diff(b, a)));
    }

    #[test]
    fn atan2_robust_of_origin_is_zero() {
        assert!(close(atan2_robust(0.0, 0.0), 0.0));
    }

    #[test]
    fn atan2_robust_covers_quadrants() {
        assert!(close(atan2_robust(0.0, 1.0), 0.0));
        assert!(close(atan2_robust(1.0, 0.0), PI / 2.0));
        assert!(close(atan2_robust(0.0, -1.0), PI));
        assert!(close(atan2_robust(-1.0, 0.0), -PI / 2.0));
    }

    #[test]
    fn atan2_robust_matches_polar_angle_of_vector() {
        let v = crate::vector::vec2::Vec2 { x: -1.0, y: 1.0 };
        assert!(close(v.angle(), 3.0 * PI / 4.0));
    }
}
