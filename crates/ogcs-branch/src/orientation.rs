// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-branch (уровень 5)
// Файл   : src/orientation.rs
// Назначение: знаки ориентаций треугольников через точные предикаты.
// Purpose   : triangle orientation signs via exact predicates.
//
// Математика: MATH.md §8 (orient2d, адаптивные предикаты Shewchuk), §16 (подпись)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `ogcs_math::orient2d_sign` — точный предикат уровня 1
// (имя зафиксировано в ENGINEERING.md B2), состав `Sign::{Neg, Zero, Pos}` принят
// минимально работоспособным (D-018).
// Assumption: `ogcs_math::orient2d_sign` is the level-1 exact predicate (the name is
// fixed by ENGINEERING.md B2); the `Sign::{Neg, Zero, Pos}` set is taken as a minimal
// workable definition (D-018).

use ogcs_math::{orient2d_sign, Sign, Vec2};

/// Знак ориентации треугольника `abc`.
/// Orientation sign of triangle `abc`.
///
/// # Математика / Math
/// `MATH.md` §8: `orient2d(a,b,c) = det[[a−c],[b−c]]`, быстрая оценка + граница
/// ошибки, при сомнении — точное разложение; знак гарантированно верен.
/// `MATH.md` §8: `orient2d(a,b,c)` with a fast filter and an error bound, falling
/// back to an exact expansion; the sign is guaranteed correct.
///
/// # Единицы / Units
/// Безразмерные координаты; знак не зависит от масштаба.
/// Dimensionless coordinates; the sign is scale-independent.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: коллинеарность даёт `Sign::Zero`.
/// Returns no errors: collinearity yields `Sign::Zero`.
pub fn triangle_sign(a: Vec2, b: Vec2, c: Vec2) -> Sign {
    orient2d_sign(a, b, c)
}

/// Сохранилась ли ориентация.
/// Whether the orientation was preserved.
///
/// # Математика / Math
/// `MATH.md` §16: переворот — смена знака подписи; вырождение (`Zero`) не считается
/// переворотом, так как знак в нём не определён.
/// `MATH.md` §16: a flip is a sign change; degeneracy (`Zero`) is not a flip because
/// the sign is undefined there.
///
/// # Единицы / Units
/// Безразмерные знаки. / Dimensionless signs.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
pub fn keep_orientation(before: Sign, after: Sign) -> bool {
    match (before, after) {
        (Sign::Zero, _) | (_, Sign::Zero) => true,
        (Sign::Pos, Sign::Pos) | (Sign::Neg, Sign::Neg) => true,
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ccw_triangle_is_positive() {
        let s = triangle_sign(
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(0.0, 1.0),
        );
        assert!(matches!(s, Sign::Pos));
    }

    #[test]
    fn cw_triangle_is_negative() {
        let s = triangle_sign(
            Vec2::new(0.0, 0.0),
            Vec2::new(0.0, 1.0),
            Vec2::new(1.0, 0.0),
        );
        assert!(matches!(s, Sign::Neg));
    }

    #[test]
    fn collinear_triangle_is_zero() {
        let s = triangle_sign(
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(2.0, 0.0),
        );
        assert!(matches!(s, Sign::Zero));
    }

    #[test]
    fn nearly_collinear_sign_is_stable() {
        let eps = 1e-18;
        let s = triangle_sign(
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(2.0, eps),
        );
        assert!(matches!(s, Sign::Pos));
    }

    #[test]
    fn orientation_kept_only_for_same_nonzero_sign() {
        assert!(keep_orientation(Sign::Pos, Sign::Pos));
        assert!(keep_orientation(Sign::Neg, Sign::Neg));
        assert!(!keep_orientation(Sign::Pos, Sign::Neg));
        assert!(keep_orientation(Sign::Zero, Sign::Neg));
        assert!(keep_orientation(Sign::Pos, Sign::Zero));
    }
}
