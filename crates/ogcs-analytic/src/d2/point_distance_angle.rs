// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d2/point_distance_angle.rs
// Назначение: точка по расстоянию и углу от направления.
// Purpose   : point from a distance and an angle relative to a direction.
//
// Математика: MATH.md §15 (p = a + d·Rot(θ)·û), §8 (углы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::SmallVec;
use ogcs_math::Vec2;

use crate::point_two_distances::{add2, finite2, mul2, rot2, v2};

/// Точка по расстоянию и углу. / Point from distance and angle.
///
/// # Математика / Math
/// `MATH.md` §15: `p = a + d·Rot(θ)·û`, где `û = (cos dir, sin dir)`.
/// Формула даёт одну точку; ёмкость 2 — запас контракта для парных ветвей.
/// `MATH.md` §15: `p = a + d·Rot(θ)·û` with `û = (cos dir, sin dir)`.
/// The formula yields one point; capacity 2 is the contract's reserve.
///
/// # Единицы / Units
/// Углы в радианах, длины безразмерные. / Angles in radians, lengths dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: неконечные данные дают пустой набор.
/// Returns no errors: non-finite data yields an empty set.
pub fn solve_distance_angle(
    base: Vec2,
    dir: f64,
    dist: f64,
    angle: f64,
) -> SmallVec<Vec2, 2> {
    let mut out = SmallVec::new();
    if !finite2(base) || !dir.is_finite() || !dist.is_finite() || !angle.is_finite() {
        return out;
    }
    let u = v2(dir.cos(), dir.sin());
    let p = add2(base, mul2(rot2(u, angle), dist));
    if finite2(p) {
        out.push(p);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point_two_distances::{norm2, sub2};

    #[test]
    fn distance_is_preserved() {
        let base = v2(1.0, 2.0);
        let r = solve_distance_angle(base, 0.0, 4.0, 0.0);
        assert_eq!(r.len(), 1);
        let p = r[0];
        assert!((norm2(sub2(p, base)) - 4.0).abs() < 1e-12);
    }

    #[test]
    fn right_angle_rotates_direction() {
        let r = solve_distance_angle(v2(0.0, 0.0), 0.0, 1.0, core::f64::consts::FRAC_PI_2);
        assert!(r[0].x.abs() < 1e-12);
        assert!((r[0].y - 1.0).abs() < 1e-12);
    }

    #[test]
    fn non_finite_input_is_rejected() {
        assert!(solve_distance_angle(v2(0.0, 0.0), f64::NAN, 1.0, 0.0).is_empty());
    }
}
