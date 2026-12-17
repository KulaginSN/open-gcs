// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d2/point_on_line_distance.rs
// Назначение: точка на прямой на заданном расстоянии от другой точки.
// Purpose   : point on a line at a given distance from another point.
//
// Математика: MATH.md §15 (t₀, h², t = t₀ ± √h²), §1 (допуски), §4 (вырождение L → 0)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::SmallVec;
use ogcs_math::Vec2;

use crate::point_two_distances::{
    add2, cross2, dot2, finite2, lin_eps, mul2, norm2, scale_of, sub2, EPS_GUARD,
};

/// Точка на прямой `ab` на расстоянии `d` от `p`: до двух ветвей.
/// Point on line `ab` at distance `d` from `p`: up to two branches.
///
/// # Математика / Math
/// `MATH.md` §15: `t₀ = (p−a)·û`, `h² = d² − |p−a−t₀û|²`, `t = t₀ ± √h²`,
/// искомая точка `a + t·û`.
/// `MATH.md` §15: same formulas, the sought point is `a + t·û`.
///
/// # Единицы / Units
/// Безразмерные; допуск `τ_lin · s`. / Dimensionless; tolerance `τ_lin · s`.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: вырожденная прямая или недостижимое расстояние → пустой набор.
/// Returns no errors: a degenerate line or unreachable distance → empty set.
///
/// # Вырождения / Degeneracies
/// `|b − a| → 0` → пустой набор (нулевая длина, `MATH.md` §4).
/// `|b − a| → 0` → empty set (zero length, `MATH.md` §4).
pub fn solve_point_on_line_distance(a: Vec2, b: Vec2, p: Vec2, d: f64) -> SmallVec<Vec2, 2> {
    let mut out = SmallVec::new();
    if !finite2(a) || !finite2(b) || !finite2(p) || !d.is_finite() || d < 0.0 {
        return out;
    }
    let dv = sub2(b, a);
    let len = norm2(dv);
    let s = scale_of(&[len, d, a.x, a.y, p.x, p.y]);
    let eps = lin_eps(s);
    if len <= eps {
        return out;
    }
    let u = mul2(dv, 1.0 / len);
    let w = sub2(p, a);
    let t0 = dot2(w, u);
    let cr = cross2(u, w);
    let h2 = d * d - cr * cr;
    let tol2 = eps * s.max(EPS_GUARD);
    if h2 < -tol2 {
        return out;
    }
    let h = if h2 > 0.0 { h2.sqrt() } else { 0.0 };
    out.push(add2(a, mul2(u, t0 + h)));
    if h > eps {
        out.push(add2(a, mul2(u, t0 - h)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point_two_distances::v2;

    #[test]
    fn two_points_at_distance_on_axis() {
        let r = solve_point_on_line_distance(v2(0.0, 0.0), v2(10.0, 0.0), v2(5.0, 3.0), 5.0);
        assert_eq!(r.len(), 2);
        for p in r.iter() {
            assert!(p.y.abs() < 1e-12);
            assert!((norm2(sub2(*p, v2(5.0, 3.0))) - 5.0).abs() < 1e-9);
        }
    }

    #[test]
    fn tangent_distance_gives_one_point() {
        let r = solve_point_on_line_distance(v2(0.0, 0.0), v2(1.0, 0.0), v2(0.0, 2.0), 2.0);
        assert_eq!(r.len(), 1);
    }

    #[test]
    fn degenerate_line_gives_nothing() {
        let r = solve_point_on_line_distance(v2(1.0, 1.0), v2(1.0, 1.0), v2(0.0, 0.0), 1.0);
        assert!(r.is_empty());
    }
}
