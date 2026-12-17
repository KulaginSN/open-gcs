// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d2/circle_tangent_three.rs
// Назначение: задача Аполлония — окружность, касательная к трём (до восьми ветвей).
// Purpose   : Apollonius problem — a circle tangent to three (up to eight branches).
//
// Математика: MATH.md §15 (Аполлоний), §8 (устойчивый квадрат), §1 (допуски)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::SmallVec;

use crate::line_tangent_circles::CircleData;
use crate::point_two_distances::{
    finite2, lin_eps, norm2, scale_of, sub2, v2, EPS_GUARD, TAU_LINEAR,
};

/// Окружность, касательная к трём заданным. / Circle tangent to three given circles.
///
/// # Математика / Math
/// `MATH.md` §15: `|c − cᵢ| = r + σᵢrᵢ`, `σᵢ = ±1` → 8 комбинаций; попарное
/// вычитание даёт линейные уравнения по `(c_x, c_y, r)`, подстановка — квадратное
/// по `r`; отбор `r > 0` и проверка знаков.
/// `MATH.md` §15: same derivation; pairwise subtraction is linear in `(c_x, c_y, r)`,
/// substitution gives a quadratic in `r`; keep `r > 0` and verify the signs.
///
/// # Единицы / Units
/// Безразмерные; допуск `τ_lin · s`. / Dimensionless; tolerance `τ_lin · s`.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: вырождение (коллинеарные центры) → пустой набор.
/// Returns no errors: degeneracy (collinear centres) → empty set.
///
/// # Сложность / Complexity
/// O(1): восемь комбинаций, каждая — квадратное уравнение.
/// O(1): eight combinations, each a quadratic equation.
pub fn apollonius(a: CircleData, b: CircleData, c: CircleData) -> SmallVec<CircleData, 8> {
    let mut out: SmallVec<CircleData, 8> = SmallVec::new();
    let circles = [a, b, c];
    for cd in circles.iter() {
        if !finite2(cd.c) || !cd.r.is_finite() || cd.r < 0.0 {
            return out;
        }
    }
    let s = scale_of(&[
        a.c.x, a.c.y, a.r, b.c.x, b.c.y, b.r, c.c.x, c.c.y, c.r,
    ]);
    let eps = lin_eps(s);

    for sa in [1.0f64, -1.0f64] {
        for sb in [1.0f64, -1.0f64] {
            for sc in [1.0f64, -1.0f64] {
                let signs = [sa, sb, sc];
                let mut k = [0.0f64; 3];
                let mut sv = [0.0f64; 3];
                for (i, cd) in circles.iter().enumerate() {
                    let si = match signs.get(i) {
                        Some(&v) => v,
                        None => continue,
                    };
                    sv[i] = si * cd.r;
                    k[i] = cd.c.x * cd.c.x + cd.c.y * cd.c.y - sv[i] * sv[i];
                }
                let a11 = 2.0 * (b.c.x - a.c.x);
                let a12 = 2.0 * (b.c.y - a.c.y);
                let a21 = 2.0 * (c.c.x - a.c.x);
                let a22 = 2.0 * (c.c.y - a.c.y);
                let det = a11 * a22 - a12 * a21;
                if det.abs() <= EPS_GUARD {
                    continue;
                }
                let b1 = k[1] - k[0];
                let b2 = k[2] - k[0];
                let v1 = 2.0 * (sv[1] - sv[0]);
                let v2v = 2.0 * (sv[2] - sv[0]);
                let ux = (b1 * a22 - b2 * a12) / det;
                let uy = (a11 * b2 - a21 * b1) / det;
                let vx = (v1 * a22 - v2v * a12) / det;
                let vy = (a11 * v2v - a21 * v1) / det;
                let wx = ux - a.c.x;
                let wy = uy - a.c.y;
                let qa = vx * vx + vy * vy - 1.0;
                let qb = -2.0 * (wx * vx + wy * vy + sv[0]);
                let qc = wx * wx + wy * wy - sv[0] * sv[0];
                for r in quadratic(qa, qb, qc).iter() {
                    let r = *r;
                    if r <= eps {
                        continue;
                    }
                    let centre = v2(ux - r * vx, uy - r * vy);
                    if !finite2(centre) {
                        continue;
                    }
                    let mut ok = true;
                    for (i, cd) in circles.iter().enumerate() {
                        let target = r + sv[i];
                        if target < -eps {
                            ok = false;
                            break;
                        }
                        let dist = norm2(sub2(centre, cd.c));
                        if (dist - target).abs() > eps.max(TAU_LINEAR * dist) {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }
                    let mut duplicate = false;
                    for e in out.iter() {
                        if norm2(sub2(e.c, centre)) <= eps && (e.r - r).abs() <= eps {
                            duplicate = true;
                            break;
                        }
                    }
                    if !duplicate && out.len() < 8 {
                        out.push(CircleData { c: centre, r });
                    }
                }
            }
        }
    }
    out
}

/// Устойчивое решение квадратного уравнения. / Stable quadratic solve.
///
/// # Математика / Math
/// `MATH.md` §8: при `|a| < ε` — линейный случай; иначе
/// `q = −½(b + sign(b)√D)`, `x₁ = q/a`, `x₂ = c/q` (без сокращения).
/// `MATH.md` §8: linear case when `|a| < ε`; otherwise the cancellation-free form.
fn quadratic(a: f64, b: f64, c: f64) -> SmallVec<f64, 2> {
    let mut out = SmallVec::new();
    if !a.is_finite() || !b.is_finite() || !c.is_finite() {
        return out;
    }
    let eps_a = TAU_LINEAR * b.abs().max(c.abs()).max(1.0);
    if a.abs() <= eps_a {
        if b.abs() > EPS_GUARD {
            out.push(-c / b);
        }
        return out;
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return out;
    }
    let root = disc.sqrt();
    let sign = if b >= 0.0 { 1.0 } else { -1.0 };
    let q = -0.5 * (b + sign * root);
    if q.abs() <= EPS_GUARD {
        out.push(0.0);
        return out;
    }
    out.push(q / a);
    let second = c / q;
    if (second - q / a).abs() > EPS_GUARD {
        out.push(second);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit_at(x: f64, y: f64) -> CircleData {
        CircleData {
            c: v2(x, y),
            r: 1.0,
        }
    }

    #[test]
    fn three_unit_circles_have_solutions() {
        let r = apollonius(unit_at(0.0, 0.0), unit_at(4.0, 0.0), unit_at(0.0, 4.0));
        assert!(!r.is_empty());
        assert!(r.len() <= 8);
        for cd in r.iter() {
            assert!(cd.r > 0.0);
        }
    }

    #[test]
    fn inner_solution_touches_all_three() {
        let a = unit_at(0.0, 0.0);
        let b = unit_at(6.0, 0.0);
        let c = unit_at(3.0, 6.0);
        let sols = apollonius(a, b, c);
        assert!(!sols.is_empty());
        let first = sols[0];
        for cd in [a, b, c].iter() {
            let d = norm2(sub2(first.c, cd.c));
            let ok = (d - (first.r + cd.r)).abs() < 1e-8
                || (d - (first.r - cd.r).abs()).abs() < 1e-8;
            assert!(ok);
        }
    }

    #[test]
    fn collinear_centres_are_degenerate() {
        let r = apollonius(unit_at(0.0, 0.0), unit_at(1.0, 0.0), unit_at(2.0, 0.0));
        assert!(r.is_empty());
    }

    #[test]
    fn quadratic_handles_linear_case() {
        let r = quadratic(0.0, 2.0, -4.0);
        assert_eq!(r.len(), 1);
        assert!((r[0] - 2.0).abs() < 1e-12);
    }
}
