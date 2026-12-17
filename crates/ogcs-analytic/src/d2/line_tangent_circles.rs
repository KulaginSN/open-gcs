// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d2/line_tangent_circles.rs
// Назначение: общие касательные двух окружностей (до четырёх).
// Purpose   : common tangents of two circles (up to four).
//
// Математика: MATH.md §15 (общие касательные), §3 (знаковое касание), §16 (сторона)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_constraints::TangentSide;
use ogcs_core::SmallVec;
use ogcs_math::Vec2;

use crate::point_two_distances::{
    add2, finite2, lin_eps, mul2, norm2, perp2, scale_of, sub2, unit2, EPS_GUARD,
};

/// Окружность: центр и радиус. / Circle: centre and radius.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
#[derive(Clone, Copy, Debug)]
pub struct CircleData {
    /// Центр. / Centre.
    pub c: Vec2,
    /// Радиус. / Radius.
    pub r: f64,
}

/// Общая касательная: точки касания и сторона.
/// Common tangent: touch points and side.
///
/// # Математика / Math
/// `MATH.md` §16: сторона касания — часть подписи ветви.
/// `MATH.md` §16: the tangent side is part of the branch signature.
#[derive(Clone, Copy, Debug)]
pub struct TangentLine {
    /// Точка касания на первой окружности. / Touch point on the first circle.
    pub p: Vec2,
    /// Точка касания на второй окружности. / Touch point on the second circle.
    pub q: Vec2,
    /// Внешняя или внутренняя касательная. / External or internal tangent.
    pub side: TangentSide,
}

/// Общие касательные двух окружностей. / Common tangents of two circles.
///
/// # Математика / Math
/// `MATH.md` §15: `n̂·(c₁−c₂) = σ₁r₁ − σ₂r₂ = k`,
/// `n̂ = (k/|d|²)·d ± √(1 − k²/|d|²)·perp(d)/|d|`, `h = n̂·c₁ − σ₁r₁`.
/// Комбинации `(σ₁,σ₂)` и `±` дают одну и ту же прямую при одновременной смене
/// знаков, поэтому фиксируется `σ₁ = +1`, а `σ₂ = ±1` — всего до четырёх прямых.
/// `MATH.md` §15: same formulas. Flipping all signs gives the same line, so
/// `σ₁ = +1` is fixed and `σ₂ = ±1`, yielding up to four lines.
///
/// # Единицы / Units
/// Безразмерные; допуск `τ_lin · s`. / Dimensionless; tolerance `τ_lin · s`.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: вырождение или отсутствие касательных → пустой набор.
/// Returns no errors: degeneracy or no tangents → empty set.
///
/// # Вырождения / Degeneracies
/// Концентрические окружности (`|c₁−c₂| → 0`) → пустой набор.
/// Concentric circles (`|c₁−c₂| → 0`) → empty set.
pub fn common_tangents(a: CircleData, b: CircleData) -> SmallVec<TangentLine, 4> {
    let mut out: SmallVec<TangentLine, 4> = SmallVec::new();
    if !finite2(a.c) || !finite2(b.c) || !a.r.is_finite() || !b.r.is_finite() {
        return out;
    }
    if a.r < 0.0 || b.r < 0.0 {
        return out;
    }
    let d = sub2(a.c, b.c);
    let dd = d.x * d.x + d.y * d.y;
    let len = norm2(d);
    let s = scale_of(&[len, a.r, b.r, a.c.x, a.c.y, b.c.x, b.c.y]);
    let eps = lin_eps(s);
    if len <= eps || dd <= EPS_GUARD {
        return out;
    }
    for sigma2 in [1.0f64, -1.0f64] {
        let k = a.r - sigma2 * b.r;
        if k.abs() > len + eps {
            continue;
        }
        let disc = 1.0 - (k * k) / dd;
        if disc < -eps {
            continue;
        }
        let root = if disc > 0.0 { disc.sqrt() } else { 0.0 };
        for sign in [1.0f64, -1.0f64] {
            let base = mul2(d, k / dd);
            let off = mul2(perp2(d), sign * root / len);
            let n = match unit2(add2(base, off)) {
                Some(n) => n,
                None => continue,
            };
            let p = sub2(a.c, mul2(n, a.r));
            let q = sub2(b.c, mul2(n, sigma2 * b.r));
            if !finite2(p) || !finite2(q) {
                continue;
            }
            let side = if sigma2 > 0.0 {
                TangentSide::External
            } else {
                TangentSide::Internal
            };
            let mut duplicate = false;
            for t in out.iter() {
                if norm2(sub2(t.p, p)) <= eps && norm2(sub2(t.q, q)) <= eps {
                    duplicate = true;
                    break;
                }
            }
            if !duplicate && out.len() < 4 {
                out.push(TangentLine { p, q, side });
            }
            if root <= eps {
                break;
            }
        }
    }
    out
}

/// Единичная нормаль прямой по двум точкам (для проверок).
/// Unit normal of a line through two points (for checks).
#[cfg(test)]
fn line_normal(p: Vec2, q: Vec2) -> Option<Vec2> {
    unit2(perp2(sub2(q, p)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point_two_distances::{dot2, v2};

    #[test]
    fn equal_circles_have_four_tangents() {
        let a = CircleData {
            c: v2(0.0, 0.0),
            r: 1.0,
        };
        let b = CircleData {
            c: v2(5.0, 0.0),
            r: 1.0,
        };
        let t = common_tangents(a, b);
        assert_eq!(t.len(), 4);
    }

    #[test]
    fn tangent_points_lie_on_circles() {
        let a = CircleData {
            c: v2(0.0, 0.0),
            r: 2.0,
        };
        let b = CircleData {
            c: v2(7.0, 1.0),
            r: 3.0,
        };
        for t in common_tangents(a, b).iter() {
            assert!((norm2(sub2(t.p, a.c)) - a.r).abs() < 1e-9);
            assert!((norm2(sub2(t.q, b.c)) - b.r).abs() < 1e-9);
            let n = line_normal(t.p, t.q).unwrap();
            assert!(dot2(n, sub2(t.p, a.c)).abs() > 1.0 - 1e-9);
        }
    }

    #[test]
    fn concentric_circles_have_no_tangents() {
        let a = CircleData {
            c: v2(0.0, 0.0),
            r: 1.0,
        };
        let b = CircleData {
            c: v2(0.0, 0.0),
            r: 2.0,
        };
        assert!(common_tangents(a, b).is_empty());
    }

    #[test]
    fn nested_circles_have_no_tangents() {
        let a = CircleData {
            c: v2(0.0, 0.0),
            r: 5.0,
        };
        let b = CircleData {
            c: v2(1.0, 0.0),
            r: 1.0,
        };
        assert!(common_tangents(a, b).is_empty());
    }
}
