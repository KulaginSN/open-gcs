// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d2/point_two_distances.rs
// Назначение: пересечение двух окружностей (две ветви) и общие 2D-хелперы крейта.
// Purpose   : intersection of two circles (two branches) and shared 2D helpers.
//
// Математика: MATH.md §15 (пересечение окружностей), §1 (допуски), §8 (устойчивость),
//             §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения о внешнем API (запрос владельцам; контракты нижних уровней не присланы):
// Assumptions on the external API (request to owners; lower contracts not provided):
//   Vec2::{new(x, y)}, поля `.x`, `.y`, Vec2: Copy; аналогично Vec3 `.z`.
//   Vec2::{new(x, y)}, fields `.x`, `.y`, Vec2: Copy; likewise Vec3 `.z`.
//   Transform3::{identity(), from_rotation_translation([f64; 4], Vec3)}, Transform3: Clone.
//   CurveEval::{eval(p, t), derivative(p, t), domain(p)}.
//   Model::{constraint(id), params()}; EvalCtx::constraint(id); VarId::index().
//   TangentSide::{External, Internal} — имена из MATH.md §16.
//   TangentSide::{External, Internal} — names taken from MATH.md §16.

use ogcs_core::SmallVec;
use ogcs_math::Vec2;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
pub(crate) const EPS_GUARD: f64 = 1e-300;

/// Относительный линейный допуск. / Relative linear tolerance.
/// `MATH.md` §20: `TAU_LINEAR = 1e-10`; абсолютный = `τ_lin · s` (§1).
/// `MATH.md` §20: `TAU_LINEAR = 1e-10`; absolute = `τ_lin · s` (§1).
pub(crate) const TAU_LINEAR: f64 = 1e-10;

/// Угловой допуск, рад (абсолютный). / Angular tolerance, rad (absolute).
/// `MATH.md` §20: `TAU_ANGULAR = 1e-9`.
pub(crate) const TAU_ANGULAR: f64 = 1e-9;

/// Вход пересечения двух окружностей. / Input of two-circle intersection.
///
/// # Математика / Math
/// `MATH.md` §15: `|p − a| = ra`, `|p − b| = rb`.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internally.
#[derive(Clone, Copy, Debug)]
pub struct TwoDistanceInput {
    /// Центр первой окружности. / Centre of the first circle.
    pub a: Vec2,
    /// Радиус первой окружности. / Radius of the first circle.
    pub ra: f64,
    /// Центр второй окружности. / Centre of the second circle.
    pub b: Vec2,
    /// Радиус второй окружности. / Radius of the second circle.
    pub rb: f64,
}

/// Пересечение двух окружностей: до двух ветвей.
/// Intersection of two circles: up to two branches.
///
/// # Математика / Math
/// `MATH.md` §15: `d = |c₂−c₁|`, `ê = (c₂−c₁)/d`,
/// `a = (r₁²−r₂²+d²)/(2d)`, `h = √(r₁²−a²)`, `p = c₁ + a·ê ± h·perp(ê)`.
/// Условия: `|r₁−r₂| ≤ d ≤ r₁+r₂`; `d ≈ 0` — вырождение.
/// `MATH.md` §15: same formulas; existence `|r₁−r₂| ≤ d ≤ r₁+r₂`; `d ≈ 0` is degenerate.
///
/// # Единицы / Units
/// Безразмерные; допуск `τ_lin · s`, где `s` — характерный размер задачи.
/// Dimensionless; tolerance `τ_lin · s` with `s` the characteristic size.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: вырождение и отсутствие решений дают пустой набор.
/// Returns no errors: degeneracy or absence of solutions yields an empty set.
///
/// # Вырождения / Degeneracies
/// Совпадающие центры, непересекающиеся или вложенные окружности → пустой набор.
/// Coincident centres, disjoint or nested circles → empty set.
pub fn solve_two_distances(i: &TwoDistanceInput) -> SmallVec<Vec2, 2> {
    let mut out = SmallVec::new();
    if !finite2(i.a) || !finite2(i.b) || !i.ra.is_finite() || !i.rb.is_finite() {
        return out;
    }
    if i.ra < 0.0 || i.rb < 0.0 {
        return out;
    }
    let dv = sub2(i.b, i.a);
    let d = norm2(dv);
    let s = d.max(i.ra).max(i.rb);
    let eps = lin_eps(s);
    if d <= eps {
        return out;
    }
    if d > i.ra + i.rb + eps {
        return out;
    }
    if d < (i.ra - i.rb).abs() - eps {
        return out;
    }
    let e = mul2(dv, 1.0 / d);
    let a = (i.ra * i.ra - i.rb * i.rb + d * d) / (2.0 * d);
    let h2 = i.ra * i.ra - a * a;
    let tol2 = eps * s.max(EPS_GUARD);
    if h2 < -tol2 {
        return out;
    }
    let h = if h2 > 0.0 { h2.sqrt() } else { 0.0 };
    let base = add2(i.a, mul2(e, a));
    let off = mul2(perp2(e), h);
    out.push(add2(base, off));
    if h > eps {
        out.push(sub2(base, off));
    }
    out
}

/// Конструктор вектора. / Vector constructor.
pub(crate) fn v2(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

/// Сумма. / Sum.
pub(crate) fn add2(a: Vec2, b: Vec2) -> Vec2 {
    v2(a.x + b.x, a.y + b.y)
}

/// Разность. / Difference.
pub(crate) fn sub2(a: Vec2, b: Vec2) -> Vec2 {
    v2(a.x - b.x, a.y - b.y)
}

/// Умножение на скаляр. / Scalar multiplication.
pub(crate) fn mul2(a: Vec2, k: f64) -> Vec2 {
    v2(a.x * k, a.y * k)
}

/// Скалярное произведение. / Dot product.
pub(crate) fn dot2(a: Vec2, b: Vec2) -> f64 {
    a.x * b.x + a.y * b.y
}

/// Псевдоскалярное произведение. / Cross product (scalar).
pub(crate) fn cross2(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// Перпендикуляр `perp(v) = (−v_y, v_x)`. / Perpendicular `perp(v) = (−v_y, v_x)`.
/// `MATH.md` §0.
pub(crate) fn perp2(a: Vec2) -> Vec2 {
    v2(-a.y, a.x)
}

/// Евклидова норма (устойчиво к масштабу). / Euclidean norm (scale-safe).
pub(crate) fn norm2(a: Vec2) -> f64 {
    a.x.hypot(a.y)
}

/// Единичное направление или `None` при вырождении.
/// Unit direction or `None` when degenerate.
pub(crate) fn unit2(a: Vec2) -> Option<Vec2> {
    let n = norm2(a);
    if n <= EPS_GUARD {
        None
    } else {
        Some(mul2(a, 1.0 / n))
    }
}

/// Поворот вектора на угол. / Rotation of a vector by an angle.
/// `MATH.md` §15: `Rot(θ)`.
pub(crate) fn rot2(a: Vec2, ang: f64) -> Vec2 {
    let (s, c) = ang.sin_cos();
    v2(c * a.x - s * a.y, s * a.x + c * a.y)
}

/// Абсолютный линейный допуск от масштаба. / Absolute linear tolerance from scale.
/// `MATH.md` §1: `ε_lin = τ_lin · s`.
pub(crate) fn lin_eps(s: f64) -> f64 {
    (TAU_LINEAR * s.abs()).max(EPS_GUARD)
}

/// Проверка конечности координат. / Finiteness check of coordinates.
pub(crate) fn finite2(a: Vec2) -> bool {
    a.x.is_finite() && a.y.is_finite()
}

/// Характерный масштаб набора величин. / Characteristic scale of a set of values.
pub(crate) fn scale_of(vals: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for &v in vals {
        if v.is_finite() {
            s = s.max(v.abs());
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_circles_give_two_branches() {
        let i = TwoDistanceInput {
            a: v2(0.0, 0.0),
            ra: 5.0,
            b: v2(6.0, 0.0),
            rb: 5.0,
        };
        let r = solve_two_distances(&i);
        assert_eq!(r.len(), 2);
        for p in r.iter() {
            assert!((norm2(sub2(*p, i.a)) - 5.0).abs() < 1e-9);
            assert!((norm2(sub2(*p, i.b)) - 5.0).abs() < 1e-9);
        }
    }

    #[test]
    fn tangent_circles_give_one_branch() {
        let i = TwoDistanceInput {
            a: v2(0.0, 0.0),
            ra: 2.0,
            b: v2(5.0, 0.0),
            rb: 3.0,
        };
        assert_eq!(solve_two_distances(&i).len(), 1);
    }

    #[test]
    fn disjoint_circles_give_no_branch() {
        let i = TwoDistanceInput {
            a: v2(0.0, 0.0),
            ra: 1.0,
            b: v2(10.0, 0.0),
            rb: 1.0,
        };
        assert!(solve_two_distances(&i).is_empty());
    }

    #[test]
    fn coincident_centres_are_degenerate() {
        let i = TwoDistanceInput {
            a: v2(1.0, 1.0),
            ra: 2.0,
            b: v2(1.0, 1.0),
            rb: 2.0,
        };
        assert!(solve_two_distances(&i).is_empty());
    }
}
