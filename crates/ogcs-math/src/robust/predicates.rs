// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/robust/predicates.rs
// Назначение: адаптивные геометрические предикаты — статический фильтр и точный путь.
// Purpose   : adaptive geometric predicates — a static filter and an exact path.
//
// Математика: MATH.md §8 (адаптивные предикаты Shewchuk: быстрая оценка + граница
//             ошибки, точное разложение two-sum / two-product с fma), §16 (подпись)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, libm.

use crate::robust::summation::compensated_sum;
use crate::vector::vec2::Vec2;
use crate::vector::vec3::Vec3;
use ogcs_core::SmallVec;

/// Inline-ёмкость точного разложения: покрывает orient2d/orient3d без кучи.
/// Inline capacity of an exact expansion: covers orient2d/orient3d heap-free.
const EXP_INLINE: usize = 64;

/// Консервативная граница ошибки orient2d: 32·ε_machine (запас к оценке ≈4ε).
/// Conservative orient2d error bound: 32·ε_machine (margin over the ≈4ε estimate).
const ORIENT2D_FILTER: f64 = 32.0 * f64::EPSILON;
/// Консервативная граница ошибки orient3d: 128·ε_machine.
/// Conservative orient3d error bound: 128·ε_machine.
const ORIENT3D_FILTER: f64 = 128.0 * f64::EPSILON;
/// Консервативная граница ошибки incircle: 512·ε_machine.
/// Conservative incircle error bound: 512·ε_machine.
const INCIRCLE_FILTER: f64 = 512.0 * f64::EPSILON;

/// Точное разложение: неповторяющиеся компоненты по возрастанию модуля.
/// An exact expansion: non-overlapping components by increasing magnitude.
type Exp = SmallVec<f64, EXP_INLINE>;

/// Знак геометрического предиката. / The sign of a geometric predicate.
///
/// # Единицы / Units
/// Безразмерный. / Dimensionless.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Sign {
    /// Отрицательный. / Negative.
    Neg,
    /// Точный ноль (вырождение). / Exact zero (degenerate).
    Zero,
    /// Положительный. / Positive.
    Pos,
}

/// Знак числа. / The sign of a number.
fn sign_of(v: f64) -> Sign {
    if v > 0.0 {
        Sign::Pos
    } else if v < 0.0 {
        Sign::Neg
    } else {
        Sign::Zero
    }
}

/// Точная сумма: `s + e = a + b` без округления (two-sum Кнута).
/// Exact sum: `s + e = a + b` without rounding (Knuth's two-sum).
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bv = s - a;
    let av = s - bv;
    let br = b - bv;
    let ar = a - av;
    (s, ar + br)
}

/// Точное произведение: `p + e = a·b`, остаток даёт `fma`.
/// Exact product: `p + e = a·b`, the residual comes from `fma`.
fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let e = libm::fma(a, b, -p);
    (p, e)
}

/// Точная разность как разложение из двух компонент.
/// The exact difference as a two-component expansion.
fn diff2(p: f64, q: f64) -> Exp {
    let (s, e) = two_sum(p, -q);
    let mut out = Exp::new();
    if e != 0.0 {
        out.push(e);
    }
    if s != 0.0 {
        out.push(s);
    }
    out
}

///Grow-expansion: добавляет значение к разложению, сохраняя точность.
/// Grow-expansion: adds a value to an expansion, preserving exactness.
fn grow(e: &Exp, b: f64) -> Exp {
    let mut out = Exp::new();
    let mut q = b;
    for &ei in e.iter() {
        let (qnew, h) = two_sum(q, ei);
        q = qnew;
        if h != 0.0 {
            out.push(h);
        }
    }
    if q != 0.0 {
        out.push(q);
    }
    out
}

/// Точная сумма двух разложений. / The exact sum of two expansions.
fn sum_exp(a: &Exp, b: &Exp) -> Exp {
    let mut out = a.clone();
    for &x in b.iter() {
        if x != 0.0 {
            out = grow(&out, x);
        }
    }
    out
}

/// Смена знака разложения. / Negation of an expansion.
fn neg_exp(a: &Exp) -> Exp {
    let mut out = Exp::new();
    for &x in a.iter() {
        out.push(-x);
    }
    out
}

/// Точное произведение двух разложений. / The exact product of two expansions.
fn prod_exp(a: &Exp, b: &Exp) -> Exp {
    let mut out = Exp::new();
    for &x in a.iter() {
        for &y in b.iter() {
            let (hi, lo) = two_product(x, y);
            if hi != 0.0 {
                out = grow(&out, hi);
            }
            if lo != 0.0 {
                out = grow(&out, lo);
            }
        }
    }
    out
}

/// Точное произведение трёх разложений. / The exact product of three expansions.
fn triple_exp(a: &Exp, b: &Exp, c: &Exp) -> Exp {
    prod_exp(&prod_exp(a, b), c)
}

/// Знак разложения: старшая ненулевая компонента.
/// The sign of an expansion: its highest non-zero component.
fn exp_sign(e: &Exp) -> Sign {
    for &x in e.iter().rev() {
        if x > 0.0 {
            return Sign::Pos;
        }
        if x < 0.0 {
            return Sign::Neg;
        }
    }
    Sign::Zero
}

/// Быстрая оценка orient2d и сумма модулей слагаемых.
/// The fast orient2d estimate and the sum of term magnitudes.
fn orient2d_fast(a: Vec2, b: Vec2, c: Vec2) -> (f64, f64) {
    let acx = a.x - c.x;
    let acy = a.y - c.y;
    let bcx = b.x - c.x;
    let bcy = b.y - c.y;
    let p1 = acx * bcy;
    let p2 = acy * bcx;
    (p1 - p2, p1.abs() + p2.abs())
}

/// Точное разложение orient2d. / The exact orient2d expansion.
fn orient2d_exact(a: Vec2, b: Vec2, c: Vec2) -> Exp {
    let acx = diff2(a.x, c.x);
    let acy = diff2(a.y, c.y);
    let bcx = diff2(b.x, c.x);
    let bcy = diff2(b.y, c.y);
    let t1 = prod_exp(&acx, &bcy);
    let t2 = prod_exp(&acy, &bcx);
    sum_exp(&t1, &neg_exp(&t2))
}

/// Ориентация треугольника: `det[[a−c], [b−c]]`, `> 0` — против часовой стрелки.
/// Triangle orientation: `det[[a−c], [b−c]]`, `> 0` means counterclockwise.
///
/// # Математика / Math
/// `MATH.md` §8: быстрая оценка с границей ошибки; при попадании в границу —
/// точное разложение, знак берётся из него.
/// `MATH.md` §8: a fast estimate with an error bound; inside the bound an exact
/// expansion is used and the sign is taken from it.
///
/// # Единицы / Units
/// Безразмерные внутренние; результат имеет размерность площади.
/// Dimensionless internally; the result has the dimension of area.
///
/// # Ошибки / Errors
/// Паник нет. Неконечные входы и переполнение произведений делают результат
/// неопределённым (ограничение метода Шьючука).
/// No panics. Non-finite inputs or overflowing products make the result
/// undefined (a limitation of Shewchuk's method).
pub fn orient2d(a: Vec2, b: Vec2, c: Vec2) -> f64 {
    let (det, detsum) = orient2d_fast(a, b, c);
    if det.abs() > ORIENT2D_FILTER * detsum {
        return det;
    }
    compensated_sum(&orient2d_exact(a, b, c))
}

/// Знак ориентации с гарантией точности на почти-коллинеарных точках.
/// The orientation sign, exact even for nearly collinear points.
///
/// # Математика / Math
/// `MATH.md` §8, §16: знак — часть подписи конфигурации, поэтому вне фильтра
/// используется точное разложение (two-sum / two-product с `fma`).
/// `MATH.md` §8, §16: the sign is part of the configuration signature, so outside
/// the filter an exact expansion is used (two-sum / two-product with `fma`).
///
/// # Сложность / Complexity
/// Быстрый путь — O(1) без аллокаций; точный — O(1) с inline-буфером.
/// The fast path is O(1) allocation-free; the exact one is O(1) with an inline buffer.
///
/// # Единицы / Units
/// Безразмерный знак. / A dimensionless sign.
pub fn orient2d_sign(a: Vec2, b: Vec2, c: Vec2) -> Sign {
    let (det, detsum) = orient2d_fast(a, b, c);
    if det.abs() > ORIENT2D_FILTER * detsum {
        return sign_of(det);
    }
    exp_sign(&orient2d_exact(a, b, c))
}

/// Ориентация тетраэдра: `(a−d)·((b−d)×(c−d))`.
/// Tetrahedron orientation: `(a−d)·((b−d)×(c−d))`.
///
/// # Математика / Math
/// `MATH.md` §8: аналог orient2d в 3D; вне фильтра — точное разложение.
/// `MATH.md` §8: the 3D analogue of orient2d; an exact expansion outside the filter.
///
/// # Единицы / Units
/// Безразмерные внутренние; результат имеет размерность объёма.
/// Dimensionless internally; the result has the dimension of volume.
///
/// # Ошибки / Errors
/// Паник нет; неконечные входы дают неопределённый результат.
/// No panics; non-finite inputs yield an undefined result.
pub fn orient3d(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> f64 {
    let adx = a.x - d.x;
    let ady = a.y - d.y;
    let adz = a.z - d.z;
    let bdx = b.x - d.x;
    let bdy = b.y - d.y;
    let bdz = b.z - d.z;
    let cdx = c.x - d.x;
    let cdy = c.y - d.y;
    let cdz = c.z - d.z;
    let cx = bdy * cdz - bdz * cdy;
    let cy = bdz * cdx - bdx * cdz;
    let cz = bdx * cdy - bdy * cdx;
    let det = adx * cx + ady * cy + adz * cz;
    let permanent = adx.abs() * (bdy * cdz).abs()
        + adx.abs() * (bdz * cdy).abs()
        + ady.abs() * (bdz * cdx).abs()
        + ady.abs() * (bdx * cdz).abs()
        + adz.abs() * (bdx * cdy).abs()
        + adz.abs() * (bdy * cdx).abs();
    if det.abs() > ORIENT3D_FILTER * permanent {
        return det;
    }
    let ex_adx = diff2(a.x, d.x);
    let ex_ady = diff2(a.y, d.y);
    let ex_adz = diff2(a.z, d.z);
    let ex_bdx = diff2(b.x, d.x);
    let ex_bdy = diff2(b.y, d.y);
    let ex_bdz = diff2(b.z, d.z);
    let ex_cdx = diff2(c.x, d.x);
    let ex_cdy = diff2(c.y, d.y);
    let ex_cdz = diff2(c.z, d.z);
    let ex_cx = sum_exp(
        &prod_exp(&ex_bdy, &ex_cdz),
        &neg_exp(&prod_exp(&ex_bdz, &ex_cdy)),
    );
    let ex_cy = sum_exp(
        &prod_exp(&ex_bdz, &ex_cdx),
        &neg_exp(&prod_exp(&ex_bdx, &ex_cdz)),
    );
    let ex_cz = sum_exp(
        &prod_exp(&ex_bdx, &ex_cdy),
        &neg_exp(&prod_exp(&ex_bdy, &ex_cdx)),
    );
    let t1 = prod_exp(&ex_adx, &ex_cx);
    let t2 = prod_exp(&ex_ady, &ex_cy);
    let t3 = prod_exp(&ex_adz, &ex_cz);
    compensated_sum(&sum_exp(&sum_exp(&t1, &t2), &t3))
}

/// Знак ориентации тетраэдра с гарантией точности на почти-компланарных точках.
/// The tetrahedron orientation sign, exact even for nearly coplanar points.
///
/// # Математика / Math
/// `MATH.md` §8: знак orient3d — часть подписи конфигурации; точный путь
/// совпадает с `orient3d` (точные разложения вне фильтра).
/// `MATH.md` §8: the orient3d sign is part of the configuration signature; the exact
/// path matches `orient3d` (exact expansions outside the filter).
///
/// # Единицы / Units
/// Безразмерный знак. / A dimensionless sign.
///
/// # Ошибки / Errors
/// Паник нет; неконечные входы дают `Sign::Zero` (как и у `orient2d_sign`).
/// No panics; non-finite inputs yield `Sign::Zero` (as in `orient2d_sign`).
pub fn orient3d_sign(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Sign {
    sign_of(orient3d(a, b, c, d))
}

/// Предикат «точка в окружности»: `> 0`, если `d` внутри окружности `a,b,c`,
/// заданной против часовой стрелки.
/// The in-circle predicate: `> 0` if `d` lies inside the circle through the
/// counterclockwise triple `a,b,c`.
///
/// # Математика / Math
/// `MATH.md` §8: определитель lifted-матрицы
/// `[[a−d, |a−d|²], [b−d, |b−d|²], [c−d, |c−d|²]]`; вне фильтра — точный путь.
/// `MATH.md` §8: the determinant of the lifted matrix above; the exact path is
/// used outside the filter.
///
/// # Единицы / Units
/// Безразмерные внутренние; результат имеет размерность длины⁴.
/// Dimensionless internally; the result has the dimension of length⁴.
///
/// # Сложность / Complexity
/// Быстрый путь — O(1); точный может выйти за inline-ёмкость (редкий случай).
/// The fast path is O(1); the exact one may exceed the inline capacity (rare).
///
/// # Ошибки / Errors
/// Паник нет; неконечные входы дают неопределённый результат.
/// No panics; non-finite inputs yield an undefined result.
pub fn incircle(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> f64 {
    let adx = a.x - d.x;
    let ady = a.y - d.y;
    let bdx = b.x - d.x;
    let bdy = b.y - d.y;
    let cdx = c.x - d.x;
    let cdy = c.y - d.y;
    let alift = adx * adx + ady * ady;
    let blift = bdx * bdx + bdy * bdy;
    let clift = cdx * cdx + cdy * cdy;
    let t1 = bdy * clift;
    let t2 = blift * cdy;
    let t3 = bdx * clift;
    let t4 = blift * cdx;
    let t5 = bdx * cdy;
    let t6 = bdy * cdx;
    let det = adx * (t1 - t2) - ady * (t3 - t4) + alift * (t5 - t6);
    let permanent = adx.abs() * (t1.abs() + t2.abs())
        + ady.abs() * (t3.abs() + t4.abs())
        + alift.abs() * (t5.abs() + t6.abs());
    if det.abs() > INCIRCLE_FILTER * permanent {
        return det;
    }
    let ex_adx = diff2(a.x, d.x);
    let ex_ady = diff2(a.y, d.y);
    let ex_bdx = diff2(b.x, d.x);
    let ex_bdy = diff2(b.y, d.y);
    let ex_cdx = diff2(c.x, d.x);
    let ex_cdy = diff2(c.y, d.y);
    let ex_alift = sum_exp(&prod_exp(&ex_adx, &ex_adx), &prod_exp(&ex_ady, &ex_ady));
    let ex_blift = sum_exp(&prod_exp(&ex_bdx, &ex_bdx), &prod_exp(&ex_bdy, &ex_bdy));
    let ex_clift = sum_exp(&prod_exp(&ex_cdx, &ex_cdx), &prod_exp(&ex_cdy, &ex_cdy));
    let p1 = triple_exp(&ex_adx, &ex_bdy, &ex_clift);
    let p2 = triple_exp(&ex_adx, &ex_blift, &ex_cdy);
    let p3 = triple_exp(&ex_ady, &ex_bdx, &ex_clift);
    let p4 = triple_exp(&ex_ady, &ex_blift, &ex_cdx);
    let p5 = triple_exp(&ex_alift, &ex_bdx, &ex_cdy);
    let p6 = triple_exp(&ex_alift, &ex_bdy, &ex_cdx);
    let s1 = sum_exp(&p1, &neg_exp(&p2));
    let s2 = sum_exp(&neg_exp(&p3), &p4);
    let s3 = sum_exp(&p5, &neg_exp(&p6));
    compensated_sum(&sum_exp(&sum_exp(&s1, &s2), &s3))
}

#[cfg(test)]
mod tests {
    use super::{incircle, orient2d, orient2d_sign, orient3d, Sign};
    use crate::vector::vec2::Vec2;
    use crate::vector::vec3::Vec3;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn p(x: f64, y: f64) -> Vec2 {
        Vec2 { x, y }
    }

    fn p3(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3 { x, y, z }
    }

    #[test]
    fn orient2d_sign_of_ccw_triangle_is_pos() {
        let s = orient2d_sign(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0));
        assert_eq!(s, Sign::Pos);
    }

    #[test]
    fn orient2d_sign_of_cw_triangle_is_neg() {
        let s = orient2d_sign(p(0.0, 0.0), p(0.0, 1.0), p(1.0, 0.0));
        assert_eq!(s, Sign::Neg);
    }

    #[test]
    fn orient2d_sign_of_collinear_points_is_zero() {
        let s = orient2d_sign(p(0.5, 0.5), p(12.0, 12.0), p(24.0, 24.0));
        assert_eq!(s, Sign::Zero);
    }

    #[test]
    fn orient2d_sign_nearly_collinear_above_line_is_pos() {
        // Возмущение на 1 ulp: быстрая оценка теряет знак, точный путь — нет.
        // A 1-ulp perturbation: the fast estimate loses the sign, the exact path does not.
        let up = f64::from_bits(24.0f64.to_bits() + 1);
        let s = orient2d_sign(p(0.5, 0.5), p(12.0, 12.0), p(24.0, up));
        assert_eq!(s, Sign::Pos);
    }

    #[test]
    fn orient2d_sign_nearly_collinear_below_line_is_neg() {
        let down = f64::from_bits(24.0f64.to_bits() - 1);
        let s = orient2d_sign(p(0.5, 0.5), p(12.0, 12.0), p(24.0, down));
        assert_eq!(s, Sign::Neg);
    }

    #[test]
    fn orient2d_value_matches_determinant_formula() {
        let v = orient2d(p(0.0, 0.0), p(2.0, 0.0), p(0.0, 3.0));
        assert!(close(v, 6.0));
    }

    #[test]
    fn orient2d_is_translation_invariant_in_sign() {
        let a = p(0.3, -1.2);
        let b = p(2.5, 0.7);
        let c = p(-1.0, 4.0);
        let t = p(1.0e6, -1.0e6);
        let s0 = orient2d_sign(a, b, c);
        let s1 = orient2d_sign(a + t, b + t, c + t);
        assert_eq!(s0, s1);
    }

    #[test]
    fn orient3d_of_unit_tetrahedron_matches_formula() {
        let v = orient3d(
            p3(0.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.0),
            p3(0.0, 1.0, 0.0),
            p3(0.0, 0.0, 1.0),
        );
        assert!(close(v, -1.0));
    }

    #[test]
    fn orient3d_of_coplanar_points_is_zero() {
        let v = orient3d(
            p3(0.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.0),
            p3(0.0, 1.0, 0.0),
            p3(1.0, 1.0, 0.0),
        );
        assert!(close(v, 0.0));
    }

    #[test]
    fn orient3d_changes_sign_when_point_crosses_plane() {
        let a = p3(0.0, 0.0, 0.0);
        let b = p3(1.0, 0.0, 0.0);
        let c = p3(0.0, 1.0, 0.0);
        let above = orient3d(a, b, c, p3(0.0, 0.0, 1.0));
        let below = orient3d(a, b, c, p3(0.0, 0.0, -1.0));
        assert!(above * below < 0.0);
    }

    #[test]
    fn incircle_of_center_is_positive() {
        let v = incircle(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), p(0.5, 0.5));
        assert!(v > 0.0);
        assert!(close(v, 0.5));
    }

    #[test]
    fn incircle_of_far_point_is_negative() {
        let v = incircle(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), p(2.0, 2.0));
        assert!(v < 0.0);
        assert!(close(v, -4.0));
    }

    #[test]
    fn incircle_of_cocircular_point_is_zero() {
        let v = incircle(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), p(1.0, 1.0));
        assert!(close(v, 0.0));
    }

    #[test]
    fn sign_variants_are_distinct() {
        let all = [Sign::Neg, Sign::Zero, Sign::Pos];
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate() {
                assert_eq!(a == b, i == j);
            }
        }
    }
}
