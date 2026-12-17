// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/queries/orientation.rs
// Назначение: сторона прямой и направление обхода полигона — точные предикаты.
// Purpose   : the side of a line and polygon winding — exact predicates.
//
// Математика: MATH.md §16 (подпись конфигурации: знак точного предиката
//             ориентации, обход), §8 (адаптивные предикаты, суммирование)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use ogcs_math::{orient2d_sign, NeumaierSum, Sign, Vec2};

#[cfg(test)]
use ogcs_math::compensated_sum;

/// Сторона направленной прямой `a → b`, на которой лежит точка `p`.
/// The side of the directed line `a → b` on which the point `p` lies.
///
/// # Математика / Math
/// `MATH.md` §16: знак точного предиката `orient2d(a, b, p)`; `Pos` — слева от
/// направления, `Neg` — справа, `Zero` — на прямой (вырождение фиксирует
/// вызывающий).
/// `MATH.md` §16: the sign of the exact predicate `orient2d(a, b, p)`; `Pos` is
/// to the left of the direction, `Neg` to the right, `Zero` on the line (the
/// caller records the degeneracy).
///
/// # Единицы / Units
/// Безразмерные внутренние координаты. / Dimensionless internal coordinates.
///
/// # Сложность / Complexity
/// O(1), без аллокаций (точный путь — редко). / O(1), allocation-free (the exact
/// path is rare).
///
/// # Ошибки / Errors
/// Паник нет; неконечные входы дают детерминированный `Sign::Zero` точного пути.
/// No panics; non-finite inputs deterministically yield `Sign::Zero` of the exact path.
pub fn side_of_line(p: Vec2, a: Vec2, b: Vec2) -> Sign {
    orient2d_sign(a, b, p)
}

/// Направление обхода замкнутого полигона по знаку удвоенной площади.
/// The winding direction of a closed polygon by the sign of twice its area.
///
/// # Математика / Math
/// `MATH.md` §16: обход — часть подписи конфигурации; используется шнуровая
/// сумма `Σ cross(pᵢ, pᵢ₊₁)` с компенсацией (Неймайер). `Pos` — против часовой
/// стрелки, `Neg` — по часовой, `Zero` — вырожденный контур.
/// `MATH.md` §16: winding is part of the configuration signature; the shoelace
/// sum `Σ cross(pᵢ, pᵢ₊₁)` is used with Neumaier compensation. `Pos` is
/// counterclockwise, `Neg` clockwise, `Zero` a degenerate contour.
///
/// # Единицы / Units
/// Безразмерные внутренние координаты. / Dimensionless internal coordinates.
///
/// # Сложность / Complexity
/// O(n), без аллокаций; контур замыкается автоматически.
/// O(n), allocation-free; the contour is closed automatically.
///
/// # Вырождения / Degeneracies
/// Меньше трёх точек → `Sign::Zero`. / Fewer than three points yield `Sign::Zero`.
pub fn winding(pts: &[Vec2]) -> Sign {
    if pts.len() < 3 {
        return Sign::Zero;
    }
    let n = pts.len();
    let mut acc = NeumaierSum::new();
    for i in 0..n {
        let a = pts.get(i).copied().unwrap_or_default();
        let b = pts
            .get((i.saturating_add(1)) % n)
            .copied()
            .unwrap_or_default();
        acc.add(a.cross(b));
    }
    let s = acc.total();
    if s > 0.0 {
        Sign::Pos
    } else if s < 0.0 {
        Sign::Neg
    } else {
        Sign::Zero
    }
}

/// Вспомогательная компенсированная сумма шнуровых членов (используется в тестах).
/// Helper compensated sum of the shoelace terms (used in tests).
#[cfg(test)]
fn shoelace(pts: &[Vec2]) -> f64 {
    let mut terms = Vec::with_capacity(pts.len());
    let n = pts.len();
    for i in 0..n {
        let a = pts.get(i).copied().unwrap_or_default();
        let b = pts
            .get((i.saturating_add(1)) % n)
            .copied()
            .unwrap_or_default();
        terms.push(a.cross(b));
    }
    compensated_sum(&terms)
}

#[cfg(test)]
mod tests {
    use super::{side_of_line, winding};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::{Sign, Vec2};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn p(x: f64, y: f64) -> Vec2 {
        Vec2 { x, y }
    }

    #[test]
    fn side_of_line_left_is_positive() {
        assert_eq!(
            side_of_line(p(0.0, 1.0), p(0.0, 0.0), p(1.0, 0.0)),
            Sign::Pos
        );
    }

    #[test]
    fn side_of_line_right_is_negative() {
        assert_eq!(
            side_of_line(p(0.0, -1.0), p(0.0, 0.0), p(1.0, 0.0)),
            Sign::Neg
        );
    }

    #[test]
    fn side_of_line_on_line_is_zero() {
        assert_eq!(
            side_of_line(p(0.5, 0.0), p(0.0, 0.0), p(1.0, 0.0)),
            Sign::Zero
        );
    }

    #[test]
    fn side_of_line_nearly_collinear_uses_exact_predicate() {
        // Возмущение на 1 ulp: быстрый фильтр теряет знак, точный путь — нет.
        // A 1-ulp perturbation: the fast filter loses the sign, the exact path does not.
        let up = f64::from_bits(24.0f64.to_bits() + 1);
        let s = side_of_line(p(24.0, up), p(0.5, 0.5), p(12.0, 12.0));
        assert_eq!(s, Sign::Pos);
        let down = f64::from_bits(24.0f64.to_bits() - 1);
        let s2 = side_of_line(p(24.0, down), p(0.5, 0.5), p(12.0, 12.0));
        assert_eq!(s2, Sign::Neg);
    }

    #[test]
    fn winding_of_ccw_square_is_positive() {
        let pts = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
        assert_eq!(winding(&pts), Sign::Pos);
    }

    #[test]
    fn winding_of_cw_square_is_negative() {
        let pts = [p(0.0, 0.0), p(0.0, 1.0), p(1.0, 1.0), p(1.0, 0.0)];
        assert_eq!(winding(&pts), Sign::Neg);
    }

    #[test]
    fn winding_of_collinear_contour_is_zero() {
        let pts = [p(0.0, 0.0), p(1.0, 1.0), p(2.0, 2.0)];
        assert_eq!(winding(&pts), Sign::Zero);
    }

    #[test]
    fn winding_of_fewer_than_three_points_is_zero() {
        assert_eq!(winding(&[]), Sign::Zero);
        assert_eq!(winding(&[p(0.0, 0.0)]), Sign::Zero);
        assert_eq!(winding(&[p(0.0, 0.0), p(1.0, 1.0)]), Sign::Zero);
    }

    #[test]
    fn winding_sign_matches_shoelace_sign() {
        let pts = [p(0.0, 0.0), p(2.0, 0.0), p(2.0, 1.0), p(0.0, 1.0)];
        let area2 = super::shoelace(&pts);
        assert!(close(area2, 4.0));
        assert_eq!(winding(&pts), Sign::Pos);
    }

    #[test]
    fn winding_is_translation_invariant() {
        let pts = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
        let t = p(1.0e6, -1.0e6);
        let moved: Vec<Vec2> = pts.iter().map(|v| *v + t).collect();
        assert_eq!(winding(&pts), winding(&moved));
    }

    #[test]
    fn winding_reverses_on_reversal() {
        let pts = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
        let mut rev = pts.to_vec();
        rev.reverse();
        let w0 = winding(&pts);
        let w1 = winding(&rev);
        assert_ne!(w0, w1);
        assert_ne!(w0, Sign::Zero);
    }
}
