// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/line.rs
// Назначение: прямая, луч и отрезок через две точки; направление и вычисление.
// Purpose   : line, ray and segment through two points; direction and evaluation.
//
// Математика: MATH.md §0 (û = d/|d|), §2 (Line: 4 параметра, калибровочные свободы),
//             §4 (вырождение |b−a| → 0), §8 (atan2)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use crate::queries::eval::CurveEval;
use core::any::Any;
use ogcs_math::{Vec2, Vec3};

/// Вид прямолинейной сущности. / The kind of a straight entity.
///
/// # Математика / Math
/// `MATH.md` §2: бесконечная прямая имеет 2 геометрических и 2 калибровочных
/// свободы; калибровка гасится весами, а не уравнениями (D-014).
/// `MATH.md` §2: an infinite line has 2 geometric and 2 gauge freedoms; the gauge
/// is damped by weights, not by equations (D-014).
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: an enumeration.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum LineKind {
    /// Бесконечная прямая. / An infinite line.
    Infinite,
    /// Луч из `a` через `b`. / A ray from `a` through `b`.
    Ray,
    /// Отрезок `a`–`b`. / The segment `a`–`b`.
    #[default]
    Segment,
}

/// Рабочее окно параметра для неограниченных видов.
/// Working parameter window for unbounded kinds.
const UNBOUNDED_DOMAIN: f64 = 1.0;

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Единичное направление с запасным вариантом при вырождении.
/// Unit direction with a fallback on degeneracy.
fn unit_or_x(d: Vec2) -> Vec2 {
    match d.normalized() {
        Some(u) => u,
        None => Vec2 { x: 1.0, y: 0.0 },
    }
}

/// Прямая через две точки: параметры `ax, ay, bx, by`.
/// A line through two points: parameters `ax, ay, bx, by`.
///
/// # Математика / Math
/// `MATH.md` §0: `d = b − a`, `û = d/|d|`; `MATH.md` §2: 4 параметра, DOF 4
/// (калибровочные свободы не подавляются уравнениями, D-014).
/// `MATH.md` §0: `d = b − a`, `û = d/|d|`; `MATH.md` §2: 4 parameters, DOF 4
/// (gauge freedoms are not suppressed by equations, D-014).
///
/// # Параметризация / Parameterization
/// `eval(t) = a + t·(b − a)`; отрезок — `t ∈ [0, 1]`.
/// `eval(t) = a + t·(b − a)`; the segment uses `t ∈ [0, 1]`.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины. / Dimensionless internal length units.
///
/// # Вырождения / Degeneracies
/// `|b − a| ≤ EPS_GUARD`: направление берётся как `+X` (детерминированный откат);
/// верхний уровень обязан зафиксировать вырождение (`MATH.md` §4).
/// `|b − a| ≤ EPS_GUARD`: the direction falls back to `+X` (a deterministic
/// fallback); the upper level must record the degeneracy (`MATH.md` §4).
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Line2 {
    /// Вид прямой. / The line kind.
    pub kind: LineKind,
}

impl Line2 {
    /// Индекс `ax`. / Index of `ax`.
    const AX: usize = 0;
    /// Индекс `ay`. / Index of `ay`.
    const AY: usize = 1;
    /// Индекс `bx`. / Index of `bx`.
    const BX: usize = 2;
    /// Индекс `by`. / Index of `by`.
    const BY: usize = 3;

    /// Начальная точка `a`. / The start point `a`.
    fn a(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::AX),
            y: at(p, Self::AY),
        }
    }

    /// Конечная точка `b`. / The end point `b`.
    fn b(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::BX),
            y: at(p, Self::BY),
        }
    }

    /// Единичное направление `û = (b − a)/|b − a|`.
    /// Unit direction `û = (b − a)/|b − a|`.
    ///
    /// # Математика / Math
    /// `MATH.md` §0, §4: при `|b − a| → 0` направление не определено;
    /// возвращается детерминированный откат `+X`.
    /// `MATH.md` §0, §4: as `|b − a| → 0` the direction is undefined; the
    /// deterministic `+X` fallback is returned.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn dir(p: &[f64]) -> Vec2 {
        unit_or_x(Self::b(p) - Self::a(p))
    }

    /// Точка при параметре `t`: `a + t·(b − a)`.
    /// The point at parameter `t`: `a + t·(b − a)`.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    #[inline]
    pub fn eval(p: &[f64], t: f64) -> Vec2 {
        let a = Self::a(p);
        a + (Self::b(p) - a) * t
    }
}

impl Entity for Line2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Line
    }

    fn param_count(&self) -> usize {
        4
    }

    /// DOF 4 для всех видов: калибровка гасится весами (D-014).
    /// DOF 4 for every kind: the gauge is damped by weights (D-014).
    fn dof(&self) -> usize {
        4
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Прямая не требует ренормализации параметров.
    /// A line needs no parameter renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Габариты определяющей хорды `a`–`b`.
    /// Bounds of the defining chord `a`–`b`.
    ///
    /// Для неограниченных видов возвращается габарит хорды: бесконечный бокс
    /// сделал бы `model_scale` вырожденным; обрезку выполняет верхний уровень.
    /// For unbounded kinds the chord box is returned: an infinite box would make
    /// `model_scale` degenerate; clipping belongs to the upper level.
    fn bbox(&self, p: &[f64]) -> BBox {
        let a = Self::a(p);
        let b = Self::b(p);
        BBox {
            min: Vec3 {
                x: a.x.min(b.x),
                y: a.y.min(b.y),
                z: 0.0,
            },
            max: Vec3 {
                x: a.x.max(b.x),
                y: a.y.max(b.y),
                z: 0.0,
            },
        }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

impl CurveEval for Line2 {
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        Self::eval(p, t)
    }

    /// Единичная касательная `û`. / The unit tangent `û`.
    fn tangent(&self, p: &[f64], _t: f64) -> Vec2 {
        Self::dir(p)
    }

    /// Нормаль `perp(û)` (слева от направления).
    /// The normal `perp(û)` (to the left of the direction).
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна прямой равна нулю. / The curvature of a line is zero.
    fn curvature(&self, _p: &[f64], _t: f64) -> f64 {
        0.0
    }

    /// Область параметра: отрезок и луч — `[0, 1]`, прямая — `[−1, 1]`.
    /// Parameter domain: segment and ray use `[0, 1]`, the line uses `[−1, 1]`.
    ///
    /// Неограниченные виды представлены рабочим окном; расширение и обрезка —
    /// обязанность верхнего уровня.
    /// Unbounded kinds are represented by a working window; extending and
    /// clipping belong to the upper level.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        match self.kind {
            LineKind::Infinite => (-UNBOUNDED_DOMAIN, UNBOUNDED_DOMAIN),
            LineKind::Ray | LineKind::Segment => (0.0, UNBOUNDED_DOMAIN),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Line2, LineKind};
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::Vec2;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn segment() -> Line2 {
        Line2 {
            kind: LineKind::Segment,
        }
    }

    #[test]
    fn line2_dir_is_unit_vector() {
        let p = [0.0, 0.0, 3.0, 4.0];
        let u = Line2::dir(&p);
        assert!(close(u.norm(), 1.0));
        assert!(close(u.x, 0.6));
        assert!(close(u.y, 0.8));
    }

    #[test]
    fn line2_dir_of_degenerate_line_falls_back_to_x() {
        let p = [1.0, 1.0, 1.0, 1.0];
        let u = Line2::dir(&p);
        assert!(close(u.x, 1.0));
        assert!(close(u.y, 0.0));
    }

    #[test]
    fn line2_eval_matches_endpoints() {
        let p = [1.0, 2.0, 5.0, 6.0];
        let a = Line2::eval(&p, 0.0);
        let b = Line2::eval(&p, 1.0);
        assert!(close(a.x, 1.0));
        assert!(close(a.y, 2.0));
        assert!(close(b.x, 5.0));
        assert!(close(b.y, 6.0));
    }

    #[test]
    fn line2_eval_midpoint_is_average() {
        let p = [0.0, 0.0, 4.0, 2.0];
        let m = Line2::eval(&p, 0.5);
        assert!(close(m.x, 2.0));
        assert!(close(m.y, 1.0));
    }

    #[test]
    fn line2_param_count_and_dof_match_math_table() {
        for kind in [LineKind::Infinite, LineKind::Ray, LineKind::Segment] {
            let l = Line2 { kind };
            assert_eq!(l.param_count(), 4);
            assert_eq!(l.dof(), 4);
            assert_eq!(l.kind(), EntityKind::Line);
        }
    }

    #[test]
    fn line2_has_no_internal_residuals() {
        let mut r = [5.0; 1];
        assert_eq!(segment().internal_residuals(&[0.0; 4], &mut r), 0);
        assert!(close(r[0], 5.0));
    }

    #[test]
    fn line2_normalize_is_idempotent() {
        let mut p = [0.0, 0.0, 1.0, 1.0];
        segment().normalize(&mut p);
        let once = p;
        segment().normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn line2_bbox_covers_both_endpoints() {
        let b = segment().bbox(&[3.0, -1.0, -2.0, 4.0]);
        assert!(close(b.min.x, -2.0));
        assert!(close(b.max.x, 3.0));
        assert!(close(b.min.y, -1.0));
        assert!(close(b.max.y, 4.0));
    }

    #[test]
    fn line2_tangent_and_normal_are_orthonormal() {
        let p = [0.0, 0.0, 3.0, 4.0];
        let l = segment();
        let t = l.tangent(&p, 0.5);
        let n = l.normal(&p, 0.5);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn line2_curvature_is_zero() {
        assert!(close(segment().curvature(&[0.0, 0.0, 1.0, 1.0], 0.3), 0.0));
    }

    #[test]
    fn line2_domain_depends_on_kind() {
        let p = [0.0; 4];
        assert_eq!(segment().domain(&p), (0.0, 1.0));
        assert_eq!(
            Line2 {
                kind: LineKind::Ray
            }
            .domain(&p),
            (0.0, 1.0)
        );
        assert_eq!(
            Line2 {
                kind: LineKind::Infinite
            }
            .domain(&p),
            (-1.0, 1.0)
        );
    }

    #[test]
    fn line2_curve_point_matches_inherent_eval() {
        let p = [1.0, 1.0, 3.0, 5.0];
        let a = CurveEval::point(&segment(), &p, 0.25);
        let b = Line2::eval(&p, 0.25);
        assert_eq!(a, b);
    }

    #[test]
    fn line2_kind_default_is_segment() {
        assert_eq!(Line2::default().kind, LineKind::Segment);
    }

    #[test]
    fn line2_eval_of_short_slice_uses_zeros() {
        // a = (1, 0), b = (0, 0): недостающие параметры читаются как нули.
        // a = (1, 0), b = (0, 0): missing parameters read as zeros.
        assert_eq!(Line2::eval(&[1.0], 0.0), Vec2 { x: 1.0, y: 0.0 });
        assert_eq!(Line2::eval(&[1.0], 1.0), Vec2 { x: 0.0, y: 0.0 });
    }
}
