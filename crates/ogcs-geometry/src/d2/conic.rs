// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/conic.rs
// Назначение: парабола и гипербола — параметризации, кривизна, габариты.
// Purpose   : parabola and hyperbola — parameterizations, curvature, bounds.
//
// Математика: MATH.md §2 (Parabola: вершина 2, направление 1, фокус 1 → 4 DOF;
//             Hyperbola: cx, cy, a, b, θ → 5 DOF), §8 (нормализация углов)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use crate::queries::eval::CurveEval;
use core::any::Any;
use ogcs_core::EPS_GUARD;
use ogcs_math::{wrap_pi, Rot2, Vec2, Vec3};

/// Коэффициент стандартной формы параболы `v² = 4·f·u`.
/// Coefficient of the standard parabola form `v² = 4·f·u`.
const PARABOLA_DEN: f64 = 4.0;

/// Рабочее окно параметра для неограниченных коник.
/// Working parameter window for unbounded conics.
const UNBOUNDED_DOMAIN: f64 = 1.0;

/// Число пробных точек при построении габаритов рабочего окна.
/// Number of sample points used to bound the working window.
const WINDOW_SAMPLES: u32 = 3;

/// Вид коники. / The kind of conic.
///
/// # Математика / Math
/// `MATH.md` §2: парабола — 4 параметра, гипербола — 5.
/// `MATH.md` §2: the parabola has 4 parameters, the hyperbola 5.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: an enumeration.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum ConicKind {
    /// Парабола: вершина, направление, фокусное расстояние.
    /// Parabola: vertex, direction, focal distance.
    #[default]
    Parabola,
    /// Гипербола: центр, полуоси, угол.
    /// Hyperbola: centre, semi-axes, angle.
    Hyperbola,
}

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Коника: парабола или гипербола.
/// A conic: parabola or hyperbola.
///
/// # Математика / Math
/// `MATH.md` §2: `Parabola | вершина 2, направление 1, фокус 1 | 4 DOF`;
/// `Hyperbola | cx, cy, a, b, θ | 5 DOF`. Внутренних невязок нет.
/// `MATH.md` §2: the parameter and DOF counts above; no internal residuals.
///
/// # Параметризация / Parameterization
/// Парабола: `P(t) = v + Rot(φ)·(t²/(4f), t)`; гипербола (правая ветвь):
/// `P(t) = c + Rot(θ)·(a·cosh t, b·sinh t)`.
/// Parabola: `P(t) = v + Rot(φ)·(t²/(4f), t)`; hyperbola (right branch):
/// `P(t) = c + Rot(θ)·(a·cosh t, b·sinh t)`.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины; углы в радианах.
/// Dimensionless internal length units; angles in radians.
///
/// # Вырождения / Degeneracies
/// `|f| ≤ EPS_GUARD` у параболы: осевая координата обнуляется, кривизна `0`.
/// Знак `f` задаёт направление открытия и сохраняется при нормализации.
/// For `|f| ≤ EPS_GUARD` the axial coordinate vanishes and the curvature is `0`.
/// The sign of `f` encodes the opening direction and survives normalization.
///
/// # Ветви / Branches
/// Гипербола представлена правой ветвью; левая получается отражением, выбор
/// ветви — за `ogcs-branch` (`MATH.md` §16).
/// The hyperbola is represented by its right branch; the left one is its mirror
/// image and branch selection belongs to `ogcs-branch` (`MATH.md` §16).
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Conic2 {
    /// Вид коники. / The conic kind.
    pub kind: ConicKind,
}

impl Conic2 {
    /// Индекс первой координаты опорной точки. / Index of the anchor's first coordinate.
    const P0: usize = 0;
    /// Индекс второй координаты опорной точки. / Index of the anchor's second coordinate.
    const P1: usize = 1;
    /// Индекс угла (направление параболы или ориентация гиперболы).
    /// Index of the angle (parabola direction or hyperbola orientation).
    const ANGLE: usize = 2;
    /// Индекс фокусного расстояния параболы. / Index of the parabola focal distance.
    const FOCUS: usize = 3;
    /// Индекс `b` гиперболы. / Index of the hyperbola `b`.
    const HB: usize = 3;
    /// Индекс `θ` гиперболы. / Index of the hyperbola `θ`.
    const HTHETA: usize = 4;

    /// Опорная точка: вершина параболы или центр гиперболы.
    /// The anchor: the parabola vertex or the hyperbola centre.
    fn anchor(p: &[f64]) -> Vec2 {
        Vec2 {
            x: at(p, Self::P0),
            y: at(p, Self::P1),
        }
    }

    /// Угол ориентации локального базиса. / The local-basis orientation angle.
    fn angle(p: &[f64], kind: ConicKind) -> f64 {
        match kind {
            ConicKind::Parabola => at(p, Self::ANGLE),
            ConicKind::Hyperbola => at(p, Self::HTHETA),
        }
    }

    /// Точка, первая и вторая производные по параметру.
    /// The point, first and second derivatives by the parameter.
    fn jet(&self, p: &[f64], t: f64) -> (Vec2, Vec2, Vec2) {
        let rot = Rot2::from_angle(Self::angle(p, self.kind));
        let anchor = Self::anchor(p);
        match self.kind {
            ConicKind::Parabola => {
                let f = at(p, Self::FOCUS);
                if !(f.abs() > EPS_GUARD) {
                    let point = anchor + rot.apply(Vec2 { x: 0.0, y: t });
                    let d1 = rot.apply(Vec2 { x: 0.0, y: 1.0 });
                    return (point, d1, Vec2::default());
                }
                let u = t * t / (PARABOLA_DEN * f);
                let du = t / (2.0 * f);
                let ddu = 1.0 / (2.0 * f);
                let point = anchor + rot.apply(Vec2 { x: u, y: t });
                let d1 = rot.apply(Vec2 { x: du, y: 1.0 });
                let d2 = rot.apply(Vec2 { x: ddu, y: 0.0 });
                (point, d1, d2)
            }
            ConicKind::Hyperbola => {
                let a = at(p, Self::ANGLE);
                let b = at(p, Self::HB);
                let (sh, ch) = (t.sinh(), t.cosh());
                let point = anchor
                    + rot.apply(Vec2 {
                        x: a * ch,
                        y: b * sh,
                    });
                let d1 = rot.apply(Vec2 {
                    x: a * sh,
                    y: b * ch,
                });
                let d2 = rot.apply(Vec2 {
                    x: a * ch,
                    y: b * sh,
                });
                (point, d1, d2)
            }
        }
    }
}

impl Entity for Conic2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Conic2
    }

    fn param_count(&self) -> usize {
        match self.kind {
            ConicKind::Parabola => 4,
            ConicKind::Hyperbola => 5,
        }
    }

    fn dof(&self) -> usize {
        self.param_count()
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Углы нормализуются; полуоси гиперболы неотрицательны.
    /// Angles are normalized; the hyperbola semi-axes are non-negative.
    ///
    /// # Математика / Math
    /// `MATH.md` §8: `wrap_pi`. Знак фокусного расстояния параболы сохраняется —
    /// это направление открытия, а не калибровочная свобода.
    /// `MATH.md` §8: `wrap_pi`. The sign of the parabola focal distance is kept:
    /// it is the opening direction, not a gauge freedom.
    fn normalize(&self, p: &mut [f64]) {
        match self.kind {
            ConicKind::Parabola => {
                if let Some(slot) = p.get_mut(Self::ANGLE) {
                    *slot = wrap_pi(*slot);
                }
            }
            ConicKind::Hyperbola => {
                if let Some(slot) = p.get_mut(Self::ANGLE) {
                    *slot = slot.abs();
                }
                if let Some(slot) = p.get_mut(Self::HB) {
                    *slot = slot.abs();
                }
                if let Some(slot) = p.get_mut(Self::HTHETA) {
                    *slot = wrap_pi(*slot);
                }
            }
        }
    }

    /// Габариты рабочего окна: неограниченная коника обрезается параметром.
    /// Bounds of the working window: an unbounded conic is clipped by parameter.
    fn bbox(&self, p: &[f64]) -> BBox {
        let (lo, hi) = self.domain(p);
        let mut out = BBox::default();
        for k in 0..WINDOW_SAMPLES {
            let frac = f64::from(k) / f64::from(WINDOW_SAMPLES - 1);
            let t = lo + (hi - lo) * frac;
            let v = self.jet(p, t).0;
            let c = Vec3 {
                x: v.x,
                y: v.y,
                z: 0.0,
            };
            out.union(&BBox { min: c, max: c });
        }
        out
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

impl CurveEval for Conic2 {
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        self.jet(p, t).0
    }

    /// Единичная касательная; при вырождении — `+X`.
    /// The unit tangent; `+X` on degeneracy.
    fn tangent(&self, p: &[f64], t: f64) -> Vec2 {
        let (_, d1, _) = self.jet(p, t);
        match d1.normalized() {
            Some(u) => u,
            None => Vec2 { x: 1.0, y: 0.0 },
        }
    }

    /// Нормаль `perp(T̂)`. / The normal `perp(T̂)`.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна `κ = |cross(P′, P″)| / |P′|³`.
    /// Curvature `κ = |cross(P′, P″)| / |P′|³`.
    fn curvature(&self, p: &[f64], t: f64) -> f64 {
        let (_, d1, d2) = self.jet(p, t);
        let n = d1.norm();
        if !(n > EPS_GUARD) {
            return 0.0;
        }
        d1.cross(d2).abs() / (n * n * n)
    }

    /// Рабочее окно `[−1, 1]`: коники неограничены, обрезка — за верхним уровнем.
    /// The working window `[−1, 1]`: conics are unbounded, clipping belongs upstairs.
    fn domain(&self, _p: &[f64]) -> (f64, f64) {
        (-UNBOUNDED_DOMAIN, UNBOUNDED_DOMAIN)
    }
}

#[cfg(test)]
mod tests {
    use super::{Conic2, ConicKind};
    use crate::entity::{Entity, EntityKind};
    use crate::queries::eval::CurveEval;
    use core::f64::consts::{FRAC_PI_2, PI};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn parabola() -> Conic2 {
        Conic2 {
            kind: ConicKind::Parabola,
        }
    }

    fn hyperbola() -> Conic2 {
        Conic2 {
            kind: ConicKind::Hyperbola,
        }
    }

    #[test]
    fn conic2_param_count_and_dof_match_math_table() {
        assert_eq!(parabola().param_count(), 4);
        assert_eq!(parabola().dof(), 4);
        assert_eq!(hyperbola().param_count(), 5);
        assert_eq!(hyperbola().dof(), 5);
        assert_eq!(parabola().kind(), EntityKind::Conic2);
    }

    #[test]
    fn conic2_parabola_at_zero_is_vertex() {
        let p = [1.0, 2.0, 0.0, 2.0];
        let v = parabola().point(&p, 0.0);
        assert!(close(v.x, 1.0));
        assert!(close(v.y, 2.0));
    }

    #[test]
    fn conic2_parabola_point_satisfies_implicit_form() {
        // v² = 4 f u при вершине в нуле и φ = 0.
        // v² = 4 f u with the vertex at the origin and φ = 0.
        let p = [0.0, 0.0, 0.0, 2.0];
        let v = parabola().point(&p, 3.0);
        assert!(close(v.y * v.y, 4.0 * 2.0 * v.x));
    }

    #[test]
    fn conic2_parabola_curvature_at_vertex_matches_formula() {
        // κ(0) = 1 / (2|f|)
        let p = [0.0, 0.0, 0.0, 2.0];
        assert!(close(parabola().curvature(&p, 0.0), 0.25));
    }

    #[test]
    fn conic2_parabola_zero_focus_stays_finite() {
        let p = [0.0, 0.0, 0.0, 0.0];
        let v = parabola().point(&p, 1.0);
        assert!(v.x.is_finite());
        assert!(v.y.is_finite());
        assert!(close(parabola().curvature(&p, 0.0), 0.0));
    }

    #[test]
    fn conic2_parabola_negative_focus_opens_backwards() {
        let p = [0.0, 0.0, 0.0, -2.0];
        let v = parabola().point(&p, 2.0);
        assert!(v.x < 0.0);
    }

    #[test]
    fn conic2_hyperbola_at_zero_is_transverse_axis_end() {
        let p = [1.0, 2.0, 3.0, 2.0, 0.0];
        let v = hyperbola().point(&p, 0.0);
        assert!(close(v.x, 4.0));
        assert!(close(v.y, 2.0));
    }

    #[test]
    fn conic2_hyperbola_point_satisfies_implicit_form() {
        // (u/a)² − (v/b)² = 1
        let p = [0.0, 0.0, 3.0, 2.0, 0.0];
        let v = hyperbola().point(&p, 0.7);
        let lhs = (v.x / 3.0) * (v.x / 3.0) - (v.y / 2.0) * (v.y / 2.0);
        assert!(close(lhs, 1.0));
    }

    #[test]
    fn conic2_hyperbola_curvature_at_vertex_matches_formula() {
        // κ(0) = a / b² = 3 / 4
        let p = [0.0, 0.0, 3.0, 2.0, 0.0];
        assert!(close(hyperbola().curvature(&p, 0.0), 0.75));
    }

    #[test]
    fn conic2_has_no_internal_residuals() {
        let mut r = [8.0; 1];
        assert_eq!(parabola().internal_residuals(&[0.0; 4], &mut r), 0);
        assert_eq!(hyperbola().internal_residuals(&[0.0; 5], &mut r), 0);
        assert!(close(r[0], 8.0));
    }

    #[test]
    fn conic2_normalize_wraps_parabola_direction() {
        let mut p = [0.0, 0.0, 3.0 * PI, 2.0];
        parabola().normalize(&mut p);
        assert!(close(p[2], PI));
        assert!(close(p[3], 2.0));
    }

    #[test]
    fn conic2_normalize_makes_hyperbola_axes_non_negative() {
        let mut p = [0.0, 0.0, -3.0, -2.0, FRAC_PI_2];
        hyperbola().normalize(&mut p);
        assert!(close(p[2], 3.0));
        assert!(close(p[3], 2.0));
    }

    #[test]
    fn conic2_normalize_is_idempotent() {
        let mut p = [1.0, 2.0, -3.0, -2.0, 5.0];
        hyperbola().normalize(&mut p);
        let once = p;
        hyperbola().normalize(&mut p);
        assert_eq!(p, once);

        let mut q = [1.0, 2.0, 5.0, -2.0];
        parabola().normalize(&mut q);
        let once_q = q;
        parabola().normalize(&mut q);
        assert_eq!(q, once_q);
    }

    #[test]
    fn conic2_bbox_covers_window_samples() {
        let c = hyperbola();
        let p = [0.0, 0.0, 3.0, 2.0, 0.0];
        let b = c.bbox(&p);
        for t in [-1.0, -0.5, 0.0, 0.5, 1.0] {
            let v = c.point(&p, t);
            assert!(v.x >= b.min.x - 1.0e-9 && v.x <= b.max.x + 1.0e-9);
            assert!(v.y >= b.min.y - 1.0e-9 && v.y <= b.max.y + 1.0e-9);
        }
    }

    #[test]
    fn conic2_tangent_and_normal_are_orthonormal() {
        let c = parabola();
        let p = [0.0, 0.0, 0.4, 2.0];
        let t = c.tangent(&p, 0.5);
        let n = c.normal(&p, 0.5);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn conic2_domain_is_working_window() {
        assert_eq!(parabola().domain(&[0.0; 4]), (-1.0, 1.0));
        assert_eq!(hyperbola().domain(&[0.0; 5]), (-1.0, 1.0));
    }

    #[test]
    fn conic2_kind_default_is_parabola() {
        assert_eq!(Conic2::default().kind, ConicKind::Parabola);
    }

    #[test]
    fn conic2_as_any_downcasts() {
        let c = hyperbola();
        let e: &dyn Entity = &c;
        assert!(e.as_any().downcast_ref::<Conic2>().is_some());
    }
}
