// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d2/nurbs.rs
// Назначение: NURBS-кривая — рациональный B-сплайн с весами.
// Purpose   : a NURBS curve — a rational B-spline with weights.
//
// Математика: MATH.md §2 (NURBS: 2·#ctrl + #w параметров и DOF), §15 (точное
//             представление окружностей рациональными сплайнами), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::d2::bspline::{bspline_ctrl_point, BSpline2};
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_core::ParamId;
use ogcs_math::Vec3;

#[cfg(feature = "nurbs")]
use crate::d2::bspline::{at, deboor, diff_spline};
#[cfg(feature = "nurbs")]
use ogcs_core::EPS_GUARD;
#[cfg(feature = "nurbs")]
use ogcs_math::Vec2;

#[cfg(feature = "nurbs")]
use crate::d2::bspline::Pts;
#[cfg(feature = "nurbs")]
use crate::queries::eval::CurveEval;
#[cfg(feature = "nurbs")]
use ogcs_core::SmallVec;

/// NURBS-кривая: базовый B-сплайн плюс веса контрольных точек.
/// A NURBS curve: a base B-spline plus control-point weights.
///
/// # Математика / Math
/// `MATH.md` §2: `NURBS | + веса | 2·#ctrl + #w`. Кривая — проекция
/// однородного B-сплайна `(w·x, w·y, w)`; производные — по правилу частного.
/// `MATH.md` §2: `NURBS | + weights | 2·#ctrl + #w`. The curve is the projection
/// of the homogeneous B-spline `(w·x, w·y, w)`; derivatives use the quotient rule.
///
/// # Раскладка параметров / Parameter layout
/// Собственный блок: сначала `2·#ctrl` координат контрольных точек, затем `#w`
/// весов. Отсутствующий вес трактуется как `1` (обычный B-сплайн).
/// Own block: first `2·#ctrl` control-point coordinates, then `#w` weights.
/// A missing weight is treated as `1` (an ordinary B-spline).
///
/// # Единицы / Units
/// Безразмерные внутренние величины; веса безразмерные.
/// Dimensionless internal quantities; the weights are dimensionless.
///
/// # Вырождения / Degeneracies
/// `|w(t)| ≤ EPS_GUARD`: точка и производные берутся из невзвешенного сплайна.
/// `|w(t)| ≤ EPS_GUARD`: the point and derivatives fall back to the unweighted spline.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Nurbs2 {
    /// Базовый B-сплайн (степень, контрольные точки, узлы).
    /// The base B-spline (degree, control points, knots).
    pub base: BSpline2,
    /// Ссылки на параметры-веса (метаданные верхнего уровня).
    /// References to the weight parameters (upper-level metadata).
    pub weights: Vec<ParamId>,
}

impl Nurbs2 {
    /// Число контрольных точек базового сплайна.
    /// The number of control points of the base spline.
    fn n_ctrl(&self) -> usize {
        self.base.ctrl.len()
    }

    /// Вес контрольной точки из блока параметров (по умолчанию 1).
    /// The control-point weight from the parameter block (defaults to 1).
    #[cfg(feature = "nurbs")]
    fn weight(&self, p: &[f64], i: usize) -> f64 {
        let idx = self.n_ctrl().saturating_mul(2).saturating_add(i);
        let v = at(p, idx);
        if v == 0.0 {
            1.0
        } else {
            v
        }
    }
}

/// Однородный вектор-тройка `(A_x, A_y, w)` и его производные.
/// A homogeneous triple `(A_x, A_y, w)` and its derivatives.
#[cfg(feature = "nurbs")]
struct RatJet {
    /// Взвешенная точка `A = (w·x, w·y)`. / The weighted point `A = (w·x, w·y)`.
    a: Vec2,
    /// Первая производная `A`. / The first derivative of `A`.
    a1: Vec2,
    /// Вторая производная `A`. / The second derivative of `A`.
    a2: Vec2,
    /// Весовой сплайн `w`. / The weight spline `w`.
    w: f64,
    /// Первая производная `w`. / The first derivative of `w`.
    w1: f64,
    /// Вторая производная `w`. / The second derivative of `w`.
    w2: f64,
}

/// Вычисляет однородные значения и производные до второго порядка.
/// Evaluates the homogeneous values and derivatives up to second order.
#[cfg(feature = "nurbs")]
fn rat_jet(nu: &Nurbs2, p: &[f64], t: f64) -> RatJet {
    let n = nu.n_ctrl();
    let degree = nu.base.eff_degree();
    let knots = nu.base.knots.as_slice();
    let mut hpts: Pts = SmallVec::new();
    let mut wpts: Pts = SmallVec::new();
    for i in 0..n {
        let cp = bspline_ctrl_point(p, i);
        let w = nu.weight(p, i);
        hpts.push(cp * w);
        wpts.push(Vec2 { x: w, y: 0.0 });
    }
    let a = deboor(&hpts, knots, degree, t);
    let w = deboor(&wpts, knots, degree, t).x;
    let (h1, k1, d1) = diff_spline(&hpts, knots, degree);
    let (w1s, _, _) = diff_spline(&wpts, knots, degree);
    let a1 = deboor(&h1, &k1, d1, t);
    let w1 = deboor(&w1s, &k1, d1, t).x;
    let (h2, k2, d2) = diff_spline(&h1, &k1, d1);
    let (w2s, _, _) = diff_spline(&w1s, &k1, d1);
    let a2 = deboor(&h2, &k2, d2, t);
    let w2 = deboor(&w2s, &k2, d2, t).x;
    RatJet {
        a,
        a1,
        a2,
        w,
        w1,
        w2,
    }
}

impl Entity for Nurbs2 {
    fn kind(&self) -> EntityKind {
        EntityKind::Nurbs2
    }

    /// `2·#ctrl + #w` (`MATH.md` §2). / `2·#ctrl + #w` (`MATH.md` §2).
    fn param_count(&self) -> usize {
        self.n_ctrl()
            .saturating_mul(2)
            .saturating_add(self.weights.len())
    }

    fn dof(&self) -> usize {
        self.param_count()
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// NURBS не требует ренормализации параметров.
    /// A NURBS needs no parameter renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Габариты контрольного многоугольника: при положительных весах кривая
    /// лежит в выпуклой оболочке контрольных точек.
    /// Bounds of the control polygon: with positive weights the curve lies in
    /// the convex hull of the control points.
    fn bbox(&self, p: &[f64]) -> BBox {
        let mut out = BBox::default();
        for i in 0..self.n_ctrl() {
            let v = bspline_ctrl_point(p, i);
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

/// Вычисление рациональной кривой доступно под `feature = "nurbs"`.
/// Rational curve evaluation is available under `feature = "nurbs"`.
#[cfg(feature = "nurbs")]
impl CurveEval for Nurbs2 {
    /// Точка `C = A/w`. / The point `C = A/w`.
    fn point(&self, p: &[f64], t: f64) -> Vec2 {
        let j = rat_jet(self, p, t);
        if j.w.abs() > EPS_GUARD {
            j.a * (1.0 / j.w)
        } else {
            let pts = self.base.points(p);
            deboor(&pts, &self.base.knots, self.base.eff_degree(), t)
        }
    }

    /// Единичная касательная: направление `(A′w − Aw′)/w²`.
    /// The unit tangent: the direction of `(A′w − Aw′)/w²`.
    fn tangent(&self, p: &[f64], t: f64) -> Vec2 {
        let j = rat_jet(self, p, t);
        if !(j.w.abs() > EPS_GUARD) {
            return Vec2 { x: 1.0, y: 0.0 };
        }
        let d = (j.a1 * j.w - j.a * j.w1) * (1.0 / (j.w * j.w));
        match d.normalized() {
            Some(u) => u,
            None => Vec2 { x: 1.0, y: 0.0 },
        }
    }

    /// Нормаль `perp(T̂)`. / The normal `perp(T̂)`.
    fn normal(&self, p: &[f64], t: f64) -> Vec2 {
        self.tangent(p, t).perp()
    }

    /// Кривизна по правилу частного:
    /// `C′ = N/w²`, `C″ = (N′w − 2Nw′)/w³`, `N = A′w − Aw′`, `N′ = A″w − Aw″`.
    /// Curvature by the quotient rule with the same notation.
    fn curvature(&self, p: &[f64], t: f64) -> f64 {
        let j = rat_jet(self, p, t);
        if !(j.w.abs() > EPS_GUARD) {
            return 0.0;
        }
        let w2 = j.w * j.w;
        let w3 = w2 * j.w;
        let n = j.a1 * j.w - j.a * j.w1;
        let n_prime = j.a2 * j.w - j.a * j.w2;
        let c1 = n * (1.0 / w2);
        let c2 = (n_prime * j.w - n * (2.0 * j.w1)) * (1.0 / w3);
        let d = c1.norm();
        if !(d > EPS_GUARD) {
            return 0.0;
        }
        c1.cross(c2).abs() / (d * d * d)
    }

    /// Область базового сплайна. / The domain of the base spline.
    fn domain(&self, p: &[f64]) -> (f64, f64) {
        self.base.domain(p)
    }
}

#[cfg(test)]
mod tests {
    use super::Nurbs2;
    use crate::d2::bspline::BSpline2;
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::{Arena, EntityId, EntityTag, ParamId, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn make_ctrl(n: usize) -> Vec<EntityId> {
        let mut arena = Arena::<EntityTag>::new();
        let mut out = Vec::new();
        for _ in 0..n {
            out.push(arena.insert(EntityTag));
        }
        out
    }

    fn make_weights(n: usize) -> Vec<ParamId> {
        let mut arena = Arena::<ParamTag>::new();
        let mut out = Vec::new();
        for _ in 0..n {
            out.push(arena.insert(ParamTag));
        }
        out
    }

    fn quarter_circle() -> (Nurbs2, [f64; 9]) {
        // Точная четверть окружности: P₀=(1,0), P₁=(1,1), P₂=(0,1),
        // веса [1, √2/2, 1], степень 2, узлы [0,0,0,1,1,1].
        // An exact quarter circle with the data above.
        let nu = Nurbs2 {
            base: BSpline2 {
                degree: 2,
                ctrl: make_ctrl(3),
                knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            },
            weights: make_weights(3),
        };
        let w1 = 2.0f64.sqrt() / 2.0;
        (nu, [1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, w1, 1.0])
    }

    #[test]
    fn nurbs2_param_count_and_dof_match_math_table() {
        let (nu, _) = quarter_circle();
        assert_eq!(nu.param_count(), 9);
        assert_eq!(nu.dof(), 9);
        assert_eq!(nu.kind(), EntityKind::Nurbs2);
    }

    #[test]
    fn nurbs2_has_no_internal_residuals() {
        let (nu, p) = quarter_circle();
        let mut r = [2.0; 1];
        assert_eq!(nu.internal_residuals(&p, &mut r), 0);
        assert!(close(r[0], 2.0));
    }

    #[test]
    fn nurbs2_normalize_is_idempotent() {
        let (nu, _) = quarter_circle();
        let mut p = [1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.7, 1.0];
        nu.normalize(&mut p);
        let once = p;
        nu.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn nurbs2_bbox_is_control_hull_box() {
        let (nu, p) = quarter_circle();
        let b = nu.bbox(&p);
        assert!(close(b.min.x, 0.0));
        assert!(close(b.max.x, 1.0));
        assert!(close(b.min.y, 0.0));
        assert!(close(b.max.y, 1.0));
    }

    #[test]
    fn nurbs2_as_any_downcasts() {
        let (nu, _) = quarter_circle();
        let e: &dyn Entity = &nu;
        assert!(e.as_any().downcast_ref::<Nurbs2>().is_some());
    }

    #[cfg(feature = "nurbs")]
    #[test]
    fn nurbs2_quarter_circle_lies_on_unit_circle() {
        use crate::queries::eval::CurveEval;
        let (nu, p) = quarter_circle();
        for k in 0..9 {
            let t = f64::from(k) / 8.0;
            let v = nu.point(&p, t);
            assert!(close(v.norm(), 1.0));
        }
    }

    #[cfg(feature = "nurbs")]
    #[test]
    fn nurbs2_quarter_circle_curvature_is_one() {
        use crate::queries::eval::CurveEval;
        let (nu, p) = quarter_circle();
        for k in 1..8 {
            let t = f64::from(k) / 8.0;
            let kap = nu.curvature(&p, t);
            assert!((kap - 1.0).abs() <= 1.0e-9);
        }
    }

    #[cfg(feature = "nurbs")]
    #[test]
    fn nurbs2_unit_weights_match_base_bspline() {
        use crate::queries::eval::CurveEval;
        let (nu, _) = quarter_circle();
        let p = [1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        for k in 0..5 {
            let t = f64::from(k) / 4.0;
            let a = nu.point(&p, t);
            let b = nu.base.point(&p, t);
            assert!(close(a.x, b.x));
            assert!(close(a.y, b.y));
        }
    }

    #[cfg(feature = "nurbs")]
    #[test]
    fn nurbs2_higher_weight_pulls_towards_control_point() {
        use crate::queries::eval::CurveEval;
        let (nu, mut p_low) = quarter_circle();
        let p_high = {
            let mut p = p_low;
            p[7] = 4.0;
            p
        };
        p_low[7] = 1.0;
        let target = ogcs_math::Vec2 { x: 1.0, y: 1.0 };
        let low = nu.point(&p_low, 0.5);
        let high = nu.point(&p_high, 0.5);
        assert!((high - target).norm() < (low - target).norm());
    }

    #[cfg(feature = "nurbs")]
    #[test]
    fn nurbs2_tangent_and_normal_are_orthonormal() {
        use crate::queries::eval::CurveEval;
        let (nu, p) = quarter_circle();
        let t = nu.tangent(&p, 0.4);
        let n = nu.normal(&p, 0.4);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[cfg(feature = "nurbs")]
    #[test]
    fn nurbs2_zero_weight_falls_back_to_unweighted() {
        use crate::queries::eval::CurveEval;
        let (nu, _) = quarter_circle();
        let p = [1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0];
        let v = nu.point(&p, 0.5);
        assert!(v.x.is_finite());
        assert!(v.y.is_finite());
    }
}
