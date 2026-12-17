// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/queries/eval.rs
// Назначение: трейты вычисления кривых и поверхностей для геометрических запросов.
// Purpose   : curve and surface evaluation traits for geometric queries.
//
// Математика: MATH.md §0 (û, perp), §4 (кривизна), §15 (поверхности), §16 (ветви)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use ogcs_math::{Vec2, Vec3};

/// Тонкая абстракция вычисления плоской кривой.
/// A thin abstraction for evaluating a plane curve.
///
/// Реализуется сущностями `d2` и адаптерами верхних уровней
/// (`ParamLayout`/`Model` передают блок параметров `p`).
/// Implemented by the `d2` entities and by upper-level adapters
/// (`ParamLayout`/`Model` pass the parameter block `p`).
///
/// # Математика / Math
/// `MATH.md` §0: `û = d/|d|`, `perp(v) = (−v_y, v_x)`; кривизна — по формулам
/// кривизны (`MATH.md` §4, EqualCurvature).
/// `MATH.md` §0: `û = d/|d|`, `perp(v) = (−v_y, v_x)`; curvature follows the
/// curvature formulas (`MATH.md` §4, EqualCurvature).
///
/// # Единицы / Units
/// Параметр и координаты безразмерные внутренние; углы в радианах.
/// The parameter and coordinates are dimensionless internal; angles in radians.
///
/// # Соглашения / Conventions
/// `tangent` — единичная касательная; `normal = perp(T̂)`; при вырождении
/// производной реализации возвращают детерминированный откат.
/// `tangent` is the unit tangent; `normal = perp(T̂)`; on derivative degeneracy
/// implementations return a deterministic fallback.
///
/// # Ошибки / Errors
/// Паник нет; реализации обязаны возвращать конечные значения.
/// No panics; implementations must return finite values.
pub trait CurveEval {
    /// Точка кривой при параметре `t`. / The curve point at parameter `t`.
    fn point(&self, p: &[f64], t: f64) -> Vec2;

    /// Единичная касательная при параметре `t`.
    /// The unit tangent at parameter `t`.
    fn tangent(&self, p: &[f64], t: f64) -> Vec2;

    /// Нормаль `perp(T̂)` при параметре `t`. / The normal `perp(T̂)` at `t`.
    fn normal(&self, p: &[f64], t: f64) -> Vec2;

    /// Кривизна при параметре `t`. / The curvature at parameter `t`.
    fn curvature(&self, p: &[f64], t: f64) -> f64;

    /// Область параметра `(t_min, t_max)`. / The parameter domain `(t_min, t_max)`.
    fn domain(&self, p: &[f64]) -> (f64, f64);
}

/// Тонкая абстракция вычисления поверхности.
/// A thin abstraction for evaluating a surface.
///
/// Реализуется поверхностями и адаптерами верхних уровней.
/// Implemented by surfaces and by upper-level adapters.
///
/// # Математика / Math
/// `MATH.md` §15: нормали и частные производные поверхностей для касаний.
/// `MATH.md` §15: surface normals and partial derivatives for tangency.
///
/// # Единицы / Units
/// Параметры `u, v` и координаты безразмерные внутренние.
/// The parameters `u, v` and the coordinates are dimensionless internal.
///
/// # Соглашения / Conventions
/// `partials` возвращает `(∂P/∂u, ∂P/∂v)`; `normal` — единичная нормаль
/// `normalize(cross(∂u, ∂v))` с детерминированным откатом при вырождении.
/// `partials` returns `(∂P/∂u, ∂P/∂v)`; `normal` is the unit normal
/// `normalize(cross(∂u, ∂v))` with a deterministic fallback on degeneracy.
///
/// # Ошибки / Errors
/// Паник нет; реализации обязаны возвращать конечные значения.
/// No panics; implementations must return finite values.
pub trait SurfaceEval {
    /// Точка поверхности при параметрах `(u, v)`.
    /// The surface point at parameters `(u, v)`.
    fn point(&self, p: &[f64], u: f64, v: f64) -> Vec3;

    /// Единичная нормаль при параметрах `(u, v)`.
    /// The unit normal at parameters `(u, v)`.
    fn normal(&self, p: &[f64], u: f64, v: f64) -> Vec3;

    /// Частные производные `(∂P/∂u, ∂P/∂v)`.
    /// The partial derivatives `(∂P/∂u, ∂P/∂v)`.
    fn partials(&self, p: &[f64], u: f64, v: f64) -> (Vec3, Vec3);
}

#[cfg(test)]
mod tests {
    use super::{CurveEval, SurfaceEval};
    use core::f64::consts::TAU;
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::{Vec2, Vec3};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    /// Тестовая единичная окружность. / A test unit circle.
    struct TestCircle;

    impl CurveEval for TestCircle {
        fn point(&self, _p: &[f64], t: f64) -> Vec2 {
            Vec2 {
                x: t.cos(),
                y: t.sin(),
            }
        }

        fn tangent(&self, _p: &[f64], t: f64) -> Vec2 {
            Vec2 {
                x: -t.sin(),
                y: t.cos(),
            }
        }

        fn normal(&self, p: &[f64], t: f64) -> Vec2 {
            self.tangent(p, t).perp()
        }

        fn curvature(&self, _p: &[f64], _t: f64) -> f64 {
            1.0
        }

        fn domain(&self, _p: &[f64]) -> (f64, f64) {
            (0.0, TAU)
        }
    }

    /// Тестовая плоскость `z = 0`. / A test plane `z = 0`.
    struct TestPlane;

    impl SurfaceEval for TestPlane {
        fn point(&self, _p: &[f64], u: f64, v: f64) -> Vec3 {
            Vec3 { x: u, y: v, z: 0.0 }
        }

        fn normal(&self, _p: &[f64], _u: f64, _v: f64) -> Vec3 {
            Vec3 {
                x: 0.0,
                y: 0.0,
                z: 1.0,
            }
        }

        fn partials(&self, _p: &[f64], _u: f64, _v: f64) -> (Vec3, Vec3) {
            (
                Vec3 {
                    x: 1.0,
                    y: 0.0,
                    z: 0.0,
                },
                Vec3 {
                    x: 0.0,
                    y: 1.0,
                    z: 0.0,
                },
            )
        }
    }

    #[test]
    fn curve_eval_is_object_safe_and_evaluates() {
        let c: &dyn CurveEval = &TestCircle;
        let v = c.point(&[], 0.0);
        assert!(close(v.x, 1.0));
        assert!(close(v.y, 0.0));
    }

    #[test]
    fn curve_eval_tangent_and_normal_are_orthonormal() {
        let c: &dyn CurveEval = &TestCircle;
        let t = c.tangent(&[], 0.7);
        let n = c.normal(&[], 0.7);
        assert!(close(t.norm(), 1.0));
        assert!(close(n.norm(), 1.0));
        assert!(close(t.dot(n), 0.0));
    }

    #[test]
    fn curve_eval_curvature_and_domain() {
        let c: &dyn CurveEval = &TestCircle;
        assert!(close(c.curvature(&[], 0.3), 1.0));
        let (lo, hi) = c.domain(&[]);
        assert!(close(lo, 0.0));
        assert!(close(hi, TAU));
    }

    #[test]
    fn surface_eval_is_object_safe_and_evaluates() {
        let s: &dyn SurfaceEval = &TestPlane;
        let v = s.point(&[], 2.0, 3.0);
        assert!(close(v.x, 2.0));
        assert!(close(v.y, 3.0));
        assert!(close(v.z, 0.0));
    }

    #[test]
    fn surface_eval_normal_and_partials() {
        let s: &dyn SurfaceEval = &TestPlane;
        let n = s.normal(&[], 0.5, 0.5);
        assert!(close(n.norm(), 1.0));
        assert!(close(n.z, 1.0));
        let (du, dv) = s.partials(&[], 0.5, 0.5);
        assert!(close(du.norm(), 1.0));
        assert!(close(dv.norm(), 1.0));
        assert!(close(du.cross(dv).dot(n), 1.0));
    }

    #[test]
    fn curve_eval_point_stays_on_unit_circle() {
        let c: &dyn CurveEval = &TestCircle;
        for k in 0..8 {
            let t = TAU * f64::from(k) / 8.0;
            let v = c.point(&[], t);
            assert!(close(v.norm(), 1.0));
        }
    }
}
