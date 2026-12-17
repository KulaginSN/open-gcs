// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/length.rs
// Назначение: размеры длины дуги и длины кривой.
// Purpose   : arc-length and curve-length dimensions.
//
// Математика: MATH.md §4 (ArcLength: R·Δθ−L, Δθ=wrap_2π(θ₁−θ₀); CurveLength),
//             §8 (углы), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::d2::distance::Value;
use crate::formulation::{need_params, put, safe_scale};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Error, Result, SmallVec, EPS_GUARD};
use ogcs_geometry::Arc2;
use ogcs_math::Vec2;

/// Длина дуги: `R·Δθ − L`, 1 невязка.
/// Arc length: `R·Δθ − L`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `Δθ = wrap_2π(θ₁−θ₀)`; `∂R = Δθ`, `∂θ₁ = R`, `∂θ₀ = −R`.
/// Дуга параметризована центром и концами (`Arc2`), поэтому якобиан берётся
/// по координатам концов через `∂θ/∂p = perp(p−c)/|p−c|²` и `∂R/∂p₀ = ŵ₀`.
/// `MATH.md` §4: the same formulas; the arc is parameterized by centre and
/// endpoints (`Arc2`), so the Jacobian uses `∂θ/∂p = perp(p−c)/|p−c|²`.
///
/// # Вырождения / Degeneracies
/// Нулевой радиус: обход и производные нулевые, невязка конечна.
/// A zero radius: zero sweep and derivatives, a finite residual.
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая дуга; `InvalidModel` — несматериализованное значение.
/// `DanglingRef` — missing arc; `InvalidModel` — unmaterialized value.
pub struct ArcLength {
    /// Дуга. / The arc.
    pub arc: EntityId,
    /// Значение длины. / The length value.
    pub value: Value,
    ents: SmallVec<EntityId, 1>,
}

impl ArcLength {
    /// Создаёт размер длины дуги. / Creates an arc-length dimension.
    pub fn new(arc: EntityId, value: Value) -> Self {
        Self {
            arc,
            value,
            ents: SmallVec::from_slice(&[arc]),
        }
    }

    /// Радиус по начальной точке и угловой обход.
    /// The radius from the start point and the angular sweep.
    fn radius_sweep(p: &[f64]) -> (f64, f64, Vec2, Vec2) {
        let c = Vec2 { x: p[0], y: p[1] };
        let d0 = Vec2 { x: p[2], y: p[3] } - c;
        let d1 = Vec2 { x: p[4], y: p[5] } - c;
        (d0.norm(), Arc2::sweep(p), d0, d1)
    }
}

impl Constraint for ArcLength {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::ArcLength
    }
    fn dimension(&self) -> Option<f64> {
        self.value.resolve().ok()
    }
    fn set_dimension(&mut self, value: f64) -> Result<()> {
        self.value = crate::d2::distance::Value::Const(value);
        Ok(())
    }
    fn bind_param(&mut self, param: ogcs_core::ParamId) -> ogcs_core::Result<()> {
        self.value = Value::Param(param);
        Ok(())
    }
    fn arity(&self) -> usize {
        1
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        1
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let p = need_params(ctx, self.arc, 6)?;
        let (r, sweep, _, _) = Self::radius_sweep(p);
        put(
            out,
            0,
            (r * sweep - self.value.resolve()?) / safe_scale(ctx.scale),
        )
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let p = need_params(ctx, self.arc, 6)?;
        self.value.resolve()?;
        let s = safe_scale(ctx.scale);
        let (r, sweep, d0, d1) = Self::radius_sweep(p);
        let mut vals = [0.0f64; 6];
        if r > EPS_GUARD && d1.norm() > EPS_GUARD {
            let w0 = d0 * (1.0 / r);
            // ∂(R·Δθ)/∂p₀ = Δθ·ŵ₀ − R·perp(d₀)/|d₀|²; ∂/∂c компенсирует оба конца.
            // ∂(R·Δθ)/∂p₀ = Δθ·ŵ₀ − R·perp(d₀)/|d₀|²; ∂/∂c balances both ends.
            let g0 = w0 * sweep - d0.perp() * (1.0 / r);
            let g1 = d1.perp() * (r / d1.dot(d1));
            vals[2] = g0.x / s;
            vals[3] = g0.y / s;
            vals[4] = g1.x / s;
            vals[5] = g1.y / s;
            vals[0] = -(g0.x + g1.x) / s;
            vals[1] = -(g0.y + g1.y) / s;
        }
        let vars = entity_vars(ctx.layout, self.arc, 6);
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

/// Длина кривой: замкнутая форма для прямой и окружности, 1 невязка.
/// Curve length: closed forms for a line and a circle, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4 (CurveLength): `Σ wᵢ|C′(tᵢ)| − L` (Гаусс–Лежандр).
/// `MATH.md` §4: the Gauss–Legendre quadrature form.
///
/// # Допущение / Assumption
/// Квадратура требует `CurveEval` сущности, недоступного в `EvalCtx` (D-008).
/// Реализованы точные замкнутые формы для прямой (`|b−a|`) и окружности (`2πR`);
/// прочие кривые дают типизированную ошибку до подключения верхнего уровня.
/// The quadrature needs the entity's `CurveEval`, unavailable in `EvalCtx`
/// (D-008). Exact closed forms are implemented for a line (`|b−a|`) and a circle
/// (`2πR`); other curves yield a typed error until the upper level is wired.
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая кривая; `InvalidModel` — неподдерживаемая кривая.
/// `DanglingRef` — missing curve; `InvalidModel` — unsupported curve.
pub struct CurveLength {
    /// Кривая. / The curve.
    pub curve: EntityId,
    /// Значение длины. / The length value.
    pub value: Value,
    ents: SmallVec<EntityId, 1>,
}

impl CurveLength {
    /// Создаёт размер длины кривой. / Creates a curve-length dimension.
    pub fn new(curve: EntityId, value: Value) -> Self {
        Self {
            curve,
            value,
            ents: SmallVec::from_slice(&[curve]),
        }
    }
}

impl Constraint for CurveLength {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::CurveLength
    }
    fn dimension(&self) -> Option<f64> {
        self.value.resolve().ok()
    }
    fn set_dimension(&mut self, value: f64) -> Result<()> {
        self.value = crate::d2::distance::Value::Const(value);
        Ok(())
    }
    fn bind_param(&mut self, param: ogcs_core::ParamId) -> ogcs_core::Result<()> {
        self.value = Value::Param(param);
        Ok(())
    }
    fn arity(&self) -> usize {
        1
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        1
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let p = need_params(ctx, self.curve, 3)?;
        let len = match p.len() {
            4 => (Vec2 {
                x: p[2] - p[0],
                y: p[3] - p[1],
            })
            .norm(),
            3 => core::f64::consts::TAU * p[2],
            _ => return Err(Error::InvalidModel("unsupported curve for CurveLength")),
        };
        put(
            out,
            0,
            (len - self.value.resolve()?) / safe_scale(ctx.scale),
        )
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let p = need_params(ctx, self.curve, 3)?;
        self.value.resolve()?;
        let s = safe_scale(ctx.scale);
        let n = p.len();
        let mut vals = vec![0.0f64; n];
        match n {
            4 => {
                let d = Vec2 {
                    x: p[2] - p[0],
                    y: p[3] - p[1],
                };
                let l = d.norm();
                if l > EPS_GUARD {
                    let u = d * (1.0 / (l * s));
                    vals[0] = -u.x;
                    vals[1] = -u.y;
                    vals[2] = u.x;
                    vals[3] = u.y;
                }
            }
            3 => vals[2] = core::f64::consts::TAU / s,
            _ => return Err(Error::InvalidModel("unsupported curve for CurveLength")),
        }
        let vars = entity_vars(ctx.layout, self.curve, n);
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

#[cfg(test)]
mod tests {
    use super::{ArcLength, CurveLength};
    use crate::constraint::Constraint;
    use crate::d2::distance::Value;
    use crate::testutil::{ctx, eids, fd_check};
    use core::f64::consts::{FRAC_PI_2, TAU};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn arc_length_normal_quarter_circle() {
        let id = eids(1);
        let c = ctx(&[(id[0], 6, &[0.0, 0.0, 2.0, 0.0, 0.0, 2.0])]);
        let con = ArcLength::new(id[0], Value::Const(2.0 * FRAC_PI_2));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert_eq!(con.dof_removed(), 1);
        fd_check(&con, &c);
    }

    #[test]
    fn arc_length_boundary_zero_radius_stays_finite() {
        let id = eids(1);
        let c = ctx(&[(id[0], 6, &[1.0, 1.0, 1.0, 1.0, 2.0, 1.0])]);
        let con = ArcLength::new(id[0], Value::Const(0.0));
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0].is_finite());
        let mut block = ogcs_autodiff::JacobianBlock::default();
        con.jacobian(&c.eval(), &mut block).unwrap();
        assert!(block.values.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn arc_length_missing_arc_errors() {
        let id = eids(1);
        let c = ctx(&[]);
        let con = ArcLength::new(id[0], Value::Const(1.0));
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn curve_length_normal_line_and_fd() {
        let id = eids(1);
        let c = ctx(&[(id[0], 4, &[0.0, 0.0, 3.0, 4.0])]);
        let con = CurveLength::new(id[0], Value::Const(5.0));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn curve_length_circle_full_turn_and_fd() {
        let id = eids(1);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 2.0])]);
        let con = CurveLength::new(id[0], Value::Const(2.0 * TAU));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn curve_length_unsupported_curve_errors() {
        let id = eids(1);
        let c = ctx(&[(id[0], 5, &[0.0; 5])]);
        let con = CurveLength::new(id[0], Value::Const(1.0));
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }
}
