// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/angle.rs
// Назначение: угловой размер между двумя прямыми в 2D.
// Purpose   : 2D angular dimension between two lines.
//
// Математика: MATH.md §3.3 (atan2 вместо acos), §4 (Angle: wrap(atan2(c,t)−θ),
//             производные), §8 (wrap_pi)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::d2::distance::Value;
use crate::formulation::{
    angle_grad, line2_dir, line_chain, need_params, put, safe_scale, scale_residual, ResidualKind,
};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, SmallVec};
use ogcs_math::{atan2_robust, wrap_pi};

/// Угол между прямыми: `wrap(atan2(cross, dot) − θ)`, 1 невязка.
/// Angle between lines: `wrap(atan2(cross, dot) − θ)`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂û = t·(v̂_y,−v̂_x) − c·v̂ᵀ`, `∂v̂ = t·(−û_y,û_x) − c·ûᵀ`.
/// `MATH.md` §4: the same derivatives.
///
/// # Ориентация / Orientation
/// `oriented = true` — знаковый угол в `(−π, π]`; `false` — угол между
/// неориентированными направлениями приводится к `[0, π]` выбором ближайшей
/// ветви (знак `atan2` сохраняется в невязке до свёртки).
/// `oriented = true` — the signed angle in `(−π, π]`; `false` — the angle between
/// unoriented directions folded into `[0, π]` by the nearest branch.
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая прямая; `InvalidModel` — несматериализованное значение.
/// `DanglingRef` — missing line; `InvalidModel` — unmaterialized value.
pub struct Angle2 {
    /// Первая прямая. / The first line.
    pub a: EntityId,
    /// Вторая прямая. / The second line.
    pub b: EntityId,
    /// Целевой угол (радианы). / The target angle (radians).
    pub value: Value,
    /// Знаковый ли угол. / Whether the angle is signed.
    pub oriented: bool,
    ents: SmallVec<EntityId, 2>,
}

impl Angle2 {
    /// Создаёт угловой размер. / Creates an angular dimension.
    pub fn new(a: EntityId, b: EntityId, value: Value, oriented: bool) -> Self {
        Self {
            a,
            b,
            value,
            oriented,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    /// Невязка и коэффициент ветви для неориентированного угла.
    /// The residual and the branch factor for the unoriented angle.
    fn folded(raw: f64, target: f64, oriented: bool) -> (f64, f64) {
        if oriented {
            return (wrap_pi(raw - target), 1.0);
        }
        // Ближайшая из ветвей ±raw к target. / The nearest of the ±raw branches to target.
        let plus = wrap_pi(raw - target);
        let minus = wrap_pi(-raw - target);
        if plus.abs() <= minus.abs() {
            (plus, 1.0)
        } else {
            (minus, -1.0)
        }
    }
}

impl Constraint for Angle2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Angle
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
        2
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        1
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let u = line2_dir(pa);
        let v = line2_dir(pb);
        let raw = atan2_robust(u.cross(v), u.dot(v));
        let (r, _) = Self::folded(raw, self.value.resolve()?, self.oriented);
        put(out, 0, scale_residual(r, ResidualKind::Angle, ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let u = line2_dir(pa);
        let v = line2_dir(pb);
        let c = u.cross(v);
        let t = u.dot(v);
        let raw = atan2_robust(c, t);
        let (_, branch) = Self::folded(raw, self.value.resolve()?, self.oriented);
        let s = safe_scale(ctx.scale) * branch;
        // MATH.md §4 (Angle). / MATH.md §4 (Angle).
        // При |û|=|v̂|=1: `∂φ/∂û = −t·perp(v̂) − c·v̂`, `∂φ/∂v̂ = t·perp(û) − c·û`.
        // With |û|=|v̂|=1: the same derivatives via the angle-gradient helper.
        let gu = (angle_grad(v) * (-t) - v * c) * s;
        let gv = (angle_grad(u) * t - u * c) * s;
        let mut vars = entity_vars(ctx.layout, self.a, 4);
        vars.extend(entity_vars(ctx.layout, self.b, 4));
        let mut vals = line_chain(gu, pa).to_vec();
        vals.extend_from_slice(&line_chain(gv, pb));
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
    fn analytic_hint(&self) -> Option<crate::constraint::AnalyticPattern> {
        Some(crate::constraint::AnalyticPattern::DistanceAngle)
    }
}

#[cfg(test)]
mod tests {
    use super::Angle2;
    use crate::constraint::Constraint;
    use crate::d2::distance::Value;
    use crate::testutil::{ctx, eids, fd_check};
    use core::f64::consts::FRAC_PI_2;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn angle2_normal_right_angle_zero() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 1.0, 0.0]),
            (id[1], 4, &[0.0, 0.0, 0.0, 1.0]),
        ]);
        let con = Angle2::new(id[0], id[1], Value::Const(FRAC_PI_2), true);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert_eq!(con.dof_removed(), 1);
        fd_check(&con, &c);
    }

    #[test]
    fn angle2_boundary_oblique_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 1.0, 0.0]),
            (id[1], 4, &[0.0, 0.0, 3.0, 4.0]),
        ]);
        let con = Angle2::new(id[0], id[1], Value::Const(0.5), true);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0] > 0.0);
        fd_check(&con, &c);
    }

    #[test]
    fn angle2_unoriented_folds_negative_branch() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 1.0, 0.0]),
            (id[1], 4, &[0.0, 0.0, 0.0, -1.0]),
        ]);
        let con = Angle2::new(id[0], id[1], Value::Const(FRAC_PI_2), false);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
    }

    #[test]
    fn angle2_missing_line_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 4, &[0.0, 0.0, 1.0, 0.0])]);
        let con = Angle2::new(id[0], id[1], Value::Const(0.0), true);
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn angle2_degenerate_line_stays_finite() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[1.0, 1.0, 1.0, 1.0]),
            (id[1], 4, &[0.0, 0.0, 1.0, 0.0]),
        ]);
        let con = Angle2::new(id[0], id[1], Value::Const(0.0), true);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0].is_finite());
    }
}
