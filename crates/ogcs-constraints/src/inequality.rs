// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/inequality.rs
// Назначение: неравенства-диапазоны как односторонние связи (active set).
// Purpose   : range inequalities as one-sided relations (active set).
//
// Математика: MATH.md §6 (g ≤ 0, активно при g > −ε), §4 (Distance, Angle), §3.6
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::formulation::{
    angle_grad, line2_dir, line_chain, need_params, p2, put, safe_scale, scale_residual,
    ResidualKind,
};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, SmallVec, TAU_ANGULAR};
use ogcs_math::atan2_robust;

/// Граница диапазона. / A range bound.
///
/// # Математика / Math
/// `MATH.md` §6: нарушение `g(x) ≤ 0`; активно при `g > −ε`.
/// `MATH.md` §6: the violation `g(x) ≤ 0`; active when `g > −ε`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bound {
    /// `value ≥ bound`: `g = bound − value`. / `value ≥ bound`.
    Ge(f64),
    /// `value ≤ bound`: `g = value − bound`. / `value ≤ bound`.
    Le(f64),
    /// `lower ≤ value ≤ upper`. / `lower ≤ value ≤ upper`.
    Between(f64, f64),
}

impl Bound {
    /// Нарушение `g` при значении `v` (>0 — вне диапазона).
    /// The violation `g` at value `v` (>0 means outside the range).
    pub fn violation(self, v: f64) -> f64 {
        match self {
            Bound::Ge(b) => b - v,
            Bound::Le(b) => v - b,
            Bound::Between(lo, hi) => (lo - v).max(v - hi),
        }
    }

    /// Знак производной `g` по значению в активной зоне.
    /// The sign of `dg/dvalue` in the active region.
    fn slope(self, v: f64) -> f64 {
        match self {
            Bound::Ge(_) => -1.0,
            Bound::Le(_) => 1.0,
            Bound::Between(lo, hi) => {
                if lo - v >= v - hi {
                    -1.0
                } else {
                    1.0
                }
            }
        }
    }
}

/// Контракт неравенства: нарушение и активность.
/// The inequality contract: violation and activity.
///
/// # Математика / Math
/// `MATH.md` §6: `g(x) ≤ 0`, активно если `g > −ε`; невязка `max(0, g)`.
/// `MATH.md` §6: `g(x) ≤ 0`, active when `g > −ε`; the residual is `max(0, g)`.
pub trait Inequality: Constraint {
    /// Нарушение (>0 если нарушено). / The violation (>0 if violated).
    fn violation(&self, ctx: &EvalCtx) -> f64;
    /// Активно ли неравенство (`g > −ε`). / Whether the inequality is active.
    fn is_active(&self, ctx: &EvalCtx) -> bool;
}

/// Записывает невязку `max(0, g)`, масштабированную к единицам длины.
/// Writes the residual `max(0, g)` scaled to length units.
fn write_violation(g: f64, kind: ResidualKind, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
    put(out, 0, scale_residual(g.max(0.0), kind, ctx.scale))
}

/// Предел расстояния между двумя точками.
/// A distance limit between two points.
///
/// # Математика / Math
/// `MATH.md` §4: `d = |p − q|`; нарушение по `Bound`, невязка `max(0, g)/s`.
/// `MATH.md` §4: `d = |p − q|`; the violation per `Bound`, residual `max(0, g)/s`.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей точки. / `DanglingRef` for a missing point.
pub struct LimitDistance {
    /// Первая точка. / The first point.
    pub a: EntityId,
    /// Вторая точка. / The second point.
    pub b: EntityId,
    /// Границы диапазона. / The range bounds.
    pub bound: Bound,
    ents: SmallVec<EntityId, 2>,
}

impl LimitDistance {
    /// Создаёт предел расстояния. / Creates a distance limit.
    pub fn new(a: EntityId, b: EntityId, bound: Bound) -> Self {
        Self {
            a,
            b,
            bound,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    fn distance(&self, ctx: &EvalCtx) -> Result<f64> {
        let pa = need_params(ctx, self.a, 2)?;
        let pb = need_params(ctx, self.b, 2)?;
        Ok((p2(pa) - p2(pb)).norm())
    }
}

impl Constraint for LimitDistance {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Inequality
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
        let g = self.bound.violation(self.distance(ctx)?);
        write_violation(g, ResidualKind::Length, ctx, out)
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 2)?;
        let pb = need_params(ctx, self.b, 2)?;
        let dvec = p2(pa) - p2(pb);
        let d = dvec.norm();
        let g = self.bound.violation(d);
        let mut vars = Vec::new();
        let mut vals = Vec::new();
        if g > 0.0 && d > ogcs_core::EPS_GUARD {
            let s = safe_scale(ctx.scale);
            let w = dvec * (self.bound.slope(d) / (d * s));
            vars.extend(entity_vars(ctx.layout, self.a, 2));
            vars.extend(entity_vars(ctx.layout, self.b, 2));
            vals.extend_from_slice(&[w.x, w.y, -w.x, -w.y]);
        }
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        0
    }
}

impl Inequality for LimitDistance {
    fn violation(&self, ctx: &EvalCtx) -> f64 {
        self.distance(ctx)
            .map(|d| self.bound.violation(d))
            .unwrap_or(0.0)
    }
    fn is_active(&self, ctx: &EvalCtx) -> bool {
        let eps = ctx.tol.abs_linear(ctx.scale);
        self.violation(ctx) > -eps
    }
}

/// Предел угла между двумя прямыми.
/// An angle limit between two lines.
///
/// # Математика / Math
/// `MATH.md` §4: `φ = atan2(cross(û, v̂), dot(û, v̂))`; невязка `max(0, g)·s`.
/// `MATH.md` §4: the same angle form; the residual is `max(0, g)·s`.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей прямой. / `DanglingRef` for a missing line.
pub struct LimitAngle {
    /// Первая прямая. / The first line.
    pub a: EntityId,
    /// Вторая прямая. / The second line.
    pub b: EntityId,
    /// Границы диапазона. / The range bounds.
    pub bound: Bound,
    ents: SmallVec<EntityId, 2>,
}

impl LimitAngle {
    /// Создаёт предел угла. / Creates an angle limit.
    pub fn new(a: EntityId, b: EntityId, bound: Bound) -> Self {
        Self {
            a,
            b,
            bound,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    fn angle(&self, ctx: &EvalCtx) -> Result<f64> {
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let u = line2_dir(pa);
        let v = line2_dir(pb);
        Ok(atan2_robust(u.cross(v), u.dot(v)))
    }
}

impl Constraint for LimitAngle {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Inequality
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
        let g = self.bound.violation(self.angle(ctx)?);
        write_violation(g, ResidualKind::Angle, ctx, out)
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let u = line2_dir(pa);
        let v = line2_dir(pb);
        let c = u.cross(v);
        let t = u.dot(v);
        let g = self.bound.violation(atan2_robust(c, t));
        let mut vars = Vec::new();
        let mut vals = Vec::new();
        if g > 0.0 {
            let s = safe_scale(ctx.scale);
            let k = self.bound.slope(atan2_robust(c, t)) * s;
            // MATH.md §4 (Angle): ∂φ/∂û = −t·perp(v̂) − c·v̂; ∂φ/∂v̂ = t·perp(û) − c·û.
            let gu = (angle_grad(v) * (-t) - v * c) * k;
            let gv = (angle_grad(u) * t - u * c) * k;
            vars.extend(entity_vars(ctx.layout, self.a, 4));
            vars.extend(entity_vars(ctx.layout, self.b, 4));
            vals.extend_from_slice(&line_chain(gu, pa));
            vals.extend_from_slice(&line_chain(gv, pb));
        }
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        0
    }
}

impl Inequality for LimitAngle {
    fn violation(&self, ctx: &EvalCtx) -> f64 {
        self.angle(ctx)
            .map(|a| self.bound.violation(a))
            .unwrap_or(0.0)
    }
    fn is_active(&self, ctx: &EvalCtx) -> bool {
        self.violation(ctx) > -TAU_ANGULAR
    }
}

#[cfg(test)]
mod tests {
    use super::{Bound, Inequality, LimitAngle, LimitDistance};
    use crate::constraint::Constraint;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn limit_distance_normal_inside_range_is_zero() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[3.0, 4.0])]);
        let lim = LimitDistance::new(id[0], id[1], Bound::Between(4.0, 6.0));
        let mut r = [9.0; 1];
        lim.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert!(!lim.is_active(&c.eval()));
    }

    #[test]
    fn limit_distance_violation_and_fd_boundary() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[3.0, 4.0])]);
        let lim = LimitDistance::new(id[0], id[1], Bound::Le(4.0));
        let mut r = [0.0; 1];
        lim.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 1.0));
        assert!(lim.is_active(&c.eval()));
        fd_check(&lim, &c);
    }

    #[test]
    fn limit_distance_missing_entity_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0])]);
        let lim = LimitDistance::new(id[0], id[1], Bound::Ge(1.0));
        let mut r = [0.0; 1];
        assert!(lim.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn limit_angle_normal_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 1.0, 0.0]),
            (id[1], 4, &[0.0, 0.0, 0.0, 1.0]),
        ]);
        let lim = LimitAngle::new(id[0], id[1], Bound::Le(1.0));
        let mut r = [0.0; 1];
        lim.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0] > 0.0);
        fd_check(&lim, &c);
    }

    #[test]
    fn limit_angle_inactive_jacobian_is_empty_boundary() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 1.0, 0.0]),
            (id[1], 4, &[0.0, 0.0, 1.0, 0.0]),
        ]);
        let lim = LimitAngle::new(id[0], id[1], Bound::Le(1.0));
        let mut block = ogcs_autodiff::JacobianBlock::default();
        lim.jacobian(&c.eval(), &mut block).unwrap();
        assert!(block.vars.is_empty());
    }

    #[test]
    fn bound_between_picks_nearest_side() {
        assert!(close(Bound::Between(2.0, 4.0).violation(1.0), 1.0));
        assert!(close(Bound::Between(2.0, 4.0).violation(5.0), 1.0));
        assert!(close(Bound::Between(2.0, 4.0).violation(3.0), -1.0));
    }
}
