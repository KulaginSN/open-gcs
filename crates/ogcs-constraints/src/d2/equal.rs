// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/equal.rs
// Назначение: равенство длин, радиусов и кривизн в 2D.
// Purpose   : 2D equality of lengths, radii and curvatures.
//
// Математика: MATH.md §4 (EqualLength: L₁−L₂; EqualRadius: R₁−R₂;
//             EqualCurvature: κ₁−κ₂), §3.6 (масштабирование)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::formulation::{line2_dir, need_params, put, safe_scale};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, SmallVec, EPS_GUARD};

/// Равенство длин двух прямых: `L₁ − L₂`, 1 невязка.
/// Equal lengths of two lines: `L₁ − L₂`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂ = ±ûᵀ` (`∂L/∂b = ûᵀ`, `∂L/∂a = −ûᵀ`).
/// `MATH.md` §4: the same derivatives.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей прямой. / `DanglingRef` for a missing line.
pub struct EqualLength {
    /// Первая прямая. / The first line.
    pub a: EntityId,
    /// Вторая прямая. / The second line.
    pub b: EntityId,
    ents: SmallVec<EntityId, 2>,
}

impl EqualLength {
    /// Создаёт равенство длин. / Creates an equal-length constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self {
            a,
            b,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    fn length(p: &[f64]) -> f64 {
        let dx = p[2] - p[0];
        let dy = p[3] - p[1];
        (dx * dx + dy * dy).sqrt()
    }
}

impl Constraint for EqualLength {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::EqualLength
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
        let r = Self::length(pa) - Self::length(pb);
        put(out, 0, r / safe_scale(ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let s = safe_scale(ctx.scale);
        let u1 = line2_dir(pa);
        let u2 = line2_dir(pb);
        let mut vars = entity_vars(ctx.layout, self.a, 4);
        vars.extend(entity_vars(ctx.layout, self.b, 4));
        let vals = [
            -u1.x / s,
            -u1.y / s,
            u1.x / s,
            u1.y / s,
            u2.x / s,
            u2.y / s,
            -u2.x / s,
            -u2.y / s,
        ];
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

/// Равенство радиусов двух окружностей: `R₁ − R₂`, 1 невязка.
/// Equal radii of two circles: `R₁ − R₂`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂ = ±1` по параметрам радиуса (индекс 2).
/// `MATH.md` §4: `∂ = ±1` on the radius parameters (index 2).
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей окружности. / `DanglingRef` for a missing circle.
pub struct EqualRadius {
    /// Первая окружность. / The first circle.
    pub a: EntityId,
    /// Вторая окружность. / The second circle.
    pub b: EntityId,
    ents: SmallVec<EntityId, 2>,
}

impl EqualRadius {
    /// Создаёт равенство радиусов. / Creates an equal-radius constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self {
            a,
            b,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }
}

impl Constraint for EqualRadius {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::EqualRadius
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
        let pa = need_params(ctx, self.a, 3)?;
        let pb = need_params(ctx, self.b, 3)?;
        put(out, 0, (pa[2] - pb[2]) / safe_scale(ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        need_params(ctx, self.a, 3)?;
        need_params(ctx, self.b, 3)?;
        let s = safe_scale(ctx.scale);
        let vars = [ctx.layout.var_of(self.a, 2), ctx.layout.var_of(self.b, 2)];
        let vals = [1.0 / s, -1.0 / s];
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

/// Равенство кривизн двух окружностей: `κ₁ − κ₂`, 1 невязка.
/// Equal curvatures of two circles: `κ₁ − κ₂`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `κ = 1/R`; разность кривизн имеет размерность 1/длины, поэтому
/// масштабируется множителем `s` (приведение к единицам длины, §3.6).
/// `MATH.md` §4: `κ = 1/R`; the curvature difference has dimension 1/length, so it
/// is scaled by `s` (reduction to length units, §3.6).
///
/// # Вырождения / Degeneracies
/// `R ≤ EPS_GUARD`: кривизна полагается нулевой, производная — нулевой.
/// `R ≤ EPS_GUARD`: the curvature and its derivative are set to zero.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей окружности. / `DanglingRef` for a missing circle.
pub struct EqualCurvature {
    /// Первая окружность. / The first circle.
    pub a: EntityId,
    /// Вторая окружность. / The second circle.
    pub b: EntityId,
    ents: SmallVec<EntityId, 2>,
}

impl EqualCurvature {
    /// Создаёт равенство кривизн. / Creates an equal-curvature constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self {
            a,
            b,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    fn kappa(r: f64) -> f64 {
        if r.abs() > EPS_GUARD {
            1.0 / r
        } else {
            0.0
        }
    }
}

impl Constraint for EqualCurvature {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::EqualCurvature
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
        let pa = need_params(ctx, self.a, 3)?;
        let pb = need_params(ctx, self.b, 3)?;
        let r = Self::kappa(pa[2]) - Self::kappa(pb[2]);
        put(out, 0, r * safe_scale(ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 3)?;
        let pb = need_params(ctx, self.b, 3)?;
        let s = safe_scale(ctx.scale);
        let d1 = if pa[2].abs() > EPS_GUARD {
            -s / (pa[2] * pa[2])
        } else {
            0.0
        };
        let d2 = if pb[2].abs() > EPS_GUARD {
            s / (pb[2] * pb[2])
        } else {
            0.0
        };
        let vars = [ctx.layout.var_of(self.a, 2), ctx.layout.var_of(self.b, 2)];
        fill_block(out, &vars, &[d1, d2]);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

#[cfg(test)]
mod tests {
    use super::{EqualCurvature, EqualLength, EqualRadius};
    use crate::constraint::Constraint;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn equal_length_normal_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 3.0, 4.0]),
            (id[1], 4, &[1.0, 1.0, 4.0, 5.0]),
        ]);
        let con = EqualLength::new(id[0], id[1]);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn equal_length_boundary_unequal_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 3.0, 4.0]),
            (id[1], 4, &[0.0, 0.0, 1.0, 0.0]),
        ]);
        let con = EqualLength::new(id[0], id[1]);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 4.0));
        fd_check(&con, &c);
    }

    #[test]
    fn equal_length_missing_line_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 4, &[0.0, 0.0, 1.0, 0.0])]);
        let con = EqualLength::new(id[0], id[1]);
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn equal_radius_normal_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 2.0]), (id[1], 3, &[5.0, 5.0, 2.0])]);
        let con = EqualRadius::new(id[0], id[1]);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn equal_radius_boundary_unequal() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 2.0]), (id[1], 3, &[5.0, 5.0, 3.0])]);
        let con = EqualRadius::new(id[0], id[1]);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], -1.0));
    }

    #[test]
    fn equal_curvature_normal_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 2.0]), (id[1], 3, &[5.0, 5.0, 2.0])]);
        let con = EqualCurvature::new(id[0], id[1]);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn equal_curvature_zero_radius_stays_finite_boundary() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 0.0]), (id[1], 3, &[5.0, 5.0, 2.0])]);
        let con = EqualCurvature::new(id[0], id[1]);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0].is_finite());
        let mut block = ogcs_autodiff::JacobianBlock::default();
        con.jacobian(&c.eval(), &mut block).unwrap();
        assert!(block.values.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn equal_curvature_missing_circle_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 1.0])]);
        let con = EqualCurvature::new(id[0], id[1]);
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }
}
