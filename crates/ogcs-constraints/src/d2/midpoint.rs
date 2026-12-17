// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/midpoint.rs
// Назначение: точка — середина отрезка между двумя точками.
// Purpose   : a point is the midpoint of two other points.
//
// Математика: MATH.md §4 (Midpoint: m−(a+b)/2, 2 ур., ∂m=I, ∂a=∂b=−½I)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::formulation::{need_params, p2, put, safe_scale};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, SmallVec};

/// Середина: `m − (a+b)/2`, 2 невязки, снимает 2 DOF.
/// Midpoint: `m − (a+b)/2`, 2 residuals, removes 2 DOF.
///
/// # Математика / Math
/// `MATH.md` §4: `∂m = I`, `∂a = ∂b = −½I`. / `MATH.md` §4: the same derivatives.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей точки. / `DanglingRef` for a missing point.
pub struct Midpoint2 {
    /// Точка-середина. / The midpoint.
    pub m: EntityId,
    /// Первый конец. / The first endpoint.
    pub a: EntityId,
    /// Второй конец. / The second endpoint.
    pub b: EntityId,
    ents: SmallVec<EntityId, 3>,
}

impl Midpoint2 {
    /// Создаёт ограничение середины. / Creates a midpoint constraint.
    pub fn new(m: EntityId, a: EntityId, b: EntityId) -> Self {
        Self {
            m,
            a,
            b,
            ents: SmallVec::from_slice(&[m, a, b]),
        }
    }
}

impl Constraint for Midpoint2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Midpoint
    }
    fn arity(&self) -> usize {
        3
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        2
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let pm = need_params(ctx, self.m, 2)?;
        let pa = need_params(ctx, self.a, 2)?;
        let pb = need_params(ctx, self.b, 2)?;
        let d = p2(pm) - (p2(pa) + p2(pb)) * 0.5;
        let s = safe_scale(ctx.scale);
        put(out, 0, d.x / s)?;
        put(out, 1, d.y / s)
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        need_params(ctx, self.m, 2)?;
        need_params(ctx, self.a, 2)?;
        need_params(ctx, self.b, 2)?;
        let s = safe_scale(ctx.scale);
        let mut vars = entity_vars(ctx.layout, self.m, 2);
        vars.extend(entity_vars(ctx.layout, self.a, 2));
        vars.extend(entity_vars(ctx.layout, self.b, 2));
        let h = 0.5 / s;
        let vals = [
            1.0 / s,
            0.0,
            -h,
            0.0,
            -h,
            0.0, //
            0.0,
            1.0 / s,
            0.0,
            -h,
            0.0,
            -h,
        ];
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        2
    }
}

#[cfg(test)]
mod tests {
    use super::Midpoint2;
    use crate::constraint::Constraint;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn midpoint2_normal_exact_midpoint_zero() {
        let id = eids(3);
        let c = ctx(&[
            (id[0], 2, &[2.0, 1.0]),
            (id[1], 2, &[0.0, 0.0]),
            (id[2], 2, &[4.0, 2.0]),
        ]);
        let con = Midpoint2::new(id[0], id[1], id[2]);
        let mut r = [9.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert!(close(r[1], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn midpoint2_boundary_offset_and_fd() {
        let id = eids(3);
        let c = ctx(&[
            (id[0], 2, &[1.0, 1.0]),
            (id[1], 2, &[0.0, 0.0]),
            (id[2], 2, &[4.0, 2.0]),
        ]);
        let con = Midpoint2::new(id[0], id[1], id[2]);
        let mut r = [0.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], -1.0));
        assert!(close(r[1], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn midpoint2_missing_endpoint_errors() {
        let id = eids(3);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[1.0, 1.0])]);
        let con = Midpoint2::new(id[0], id[1], id[2]);
        let mut r = [0.0; 2];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }
}
