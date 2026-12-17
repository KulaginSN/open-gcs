// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/symmetric.rs
// Назначение: симметрия двух точек относительно оси в 2D.
// Purpose   : 2D symmetry of two points about an axis.
//
// Математика: MATH.md §4 (Symmetric: cross(û,(p+q)/2−a), dot(û,q−p)/|q−p|, 2 ур.)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::formulation::{
    line2_dir, line_chain, need_params, p2, put, safe_scale, scale_residual, ResidualKind,
};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, SmallVec, EPS_GUARD};
use ogcs_math::Vec2;

/// Симметрия точек `a`, `b` относительно оси: 2 невязки, снимает 2 DOF.
/// Symmetry of points `a`, `b` about an axis: 2 residuals, removes 2 DOF.
///
/// # Математика / Math
/// `MATH.md` §4: середина на оси — `cross(û, (p+q)/2 − a)`; перпендикулярность
/// связывающего отрезка оси — `dot(û, q−p)/|q−p|`.
/// `MATH.md` §4: the midpoint lies on the axis; the connecting segment is
/// perpendicular to it.
///
/// # Вырождения / Degeneracies
/// Совпадающие точки: вторая невязка и её градиент полагаются нулевыми.
/// Coincident points: the second residual and its gradient are set to zero.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей сущности. / `DanglingRef` for a missing entity.
pub struct Symmetric2 {
    /// Первая точка. / The first point.
    pub a: EntityId,
    /// Вторая точка. / The second point.
    pub b: EntityId,
    /// Ось симметрии (прямая). / The symmetry axis (a line).
    pub axis: EntityId,
    ents: SmallVec<EntityId, 3>,
}

impl Symmetric2 {
    /// Создаёт симметрию. / Creates a symmetry constraint.
    pub fn new(a: EntityId, b: EntityId, axis: EntityId) -> Self {
        Self {
            a,
            b,
            axis,
            ents: SmallVec::from_slice(&[a, b, axis]),
        }
    }
}

impl Constraint for Symmetric2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Symmetric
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
        let pa = need_params(ctx, self.a, 2)?;
        let pb = need_params(ctx, self.b, 2)?;
        let pl = need_params(ctx, self.axis, 4)?;
        let p = p2(pa);
        let q = p2(pb);
        let u = line2_dir(pl);
        let o = Vec2 { x: pl[0], y: pl[1] };
        let mid = (p + q) * 0.5;
        let w = q - p;
        let l = w.norm();
        let r2 = if l > EPS_GUARD { u.dot(w) / l } else { 0.0 };
        put(
            out,
            0,
            scale_residual(u.cross(mid - o), ResidualKind::Length, ctx.scale),
        )?;
        put(out, 1, scale_residual(r2, ResidualKind::Angle, ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 2)?;
        let pb = need_params(ctx, self.b, 2)?;
        let pl = need_params(ctx, self.axis, 4)?;
        let p = p2(pa);
        let q = p2(pb);
        let u = line2_dir(pl);
        let o = Vec2 { x: pl[0], y: pl[1] };
        let mid = (p + q) * 0.5;
        let w = q - p;
        let l = w.norm();
        let s = safe_scale(ctx.scale);
        let mut vars = entity_vars(ctx.layout, self.a, 2);
        vars.extend(entity_vars(ctx.layout, self.b, 2));
        vars.extend(entity_vars(ctx.layout, self.axis, 4));
        // Строка 0: r = cross(û, mid−o); ∂p = ∂q = ½perp(û); ∂o = −perp(û);
        // поверх прямой части действует цепное правило по û.
        // Row 0: ∂p = ∂q = ½perp(û); ∂o = −perp(û); the chain rule over û is added
        // on top of the direct part.
        let gp = u.perp() * (1.0 / s);
        let mut vals: Vec<f64> = vec![gp.x * 0.5, gp.y * 0.5, gp.x * 0.5, gp.y * 0.5];
        let mut ch0 = line_chain((mid - o).perp() * (-1.0 / s), pl);
        if let Some(v) = ch0.get_mut(0) {
            *v -= gp.x;
        }
        if let Some(v) = ch0.get_mut(1) {
            *v -= gp.y;
        }
        vals.extend_from_slice(&ch0);

        // Строка 1: r = û·ŵ; ∂û = ŵᵀ; ∂w = (û − (û·ŵ)ŵ)/l; ∂p = −∂w, ∂q = ∂w.
        // Row 1: ∂û = ŵᵀ; ∂w = (û − (û·ŵ)ŵ)/l; ∂p = −∂w, ∂q = ∂w.
        if l > EPS_GUARD {
            let wh = w * (1.0 / l);
            let gw = (u - wh * u.dot(wh)) * (s / l);
            vals.extend_from_slice(&[-gw.x, -gw.y, gw.x, gw.y]);
            vals.extend_from_slice(&line_chain(wh * s, pl));
        } else {
            vals.extend_from_slice(&[0.0; 8]);
        }
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        2
    }
}

#[cfg(test)]
mod tests {
    use super::Symmetric2;
    use crate::constraint::Constraint;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn symmetric2_normal_mirror_points_zero() {
        let id = eids(3);
        let c = ctx(&[
            (id[0], 2, &[1.0, 2.0]),
            (id[1], 2, &[-1.0, 2.0]),
            (id[2], 4, &[0.0, 0.0, 0.0, 3.0]),
        ]);
        let con = Symmetric2::new(id[0], id[1], id[2]);
        let mut r = [9.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert!(close(r[1], 0.0));
        assert_eq!(con.dof_removed(), 2);
        fd_check(&con, &c);
    }

    #[test]
    fn symmetric2_boundary_broken_and_fd() {
        let id = eids(3);
        let c = ctx(&[
            (id[0], 2, &[2.0, 1.0]),
            (id[1], 2, &[-1.0, 3.0]),
            (id[2], 4, &[0.0, 0.0, 0.0, 3.0]),
        ]);
        let con = Symmetric2::new(id[0], id[1], id[2]);
        fd_check(&con, &c);
    }

    #[test]
    fn symmetric2_coincident_points_stay_finite() {
        let id = eids(3);
        let c = ctx(&[
            (id[0], 2, &[1.0, 1.0]),
            (id[1], 2, &[1.0, 1.0]),
            (id[2], 4, &[0.0, 0.0, 0.0, 3.0]),
        ]);
        let con = Symmetric2::new(id[0], id[1], id[2]);
        let mut r = [0.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r.iter().all(|v| v.is_finite()));
        let mut block = ogcs_autodiff::JacobianBlock::default();
        con.jacobian(&c.eval(), &mut block).unwrap();
        assert!(block.values.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn symmetric2_missing_axis_errors() {
        let id = eids(3);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[1.0, 1.0])]);
        let con = Symmetric2::new(id[0], id[1], id[2]);
        let mut r = [0.0; 2];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }
}
