// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/perpendicular.rs
// Назначение: перпендикулярность двух направлений — одна невязка.
// Purpose   : perpendicularity of two directions — a single residual.
//
// Математика: MATH.md §5 — Perpendicular3: â·b̂ (1 уравнение, 1 DOF).
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    col_of, collect_vars, dir_chart, dir_dphi, dir_dtheta, put_jac, read_dir2, zero_values,
};
use ogcs_core::{EntityId, Result};

/// Перпендикулярность: `â·b̂ = 0`. Одна невязка, снимает 1 DOF.
/// Perpendicularity: `â·b̂ = 0`. One residual, removes 1 DOF.
///
/// # Математика / Math
/// `MATH.md` §5: невязка `â·b̂`; производные `∂â = b̂ᵀ`, `∂b̂ = âᵀ`
/// (проецируются на касательные направления карты).
/// `MATH.md` §5: residual `â·b̂`; derivatives `∂â = b̂ᵀ`, `∂b̂ = âᵀ`
/// (projected onto the chart tangent directions).
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short slice.
pub struct Perpendicular3 {
    /// Первое направление. / The first direction.
    pub a: EntityId,
    /// Второе направление. / The second direction.
    pub b: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Perpendicular3 {
    /// Создаёт ограничение. / Creates the constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self { a, b, ents: [a, b] }
    }
}

impl Constraint for Perpendicular3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Perpendicular3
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
        if out.is_empty() {
            return Err(ogcs_core::Error::InvalidModel(
                "perpendicular3: out too short",
            ));
        }
        let pa = read_dir2(ctx, self.a);
        let pb = read_dir2(ctx, self.b);
        let a = dir_chart(pa.0, pa.1);
        let b = dir_chart(pb.0, pb.1);
        out[0] = a.dot(b);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let pa = read_dir2(ctx, self.a);
        let pb = read_dir2(ctx, self.b);
        let a = dir_chart(pa.0, pa.1);
        let b = dir_chart(pb.0, pb.1);
        let at = dir_dtheta(pa.0, pa.1);
        let ap = dir_dphi(pa.0, pa.1);
        let bt = dir_dtheta(pb.0, pb.1);
        let bp = dir_dphi(pb.0, pb.1);
        let vars = collect_vars(ctx, &[(self.a, 2), (self.b, 2)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        // ∂(â·b̂)/∂â = b̂, ∂(â·b̂)/∂b̂ = â. / ∂(â·b̂)/∂â = b̂, ∂(â·b̂)/∂b̂ = â.
        if let Some(c) = col_of(&vars, ctx, self.a, 0) {
            put_jac(&mut values, 0, c, b.dot(at))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.a, 1) {
            put_jac(&mut values, 0, c, b.dot(ap))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.b, 0) {
            put_jac(&mut values, 0, c, a.dot(bt))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.b, 1) {
            put_jac(&mut values, 0, c, a.dot(bp))?;
        }
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        1
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arity_and_dof() {
        let c = Perpendicular3::new(crate::testutil::eid_at(0), crate::testutil::eid_at(1));
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }
}
