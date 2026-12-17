// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/parallel.rs
// Назначение: параллельность двух направлений — две невязки через базис дополнения.
// Purpose   : parallelism of two directions — two residuals via the complement basis.
//
// Математика: MATH.md §5 — Parallel3: e₁·b̂, e₂·b̂ (2 уравнения, 2 DOF); D-013.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result};
use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    col_of, collect_vars, complement_basis, dir_chart, dir_dphi, dir_dtheta, put_jac, read_dir2,
    zero_values,
};

/// Параллельность двух направлений. Две невязки, снимают 2 DOF.
/// Parallelism of two directions. Two residuals, removes 2 DOF.
///
/// # Математика / Math
/// `MATH.md` §5, D-013: `{e₁,e₂}` — ортонормированное дополнение к `â`;
/// невязки `e₁·b̂`, `e₂·b̂`. Базис фиксируется на итерации, производные по
/// `eᵢ` не учитываются.
/// `MATH.md` §5, D-013: `{e₁,e₂}` is the orthonormal complement of `â`;
/// residuals are `e₁·b̂`, `e₂·b̂`. The basis is frozen per iteration; derivatives
/// with respect to `eᵢ` are not included.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short slice.
pub struct Parallel3 {
    /// Первое направление (база). / The first direction (reference).
    pub a: EntityId,
    /// Второе направление. / The second direction.
    pub b: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Parallel3 {
    /// Создаёт ограничение. / Creates the constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self { a, b, ents: [a, b] }
    }
}

impl Constraint for Parallel3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Parallel3
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        2
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 2 {
            return Err(ogcs_core::Error::InvalidModel("parallel3: out too short"));
        }
        let pa = read_dir2(ctx, self.a);
        let pb = read_dir2(ctx, self.b);
        let a = dir_chart(pa.0, pa.1);
        let b = dir_chart(pb.0, pb.1);
        let (e1, e2) = complement_basis(a);
        out[0] = e1.dot(b);
        out[1] = e2.dot(b);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let pa = read_dir2(ctx, self.a);
        let pb = read_dir2(ctx, self.b);
        let a = dir_chart(pa.0, pa.1);
        let _b = dir_chart(pb.0, pb.1);
        let (e1, e2) = complement_basis(a);
        // Производные только по параметрам b (база e₁,e₂ заморожена).
        // Derivatives only w.r.t. b's parameters (the basis e₁,e₂ is frozen).
        let bt = dir_dtheta(pb.0, pb.1);
        let bp = dir_dphi(pb.0, pb.1);
        let vars = collect_vars(ctx, &[(self.b, 2)]);
        let ncols = vars.len();
        let mut values = zero_values(2, ncols);
        if let Some(c0) = col_of(&vars, ctx, self.b, 0) {
            put_jac(&mut values, 0, c0, e1.dot(bt))?;
            put_jac(&mut values, 1, c0, e2.dot(bt))?;
        }
        if let Some(c1) = col_of(&vars, ctx, self.b, 1) {
            put_jac(&mut values, 0, c1, e1.dot(bp))?;
            put_jac(&mut values, 1, c1, e2.dot(bp))?;
        }
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        2
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        Some(AnalyticPattern::AxisAlign)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arity_and_dof() {
        let c = Parallel3::new(crate::testutil::eid_at(0), crate::testutil::eid_at(1));
        assert_eq!(c.residual_count(), 2);
        assert_eq!(c.dof_removed(), 2);
    }
}
