// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/coincident.rs
// Назначение: совпадение двух точек в 3D — три невязки.
// Purpose   : coincidence of two 3D points — three residuals.
//
// Математика: MATH.md §5 — Coincident3: p − q, 3 уравнения, 3 DOF.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result};

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{col_of, collect_vars, put_jac, read_vec3, zero_values};

/// Совпадение двух точек: `p_a − p_b = 0`. Три невязки, снимают 3 DOF.
/// Coincidence of two points: `p_a − p_b = 0`. Three residuals, removes 3 DOF.
///
/// # Математика / Math
/// `MATH.md` §5: невязка `p − q`; производные `∂p = I₃`, `∂q = −I₃`.
/// `MATH.md` §5: residual `p − q`; derivatives `∂p = I₃`, `∂q = −I₃`.
///
/// # Единицы / Units
/// Внутренние безразмерные; невязка уже в единицах длины.
/// Dimensionless internal; the residual is already in length units.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение длины выходного среза.
/// `InvalidModel` — output slice length mismatch.
pub struct Coincident3 {
    /// Первая точка. / The first point.
    pub a: EntityId,
    /// Вторая точка. / The second point.
    pub b: EntityId,
    /// Кэш списка сущностей для `entities()`. / Cached entity list for `entities()`.
    ents: [EntityId; 2],
}

impl Coincident3 {
    /// Создаёт ограничение совпадения. / Creates a coincidence constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self { a, b, ents: [a, b] }
    }
}

impl Constraint for Coincident3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Coincident3
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        3
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 3 {
            return Err(ogcs_core::Error::InvalidModel("coincident3: out too short"));
        }
        let pa = read_vec3(ctx, self.a);
        let pb = read_vec3(ctx, self.b);
        let r = pa - pb;
        out[0] = r.x;
        out[1] = r.y;
        out[2] = r.z;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let vars = collect_vars(ctx, &[(self.a, 3), (self.b, 3)]);
        let ncols = vars.len();
        let mut values = zero_values(3, ncols);
        // ∂r_i/∂a_i = 1, ∂r_i/∂b_i = −1. / ∂r_i/∂a_i = 1, ∂r_i/∂b_i = −1.
        for i in 0..3usize {
            if let Some(ca) = col_of(&vars, ctx, self.a, i) {
                put_jac(&mut values, i, ca, 1.0)?;
            }
            if let Some(cb) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, i, cb, -1.0)?;
            }
        }
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        3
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
        let a = crate::testutil::eid_at(0);
        let b = crate::testutil::eid_at(1);
        let c = Coincident3::new(a, b);
        assert_eq!(c.arity(), 2);
        assert_eq!(c.residual_count(), 3);
        assert_eq!(c.dof_removed(), 3);
        assert_eq!(c.entities().len(), 2);
    }
}
