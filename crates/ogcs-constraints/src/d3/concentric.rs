// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/concentric.rs
// Назначение: концентричность — совпадение центров двух тел вращения.
// Purpose   : concentricity — coincidence of the centres of two revolute bodies.
//
// Математика: MATH.md §5 — Concentric3: c₁ − c₂, 3 уравнения, 3 DOF.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{col_of, collect_vars, put_jac, read_vec3, zero_values};
use ogcs_core::{EntityId, Result};

/// Концентричность: центры совпадают, `c_a − c_b = 0`.
/// Concentricity: centres coincide, `c_a − c_b = 0`.
///
/// # Математика / Math
/// `MATH.md` §5: невязка `c₁ − c₂`; три уравнения, снимают 3 DOF.
/// `MATH.md` §5: residual `c₁ − c₂`; three equations, removes 3 DOF.
///
/// # Единицы / Units
/// Внутренние безразмерные (длина). / Dimensionless internal (length).
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий выходной срез.
/// `InvalidModel` — short output slice.
pub struct Concentric3 {
    /// Первый центр. / The first centre.
    pub a: EntityId,
    /// Второй центр. / The second centre.
    pub b: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Concentric3 {
    /// Создаёт ограничение. / Creates the constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self { a, b, ents: [a, b] }
    }
}

impl Constraint for Concentric3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Concentric3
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
            return Err(ogcs_core::Error::InvalidModel("concentric3: out too short"));
        }
        let ca = read_vec3(ctx, self.a);
        let cb = read_vec3(ctx, self.b);
        let r = ca - cb;
        out[0] = r.x;
        out[1] = r.y;
        out[2] = r.z;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let vars = collect_vars(ctx, &[(self.a, 3), (self.b, 3)]);
        let ncols = vars.len();
        let mut values = zero_values(3, ncols);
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
        let c = Concentric3::new(crate::testutil::eid_at(0), crate::testutil::eid_at(1));
        assert_eq!(c.residual_count(), 3);
        assert_eq!(c.dof_removed(), 3);
    }
}
