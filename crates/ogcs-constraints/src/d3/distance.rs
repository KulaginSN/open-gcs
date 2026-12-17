// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/distance.rs
// Назначение: расстояние между двумя точками в 3D.
// Purpose   : distance between two 3D points.
//
// Математика: MATH.md §3, §5 — Distance3: |p−q| − d, одна невязка, 1 DOF.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result, EPS_GUARD};
use ogcs_math::Vec3;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::d2::distance::Value;
use crate::degeneracy::Degeneracy;
use crate::formulation::{col_of, collect_vars, put_jac, read_vec3, zero_values};

/// Расстояние в 3D: `|p_a − p_b| − d`. Одна невязка, снимает 1 DOF.
/// 3D distance: `|p_a − p_b| − d`. One residual, removes 1 DOF.
///
/// # Математика / Math
/// `MATH.md` §3: линейная форма `|p−q| − d`, не квадрат. Производные
/// `∂p = ŵᵀ`, `∂q = −ŵᵀ`, где `ŵ = (p−q)/|p−q|`.
/// `MATH.md` §3: the linear form `|p−q| − d`, not squared. Derivatives
/// `∂p = ŵᵀ`, `∂q = −ŵᵀ`, with `ŵ = (p−q)/|p−q|`.
///
/// # Единицы / Units
/// Внутренние безразмерные (длина). / Dimensionless internal (length).
///
/// # Вырождения / Degeneracies
/// `|p−q| → 0` → `Degeneracy::ZeroLength`; невязка остаётся конечной.
/// `|p−q| → 0` → `Degeneracy::ZeroLength`; the residual stays finite.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий выходной срез.
/// `InvalidModel` — short output slice.
pub struct Distance3 {
    /// Первая точка. / The first point.
    pub a: EntityId,
    /// Вторая точка. / The second point.
    pub b: EntityId,
    /// Целевое расстояние. / The target distance.
    pub value: Value,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Distance3 {
    /// Создаёт ограничение расстояния. / Creates a distance constraint.
    pub fn new(a: EntityId, b: EntityId, value: Value) -> Self {
        Self {
            a,
            b,
            value,
            ents: [a, b],
        }
    }
}

impl Constraint for Distance3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Distance3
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
        if out.is_empty() {
            return Err(ogcs_core::Error::InvalidModel("distance3: out too short"));
        }
        let pa = read_vec3(ctx, self.a);
        let pb = read_vec3(ctx, self.b);
        let d = self.value.resolve()?;
        out[0] = (pa - pb).norm() - d;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let pa = read_vec3(ctx, self.a);
        let pb = read_vec3(ctx, self.b);
        let diff = pa - pb;
        let len = diff.norm();
        // Единичное направление; при вырождении — нулевой градиент.
        // Unit direction; degenerate case yields a zero gradient.
        let w: Vec3 = if len > EPS_GUARD {
            diff * (1.0 / len)
        } else {
            Vec3 {
                x: 0.0,
                y: 0.0,
                z: 0.0,
            }
        };
        let vars = collect_vars(ctx, &[(self.a, 3), (self.b, 3)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        for i in 0..3usize {
            let gi = match i {
                0 => w.x,
                1 => w.y,
                _ => w.z,
            };
            if let Some(ca) = col_of(&vars, ctx, self.a, i) {
                put_jac(&mut values, 0, ca, gi)?;
            }
            if let Some(cb) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 0, cb, -gi)?;
            }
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

    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy> {
        let pa = read_vec3(ctx, self.a);
        let pb = read_vec3(ctx, self.b);
        let eps = ctx.tol.abs_linear(ctx.scale);
        if (pa - pb).norm() < eps {
            return Some(Degeneracy::ZeroLength { e: self.a });
        }
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        Some(AnalyticPattern::TwoDistances)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arity_and_dof() {
        let c = Distance3::new(
            crate::testutil::eid_at(0),
            crate::testutil::eid_at(1),
            Value::Const(40.0),
        );
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }
}
