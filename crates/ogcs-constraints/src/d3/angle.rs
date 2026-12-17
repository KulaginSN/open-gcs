// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/angle.rs
// Назначение: угол между двумя направлениями через atan2.
// Purpose   : the angle between two directions via atan2.
//
// Математика: MATH.md §3, §5 — Angle3: atan2(|â×b̂|, â·b̂) − θ; производная угла.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result, EPS_GUARD};
use ogcs_math::{wrap_pi, Vec3};

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::d2::distance::Value;
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    col_of, collect_vars, dir_chart, dir_dphi, dir_dtheta, put_jac, read_dir2, zero_values,
};

/// Угол между направлениями: `wrap_pi(atan2(|â×b̂|, â·b̂) − θ)`. Одна невязка.
/// Angle between directions: `wrap_pi(atan2(|â×b̂|, â·b̂) − θ)`. One residual.
///
/// # Математика / Math
/// `MATH.md` §3, §5: угол через `atan2`, не через `arccos` (у `acos`
/// бесконечная производная у 0 и π). Производная: при `k = â×b̂`, `c = |k|`,
/// `t = â·b̂` выполняется `∂φ/∂â = (t·â − b̂)/c`, `∂φ/∂b̂ = (t·b̂ − â)/c`.
/// `MATH.md` §3, §5: the angle uses `atan2`, not `arccos` (whose derivative is
/// infinite at 0 and π). Derivative: with `k = â×b̂`, `c = |k|`, `t = â·b̂`,
/// one has `∂φ/∂â = (t·â − b̂)/c`, `∂φ/∂b̂ = (t·b̂ − â)/c`.
///
/// # Единицы / Units
/// Углы в радианах; невязка приводится к длине плечом `L_char = 1`.
/// Angles in radians; the residual is turned into a length with arm `L_char = 1`.
///
/// # Вырождения / Degeneracies
/// `|â×b̂| → 0` (оси почти параллельны) → `Degeneracy::NearSingular`.
/// `|â×b̂| → 0` (nearly parallel axes) → `Degeneracy::NearSingular`.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short slice.
pub struct Angle3 {
    /// Первое направление. / The first direction.
    pub a: EntityId,
    /// Второе направление. / The second direction.
    pub b: EntityId,
    /// Целевой угол. / The target angle.
    pub value: Value,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Angle3 {
    /// Создаёт ограничение угла. / Creates an angle constraint.
    pub fn new(a: EntityId, b: EntityId, value: Value) -> Self {
        Self {
            a,
            b,
            value,
            ents: [a, b],
        }
    }
}

impl Constraint for Angle3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Angle3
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
            return Err(ogcs_core::Error::InvalidModel("angle3: out too short"));
        }
        let pa = read_dir2(ctx, self.a);
        let pb = read_dir2(ctx, self.b);
        let a = dir_chart(pa.0, pa.1);
        let b = dir_chart(pb.0, pb.1);
        let target = self.value.resolve()?;
        let phi = (a.cross(b)).norm().atan2(a.dot(b));
        out[0] = wrap_pi(phi - target);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let pa = read_dir2(ctx, self.a);
        let pb = read_dir2(ctx, self.b);
        let a = dir_chart(pa.0, pa.1);
        let b = dir_chart(pb.0, pb.1);
        let k = a.cross(b);
        let c = k.norm();
        let t = a.dot(b);
        let vars = collect_vars(ctx, &[(self.a, 2), (self.b, 2)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        // Градиенты угла по единичным направлениям (при c > 0).
        // Angle gradients w.r.t. the unit directions (for c > 0).
        if c > EPS_GUARD {
            let ga: Vec3 = (a * t - b) * (1.0 / c);
            let gb: Vec3 = (b * t - a) * (1.0 / c);
            let at = dir_dtheta(pa.0, pa.1);
            let ap = dir_dphi(pa.0, pa.1);
            let bt = dir_dtheta(pb.0, pb.1);
            let bp = dir_dphi(pb.0, pb.1);
            if let Some(col) = col_of(&vars, ctx, self.a, 0) {
                put_jac(&mut values, 0, col, ga.dot(at))?;
            }
            if let Some(col) = col_of(&vars, ctx, self.a, 1) {
                put_jac(&mut values, 0, col, ga.dot(ap))?;
            }
            if let Some(col) = col_of(&vars, ctx, self.b, 0) {
                put_jac(&mut values, 0, col, gb.dot(bt))?;
            }
            if let Some(col) = col_of(&vars, ctx, self.b, 1) {
                put_jac(&mut values, 0, col, gb.dot(bp))?;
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
        let pa = read_dir2(ctx, self.a);
        let pb = read_dir2(ctx, self.b);
        let a = dir_chart(pa.0, pa.1);
        let b = dir_chart(pb.0, pb.1);
        let c = a.cross(b).norm();
        let eps = ctx.tol.angular;
        if c < eps {
            return Some(Degeneracy::NearSingular {
                cond: 1.0 / c.max(EPS_GUARD),
            });
        }
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        Some(AnalyticPattern::DistanceAngle)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arity_and_dof() {
        let c = Angle3::new(
            crate::testutil::eid_at(0),
            crate::testutil::eid_at(1),
            Value::Const(0.5),
        );
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }
}
