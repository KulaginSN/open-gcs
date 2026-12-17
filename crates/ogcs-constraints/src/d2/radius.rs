// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/radius.rs
// Назначение: размеры радиуса и диаметра окружности.
// Purpose   : circle radius and diameter dimensions.
//
// Математика: MATH.md §4 (Radius: R−d; Diameter: 2R−d, 1 ур.)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, geometry, autodiff.

use crate::constraint::{fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::d2::distance::Value;
use crate::formulation::{need_params, put, safe_scale};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, SmallVec};

/// Индекс параметра радиуса окружности. / Index of the circle radius parameter.
const RADIUS_IDX: usize = 2;

/// Радиус окружности: `R − d`, 1 невязка.
/// Circle radius: `R − d`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂R = 1`. / `MATH.md` §4: the same derivative.
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая окружность; `InvalidModel` — несматериализованное значение.
/// `DanglingRef` — missing circle; `InvalidModel` — unmaterialized value.
pub struct Radius {
    /// Окружность. / The circle.
    pub circle: EntityId,
    /// Значение радиуса. / The radius value.
    pub value: Value,
    ents: SmallVec<EntityId, 1>,
}

impl Radius {
    /// Создаёт размер радиуса. / Creates a radius dimension.
    pub fn new(circle: EntityId, value: Value) -> Self {
        Self {
            circle,
            value,
            ents: SmallVec::from_slice(&[circle]),
        }
    }
}

impl Constraint for Radius {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Radius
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
        1
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        1
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let p = need_params(ctx, self.circle, 3)?;
        let r = p[RADIUS_IDX] - self.value.resolve()?;
        put(out, 0, r / safe_scale(ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        need_params(ctx, self.circle, 3)?;
        self.value.resolve()?;
        let vars = [ctx.layout.var_of(self.circle, RADIUS_IDX)];
        fill_block(out, &vars, &[1.0 / safe_scale(ctx.scale)]);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

/// Диаметр окружности: `2R − d`, 1 невязка.
/// Circle diameter: `2R − d`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂R = 2`. / `MATH.md` §4: the same derivative.
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая окружность; `InvalidModel` — несматериализованное значение.
/// `DanglingRef` — missing circle; `InvalidModel` — unmaterialized value.
pub struct Diameter {
    /// Окружность. / The circle.
    pub circle: EntityId,
    /// Значение диаметра. / The diameter value.
    pub value: Value,
    ents: SmallVec<EntityId, 1>,
}

impl Diameter {
    /// Создаёт размер диаметра. / Creates a diameter dimension.
    pub fn new(circle: EntityId, value: Value) -> Self {
        Self {
            circle,
            value,
            ents: SmallVec::from_slice(&[circle]),
        }
    }
}

impl Constraint for Diameter {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Diameter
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
        1
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        1
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let p = need_params(ctx, self.circle, 3)?;
        let r = 2.0 * p[RADIUS_IDX] - self.value.resolve()?;
        put(out, 0, r / safe_scale(ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        need_params(ctx, self.circle, 3)?;
        self.value.resolve()?;
        let vars = [ctx.layout.var_of(self.circle, RADIUS_IDX)];
        fill_block(out, &vars, &[2.0 / safe_scale(ctx.scale)]);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

#[cfg(test)]
mod tests {
    use super::{Diameter, Radius};
    use crate::constraint::Constraint;
    use crate::d2::distance::Value;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn radius_normal_exact_value_zero() {
        let id = eids(1);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 2.5])]);
        let con = Radius::new(id[0], Value::Const(2.5));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert_eq!(con.dof_removed(), 1);
        fd_check(&con, &c);
    }

    #[test]
    fn radius_boundary_zero_and_fd() {
        let id = eids(1);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 0.0])]);
        let con = Radius::new(id[0], Value::Const(1.0));
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], -1.0));
        fd_check(&con, &c);
    }

    #[test]
    fn radius_missing_circle_errors() {
        let id = eids(1);
        let c = ctx(&[]);
        let con = Radius::new(id[0], Value::Const(1.0));
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn diameter_normal_and_fd() {
        let id = eids(1);
        let c = ctx(&[(id[0], 3, &[1.0, 1.0, 2.0])]);
        let con = Diameter::new(id[0], Value::Const(4.0));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn diameter_boundary_mismatch() {
        let id = eids(1);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 2.0])]);
        let con = Diameter::new(id[0], Value::Const(5.0));
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], -1.0));
    }
}
