// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/reference.rs
// Назначение: справочные (ведомые) размеры — значение вычисляется, в систему не входит.
// Purpose   : driven (reference) dimensions — the value is computed, not enforced.
//
// Математика: MATH.md §6 — справочное: dof_removed = 0, в систему не входит.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result};

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;

/// Справочный (ведомый) размер: обёртка над ограничением, не снимающая DOF.
/// A driven (reference) dimension: a wrapper over a constraint that removes no DOF.
///
/// # Математика / Math
/// `MATH.md` §6: «справочное: `dof_removed = 0`, значение вычисляется, в систему
/// не входит». Невязки и якобиан делегируются внутреннему ограничению, но
/// решатель исключает ведомые строки по `is_driven`.
/// `MATH.md` §6: the residuals and Jacobian are delegated to the inner
/// constraint, while the solver drops driven rows via `is_driven`.
///
/// # Единицы / Units
/// `measured` — в единицах внутреннего ограничения.
/// `measured` is in the inner constraint's units.
///
/// # Ошибки / Errors
/// Ошибки внутреннего ограничения пробрасываются.
/// Inner-constraint errors are propagated.
pub struct DrivenDimension {
    /// Внутреннее ограничение. / The inner constraint.
    pub inner: Box<dyn Constraint>,
    /// Измеренное значение (для отображения). / The measured value (for display).
    pub measured: f64,
}

impl Constraint for DrivenDimension {
    fn kind(&self) -> ConstraintKind {
        self.inner.kind()
    }

    fn arity(&self) -> usize {
        self.inner.arity()
    }

    fn entities(&self) -> &[EntityId] {
        self.inner.entities()
    }

    fn residual_count(&self) -> usize {
        self.inner.residual_count()
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        self.inner.residuals(ctx, out)
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        self.inner.jacobian(ctx, out)
    }

    fn dof_removed(&self) -> usize {
        0
    }

    fn scale(&self, ctx: &EvalCtx) -> f64 {
        self.inner.scale(ctx)
    }

    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy> {
        self.inner.degeneracy(ctx)
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }

    fn is_driven(&self) -> bool {
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Минимальная заглушка ограничения для тестов обёрток.
    /// A minimal constraint stub for wrapper tests.
    struct Stub;

    impl Constraint for Stub {
        fn kind(&self) -> ConstraintKind {
            ConstraintKind::Equation
        }

        fn arity(&self) -> usize {
            2
        }

        fn entities(&self) -> &[EntityId] {
            &[]
        }

        fn residual_count(&self) -> usize {
            1
        }

        fn residuals(&self, _ctx: &EvalCtx, _out: &mut [f64]) -> Result<()> {
            Ok(())
        }

        fn jacobian(&self, _ctx: &EvalCtx, _out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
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

    #[test]
    fn driven_removes_no_dof_and_is_driven() {
        let d = DrivenDimension {
            inner: Box::new(Stub),
            measured: 40.0,
        };
        assert_eq!(d.dof_removed(), 0);
        assert!(d.is_driven());
        assert_eq!(d.residual_count(), 1);
        assert_eq!(d.arity(), 2);
    }

    #[test]
    fn driven_measured_is_stored() {
        let d = DrivenDimension {
            inner: Box::new(Stub),
            measured: 12.5,
        };
        assert!((d.measured - 12.5).abs() < f64::EPSILON);
    }
}
