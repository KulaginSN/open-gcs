// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/soft.rs
// Назначение: мягкие ограничения — взвешенные невязки в МНК.
// Purpose   : soft constraints — weighted residuals in the least squares.
//
// Математика: MATH.md §6 — мягкое: добавить `w·r` в вектор невязок.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result};

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;

/// Мягкое ограничение: взвешенная невязка, приоритет ниже жёстких.
/// A soft constraint: a weighted residual, lower priority than hard ones.
///
/// # Математика / Math
/// `MATH.md` §6: «мягкое: добавить `w·r` в вектор невязок (взвешенный МНК)».
/// Невязки и якобиан внутреннего ограничения умножаются на `weight`;
/// `dof_removed = 0` — мягкая цель не снимает степени свободы жёстко.
/// Приоритеты лексикографические: жёсткие > мягкие > «держаться на месте».
/// `MATH.md` §6: the inner residuals and Jacobian are multiplied by `weight`;
/// `dof_removed = 0`. Priorities are lexicographic: hard > soft > stay-in-place.
///
/// # Единицы / Units
/// `weight` безразмерный. / `weight` is dimensionless.
///
/// # Ошибки / Errors
/// Ошибки внутреннего ограничения пробрасываются.
/// Inner-constraint errors are propagated.
pub struct Soft {
    /// Внутреннее ограничение. / The inner constraint.
    pub inner: Box<dyn Constraint>,
    /// Вес в МНК. / The least-squares weight.
    pub weight: f64,
    /// Лексикографический приоритет (меньше — выше).
    /// Lexicographic priority (lower is higher).
    pub priority: u8,
}

impl Constraint for Soft {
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
        self.inner.residuals(ctx, out)?;
        let n = self.inner.residual_count().min(out.len());
        for slot in out.iter_mut().take(n) {
            *slot *= self.weight;
        }
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        self.inner.jacobian(ctx, out)?;
        for v in out.values.iter_mut() {
            *v *= self.weight;
        }
        Ok(())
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
    fn soft_removes_no_dof_and_is_not_driven() {
        let s = Soft {
            inner: Box::new(Stub),
            weight: 0.5,
            priority: 1,
        };
        assert_eq!(s.dof_removed(), 0);
        assert!(!s.is_driven());
        assert_eq!(s.residual_count(), 1);
    }

    #[test]
    fn soft_weight_and_priority_are_stored() {
        let s = Soft {
            inner: Box::new(Stub),
            weight: 2.0,
            priority: 3,
        };
        assert!((s.weight - 2.0).abs() < f64::EPSILON);
        assert_eq!(s.priority, 3);
    }
}
