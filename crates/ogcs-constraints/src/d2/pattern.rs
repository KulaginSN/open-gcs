// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/pattern.rs
// Назначение: декларативные генераторы линейного и кругового паттернов.
// Purpose   : declarative generators for linear and circular patterns.
//
// Математика: MATH.md §4 — LinearPattern/CircularPattern: 2 невязки на копию.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result};

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::d2::distance::Value;
use crate::degeneracy::Degeneracy;

/// Линейный паттерн: генератор копий `pᵢ = p₀ + i·h·û`.
/// A linear pattern: the copy generator `pᵢ = p₀ + i·h·û`.
///
/// # Математика / Math
/// `MATH.md` §4: невязки копий `pᵢ − p₀ − i·h·û` (2 на копию) создаёт уровень
/// модели при развёртке паттерна. Замороженный состав полей не содержит
/// ссылок на копии, поэтому на уровне каталога ограничение декларативное:
/// оно несёт метаданные генератора и не добавляет уравнений.
/// `MATH.md` §4: the copy residuals `pᵢ − p₀ − i·h·û` (two per copy) are created
/// by the model layer when the pattern is expanded. The frozen field layout has
/// no references to the copies, so at the catalog level the constraint is
/// declarative: it carries the generator metadata and adds no equations.
///
/// # Единицы / Units
/// Шаг — внутренние безразмерные единицы длины.
/// The step is in dimensionless internal length units.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
pub struct LinearPattern {
    /// Базовая сущность. / The base entity.
    pub base: EntityId,
    /// Число копий. / The number of copies.
    pub count: u16,
    /// Шаг паттерна. / The pattern step.
    pub step: Value,
    /// Направление (точка-ориентир). / The direction (a reference point).
    pub dir: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl LinearPattern {
    /// Создаёт генератор паттерна. / Creates a pattern generator.
    pub fn new(base: EntityId, count: u16, step: Value, dir: EntityId) -> Self {
        Self {
            base,
            count,
            step,
            dir,
            ents: [base, dir],
        }
    }
}

impl Constraint for LinearPattern {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::LinearPattern
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    /// Декларативный генератор: уравнения создают развёрнутые копии.
    /// A declarative generator: the expanded copies provide the equations.
    fn residual_count(&self) -> usize {
        0
    }

    fn residuals(&self, _ctx: &EvalCtx, _out: &mut [f64]) -> Result<()> {
        Ok(())
    }

    fn jacobian(&self, _ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        out.row0 = 0;
        out.vars.clear();
        out.values.clear();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        0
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

/// Круговой паттерн: генератор копий `pᵢ = c + Rot(iΔθ)(p₀ − c)`.
/// A circular pattern: the copy generator `pᵢ = c + Rot(iΔθ)(p₀ − c)`.
///
/// # Математика / Math
/// `MATH.md` §4: невязки копий (2 на копию) создаёт уровень модели при
/// развёртке; на уровне каталога ограничение декларативное.
/// `MATH.md` §4: the copy residuals (two per copy) are created by the model
/// layer during expansion; at the catalog level the constraint is declarative.
///
/// # Единицы / Units
/// Угол — радианы. / The angle is in radians.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
pub struct CircularPattern {
    /// Базовая сущность. / The base entity.
    pub base: EntityId,
    /// Центр паттерна. / The pattern centre.
    pub center: EntityId,
    /// Число копий. / The number of copies.
    pub count: u16,
    /// Угловой шаг. / The angular step.
    pub angle: Value,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl CircularPattern {
    /// Создаёт генератор паттерна. / Creates a pattern generator.
    pub fn new(base: EntityId, center: EntityId, count: u16, angle: Value) -> Self {
        Self {
            base,
            center,
            count,
            angle,
            ents: [base, center],
        }
    }
}

impl Constraint for CircularPattern {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::CircularPattern
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    /// Декларативный генератор: уравнения создают развёрнутые копии.
    /// A declarative generator: the expanded copies provide the equations.
    fn residual_count(&self) -> usize {
        0
    }

    fn residuals(&self, _ctx: &EvalCtx, _out: &mut [f64]) -> Result<()> {
        Ok(())
    }

    fn jacobian(&self, _ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        out.row0 = 0;
        out.vars.clear();
        out.values.clear();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        0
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
    fn linear_pattern_is_declarative() {
        let p = LinearPattern::new(
            crate::testutil::eid_at(0),
            4,
            Value::Const(10.0),
            crate::testutil::eid_at(1),
        );
        assert_eq!(p.residual_count(), 0);
        assert_eq!(p.dof_removed(), 0);
        assert_eq!(p.arity(), 2);
        assert_eq!(p.count, 4);
    }

    #[test]
    fn circular_pattern_is_declarative() {
        let p = CircularPattern::new(
            crate::testutil::eid_at(0),
            crate::testutil::eid_at(1),
            6,
            Value::Const(1.0),
        );
        assert_eq!(p.residual_count(), 0);
        assert_eq!(p.dof_removed(), 0);
        assert_eq!(p.arity(), 2);
        assert_eq!(p.count, 6);
    }
}
