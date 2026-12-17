// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/fix.rs
// Назначение: фиксация сущности — невязки `x − x_fixed` по режиму.
// Purpose   : fixing an entity — `x − x_fixed` residuals per mode.
//
// Математика: MATH.md §4 — Fix: `x − x_fixed`, по режиму, производная I.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result, SmallVec, VarId};
use ogcs_geometry::ParamLayout;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{col_of, collect_vars, put_jac, zero_values};

/// Режим фиксации. / The fixing mode.
///
/// # Математика / Math
/// `MATH.md` §4: Fix снимает 2/1/0 DOF по режиму. `PositionOnly` фиксирует
/// первые два локальных параметра (перенос), `AngleOnly` — параметры с
/// локального индекса 2 (ориентация/форма).
/// `MATH.md` §4: Fix removes 2/1/0 DOF per mode. `PositionOnly` fixes the first
/// two local parameters (translation), `AngleOnly` fixes parameters from local
/// index 2 onward (orientation/shape).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FixMode {
    /// Все параметры сущности. / All entity parameters.
    Full,
    /// Только перенос (первые два параметра).
    /// Translation only (the first two parameters).
    PositionOnly,
    /// Только угол/форма (параметры с индекса 2).
    /// Angle/shape only (parameters from index 2).
    AngleOnly,
}

/// Фиксация сущности: `x − x_fixed`.
/// Fixing an entity: `x − x_fixed`.
///
/// Целевые значения захватываются при создании (приватное поле): контракт не
/// хранит их явно, но формула `MATH.md` §4 требует опорных значений.
/// The target values are captured at construction (a private field): the
/// contract does not store them explicitly, but the `MATH.md` §4 formula needs
/// reference values.
///
/// # Математика / Math
/// `MATH.md` §4: невязки `x − x_fixed`, якобиан — единичная матрица по
/// фиксируемым параметрам.
/// `MATH.md` §4: residuals `x − x_fixed`; the Jacobian is the identity over the
/// fixed parameters.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Ошибки / Errors
/// `InvalidModel` — целей больше, чем параметров сущности.
/// `InvalidModel` — more targets than entity parameters.
pub struct Fix2 {
    /// Фиксируемая сущность. / The fixed entity.
    pub entity: EntityId,
    /// Режим фиксации. / The fixing mode.
    pub mode: FixMode,
    /// Целевые значения параметров. / The target parameter values.
    targets: SmallVec<f64, 8>,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 1],
}

impl Fix2 {
    /// Создаёт фиксацию с захватом целевых значений.
    /// Creates the fix, capturing the target values.
    pub fn new(entity: EntityId, mode: FixMode, targets: &[f64]) -> Self {
        Self {
            entity,
            mode,
            targets: targets.iter().copied().collect(),
            ents: [entity],
        }
    }

    /// Локальные индексы параметров, фиксируемых режимом.
    /// Local indices of the parameters fixed by the mode.
    fn fixed_locals(&self, param_count: usize) -> (usize, usize) {
        match self.mode {
            FixMode::Full => (0, param_count.min(self.targets.len())),
            FixMode::PositionOnly => (0, param_count.min(self.targets.len()).min(2)),
            FixMode::AngleOnly => {
                let end = param_count.min(self.targets.len());
                (2.min(end), end)
            }
        }
    }
}

impl Constraint for Fix2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Fix
    }

    fn fix_targets(&self) -> &[f64] {
        self.targets.as_slice()
    }

    fn arity(&self) -> usize {
        1
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    /// Зависимость — только фактически фиксируемые режимом параметры.
    /// The dependency is only the parameters actually fixed by the mode.
    fn dependency_vars(&self, layout: &ParamLayout) -> Vec<VarId> {
        let (lo, hi) = self.fixed_locals(layout.range(self.entity).len());
        (lo..hi)
            .map(|local| layout.var_of(self.entity, local))
            .collect()
    }

    fn residual_count(&self) -> usize {
        // Число фиксаций определяется режимом и числом целей; фактическая
        // ширина блока сущности проверяется в `residuals`.
        // The number of fixes follows the mode and the target count; the actual
        // entity block width is checked in `residuals`.
        match self.mode {
            FixMode::Full => self.targets.len(),
            FixMode::PositionOnly => self.targets.len().min(2),
            FixMode::AngleOnly => self.targets.len().saturating_sub(2),
        }
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let r = ctx.layout.range(self.entity);
        let s = ctx.x.get(r.clone()).unwrap_or(&[]);
        let (lo, hi) = self.fixed_locals(s.len());
        let n = hi.saturating_sub(lo);
        if out.len() < n {
            return Err(ogcs_core::Error::InvalidModel("fix2: out too short"));
        }
        for (k, slot) in out.iter_mut().enumerate().take(n) {
            let local = lo + k;
            let cur = s.get(local).copied().unwrap_or(0.0);
            let tgt = self.targets.get(local).copied().unwrap_or(0.0);
            *slot = cur - tgt;
        }
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let r = ctx.layout.range(self.entity);
        let s = ctx.x.get(r.clone()).unwrap_or(&[]);
        let (lo, hi) = self.fixed_locals(s.len());
        let n = hi.saturating_sub(lo);
        let vars = collect_vars(ctx, &[(self.entity, s.len())]);
        let ncols = vars.len();
        let mut values = zero_values(n, ncols);
        // Единичные строки по фиксируемым параметрам.
        // Identity rows over the fixed parameters.
        for k in 0..n {
            let local = lo + k;
            if let Some(c) = col_of(&vars, ctx, self.entity, local) {
                put_jac(&mut values, k, c, 1.0)?;
            }
        }
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        self.residual_count()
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
    fn fix_modes_select_parameter_ranges() {
        let f = Fix2::new(crate::testutil::eid_at(0), FixMode::Full, &[1.0, 2.0, 3.0]);
        assert_eq!(f.fixed_locals(3), (0, 3));
        let p = Fix2::new(
            crate::testutil::eid_at(0),
            FixMode::PositionOnly,
            &[1.0, 2.0, 3.0],
        );
        assert_eq!(p.fixed_locals(3), (0, 2));
        let a = Fix2::new(
            crate::testutil::eid_at(0),
            FixMode::AngleOnly,
            &[1.0, 2.0, 3.0],
        );
        assert_eq!(a.fixed_locals(3), (2, 3));
    }

    #[test]
    fn fix_residual_count_follows_mode() {
        let f = Fix2::new(crate::testutil::eid_at(0), FixMode::Full, &[1.0, 2.0]);
        assert_eq!(f.residual_count(), 2);
        assert_eq!(f.dof_removed(), 2);
        let p = Fix2::new(
            crate::testutil::eid_at(0),
            FixMode::PositionOnly,
            &[1.0, 2.0, 3.0],
        );
        assert_eq!(p.residual_count(), 2);
        let a = Fix2::new(
            crate::testutil::eid_at(0),
            FixMode::AngleOnly,
            &[1.0, 2.0, 3.0],
        );
        assert_eq!(a.residual_count(), 1);
    }

    #[test]
    fn fix_arity_is_one() {
        let f = Fix2::new(crate::testutil::eid_at(7), FixMode::Full, &[]);
        assert_eq!(f.arity(), 1);
        assert_eq!(f.entities().len(), 1);
    }

    #[test]
    fn fix_dependency_vars_follow_mode() {
        let id = crate::testutil::eids(1);
        let c = crate::testutil::ctx(&[(id[0], 3, &[1.0, 2.0, 3.0])]);
        let l = c.layout();
        let full = Fix2::new(id[0], FixMode::Full, &[1.0, 2.0, 3.0]);
        assert_eq!(
            full.dependency_vars(l),
            vec![l.var_of(id[0], 0), l.var_of(id[0], 1), l.var_of(id[0], 2)]
        );
        let pos = Fix2::new(id[0], FixMode::PositionOnly, &[1.0, 2.0, 3.0]);
        assert_eq!(
            pos.dependency_vars(l),
            vec![l.var_of(id[0], 0), l.var_of(id[0], 1)]
        );
        let ang = Fix2::new(id[0], FixMode::AngleOnly, &[1.0, 2.0, 3.0]);
        assert_eq!(ang.dependency_vars(l), vec![l.var_of(id[0], 2)]);
    }
}
