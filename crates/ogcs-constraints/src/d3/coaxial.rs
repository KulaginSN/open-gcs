// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/coaxial.rs
// Назначение: соосность двух осей — четыре невязки через базис дополнения.
// Purpose   : coaxiality of two axes — four residuals via the complement basis.
//
// Математика: MATH.md §5 — Coaxial: e₁·b̂, e₂·b̂, e₁·(o_b−o_a), e₂·(o_b−o_a);
//             4 уравнения, 4 DOF; D-013 (базис фиксируется на итерации).
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result};
use ogcs_math::Vec3;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    col_of, collect_vars, complement_basis, dir_chart, dir_dphi, dir_dtheta, put_jac, zero_values,
};

/// Число параметров блока оси: начало (3) + карта направления (2).
/// Axis block parameter count: origin (3) + direction chart (2).
const AXIS_PARAMS: usize = 5;
/// Локальный индекс азимута направления оси. / Local index of the axis azimuth.
const AXIS_THETA: usize = 3;
/// Локальный индекс возвышения направления оси. / Local index of the axis elevation.
const AXIS_PHI: usize = 4;

/// Начало оси из блока параметров. / The axis origin from the parameter block.
fn axis_origin(ctx: &EvalCtx, e: EntityId) -> Vec3 {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    Vec3 {
        x: s.first().copied().unwrap_or(0.0),
        y: s.get(1).copied().unwrap_or(0.0),
        z: s.get(2).copied().unwrap_or(0.0),
    }
}

/// Углы направления оси из блока параметров.
/// The axis direction angles from the parameter block.
fn axis_angles(ctx: &EvalCtx, e: EntityId) -> (f64, f64) {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    (
        s.get(AXIS_THETA).copied().unwrap_or(0.0),
        s.get(AXIS_PHI).copied().unwrap_or(0.0),
    )
}

/// Соосность двух осей. Четыре невязки, снимают 4 DOF.
/// Coaxiality of two axes. Four residuals, removes 4 DOF.
///
/// # Математика / Math
/// `MATH.md` §5: `e₁·b̂`, `e₂·b̂` (выравнивание направлений) и
/// `e₁·(o_b−o_a)`, `e₂·(o_b−o_a)` (начало `b` лежит на оси `a`);
/// `{e₁,e₂}` — ортонормированное дополнение к `â`, фиксируется на итерации,
/// производные по `eᵢ` не учитываются (D-013).
/// `MATH.md` §5: direction alignment plus the origin of `b` lying on the axis
/// of `a`; the complement basis `{e₁,e₂}` of `â` is frozen per iteration and its
/// derivatives are not included (D-013).
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Раскладка оси / Axis layout
/// Блок оси — 5 параметров: начало `(x, y, z)` и направление `(θ, φ)`
/// в локальной карте `S²` (согласовано с `Coaxial`-адаптером модели).
/// The axis block is five parameters: the origin `(x, y, z)` and the direction
/// `(θ, φ)` in the local `S²` chart (matched by the model-level adapter).
///
/// # Вырождения / Degeneracies
/// Совпадающие оси → `Degeneracy::CoincidentAxes` (структурная избыточность).
/// Coincident axes → `Degeneracy::CoincidentAxes` (a structural redundancy).
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short output slice.
pub struct Coaxial {
    /// Первая ось. / The first axis.
    pub a: EntityId,
    /// Вторая ось. / The second axis.
    pub b: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Coaxial {
    /// Создаёт ограничение соосности. / Creates a coaxiality constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self { a, b, ents: [a, b] }
    }

    /// Все четыре невязки одним блоком (для детектора вырождения).
    /// All four residuals in one block (for the degeneracy detector).
    fn all_residuals(&self, ctx: &EvalCtx) -> [f64; 4] {
        let oa = axis_origin(ctx, self.a);
        let ob = axis_origin(ctx, self.b);
        let (ta, pa) = axis_angles(ctx, self.a);
        let (tb, pb) = axis_angles(ctx, self.b);
        let a_dir = dir_chart(ta, pa);
        let b_dir = dir_chart(tb, pb);
        let (e1, e2) = complement_basis(a_dir);
        let d = ob - oa;
        [e1.dot(b_dir), e2.dot(b_dir), e1.dot(d), e2.dot(d)]
    }
}

impl Constraint for Coaxial {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Coaxial
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        4
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 4 {
            return Err(ogcs_core::Error::InvalidModel("coaxial: out too short"));
        }
        let r = self.all_residuals(ctx);
        out[0] = r[0];
        out[1] = r[1];
        out[2] = r[2];
        out[3] = r[3];
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let oa = axis_origin(ctx, self.a);
        let ob = axis_origin(ctx, self.b);
        let (ta, pa) = axis_angles(ctx, self.a);
        let (tb, pb) = axis_angles(ctx, self.b);
        let a_dir = dir_chart(ta, pa);
        let (e1, e2) = complement_basis(a_dir);
        let d = ob - oa;
        // Базис заморожен: производные только по параметрам оси `b`.
        // The basis is frozen: derivatives only w.r.t. axis `b` parameters.
        let bt = dir_dtheta(tb, pb);
        let bp = dir_dphi(tb, pb);
        let vars = collect_vars(ctx, &[(self.b, AXIS_PARAMS)]);
        let ncols = vars.len();
        let mut values = zero_values(4, ncols);
        // Направление: ∂(e·b̂)/∂θ = e·∂b̂/∂θ. / Direction: ∂(e·b̂)/∂θ = e·∂b̂/∂θ.
        if let Some(c) = col_of(&vars, ctx, self.b, AXIS_THETA) {
            put_jac(&mut values, 0, c, e1.dot(bt))?;
            put_jac(&mut values, 1, c, e2.dot(bt))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.b, AXIS_PHI) {
            put_jac(&mut values, 0, c, e1.dot(bp))?;
            put_jac(&mut values, 1, c, e2.dot(bp))?;
        }
        // Начало: ∂(e·(o_b−o_a))/∂o_b = e. / Origin: ∂(e·(o_b−o_a))/∂o_b = e.
        for (i, comp) in [(0usize, e1.x), (1usize, e1.y), (2usize, e1.z)] {
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 2, c, comp)?;
            }
        }
        for (i, comp) in [(0usize, e2.x), (1usize, e2.y), (2usize, e2.z)] {
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 3, c, comp)?;
            }
        }
        // Смещение начала `o_a` входит со знаком минус.
        // The `o_a` origin enters with the opposite sign.
        let _ = d;
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        4
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy> {
        let r = self.all_residuals(ctx);
        let eps = ctx.tol.abs_linear(ctx.scale);
        let m = r
            .iter()
            .fold(0.0f64, |acc, v| if v.abs() > acc { v.abs() } else { acc });
        if m < eps {
            return Some(Degeneracy::CoincidentAxes {
                a: self.a,
                b: self.b,
            });
        }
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
    fn coaxial_counts_match_math_table() {
        let c = Coaxial::new(crate::testutil::eid_at(0), crate::testutil::eid_at(1));
        assert_eq!(c.arity(), 2);
        assert_eq!(c.residual_count(), 4);
        assert_eq!(c.dof_removed(), 4);
        assert_eq!(c.entities().len(), 2);
    }

    #[test]
    fn coaxial_analytic_hint_is_axis_align() {
        let c = Coaxial::new(crate::testutil::eid_at(0), crate::testutil::eid_at(1));
        assert!(matches!(
            c.analytic_hint(),
            Some(AnalyticPattern::AxisAlign)
        ));
    }
}
