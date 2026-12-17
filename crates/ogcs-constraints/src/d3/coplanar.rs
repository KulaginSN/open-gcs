// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/coplanar.rs
// Назначение: компланарность двух прямых — одна невязка смешанного произведения.
// Purpose   : coplanarity of two lines — a single scalar triple product residual.
//
// Математика: MATH.md §5 — Coplanar (прямые): (o_b−o_a)·(â×b̂), 1 уравнение, 1 DOF.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result, EPS_GUARD};
use ogcs_math::Vec3;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    col_of, collect_vars, dir_chart, dir_dphi, dir_dtheta, put_jac, zero_values,
};

/// Число параметров блока прямой: начало (3) + карта направления (2).
/// Line block parameter count: origin (3) + direction chart (2).
const LINE_PARAMS: usize = 5;
/// Локальный индекс азимута. / Local index of the azimuth.
const LINE_THETA: usize = 3;
/// Локальный индекс возвышения. / Local index of the elevation.
const LINE_PHI: usize = 4;

/// Начало прямой. / The line origin.
fn line_origin(ctx: &EvalCtx, e: EntityId) -> Vec3 {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    Vec3 {
        x: s.first().copied().unwrap_or(0.0),
        y: s.get(1).copied().unwrap_or(0.0),
        z: s.get(2).copied().unwrap_or(0.0),
    }
}

/// Углы направления прямой. / The line direction angles.
fn line_angles(ctx: &EvalCtx, e: EntityId) -> (f64, f64) {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    (
        s.get(LINE_THETA).copied().unwrap_or(0.0),
        s.get(LINE_PHI).copied().unwrap_or(0.0),
    )
}

/// Компланарность двух прямых: `(o_b − o_a)·(â × b̂) = 0`.
/// Coplanarity of two lines: `(o_b − o_a)·(â × b̂) = 0`.
///
/// # Математика / Math
/// `MATH.md` §5: вариант для прямых — одна невязка, снимает 1 DOF. Вариант для
/// плоскостей (3 невязки) требует отдельного типа и здесь не реализуется.
/// `MATH.md` §5: the line variant — one residual removing 1 DOF. The plane
/// variant (three residuals) needs a separate type and is not implemented here.
///
/// # Раскладка прямой / Line layout
/// Пять параметров: начало `(x, y, z)` и направление `(θ, φ)` в карте `S²`.
/// Five parameters: the origin `(x, y, z)` and the direction `(θ, φ)` on `S²`.
///
/// # Единицы / Units
/// Внутренние безразмерные; невязка имеет размерность длины.
/// Dimensionless internal; the residual carries length units.
///
/// # Вырождения / Degeneracies
/// `|â×b̂| → 0` (параллельные прямые) → `Degeneracy::NearSingular`: смешанное
/// произведение вырождается, производные по направлениям малы.
/// `|â×b̂| → 0` (parallel lines) → `Degeneracy::NearSingular`: the triple product
/// degenerates and the direction derivatives become small.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct Coplanar {
    /// Первая прямая. / The first line.
    pub a: EntityId,
    /// Вторая прямая. / The second line.
    pub b: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Coplanar {
    /// Создаёт ограничение. / Creates the constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self { a, b, ents: [a, b] }
    }
}

impl Constraint for Coplanar {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Coplanar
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
            return Err(ogcs_core::Error::InvalidModel("coplanar: out too short"));
        }
        let oa = line_origin(ctx, self.a);
        let ob = line_origin(ctx, self.b);
        let (ta, pa) = line_angles(ctx, self.a);
        let (tb, pb) = line_angles(ctx, self.b);
        let a_dir = dir_chart(ta, pa);
        let b_dir = dir_chart(tb, pb);
        out[0] = (ob - oa).dot(a_dir.cross(b_dir));
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let oa = line_origin(ctx, self.a);
        let ob = line_origin(ctx, self.b);
        let (ta, pa) = line_angles(ctx, self.a);
        let (tb, pb) = line_angles(ctx, self.b);
        let a_dir = dir_chart(ta, pa);
        let b_dir = dir_chart(tb, pb);
        let d = ob - oa;
        let k = a_dir.cross(b_dir);
        let vars = collect_vars(ctx, &[(self.a, LINE_PARAMS), (self.b, LINE_PARAMS)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        // ∂r/∂o_a = −k, ∂r/∂o_b = +k. / ∂r/∂o_a = −k, ∂r/∂o_b = +k.
        for (i, comp) in [(0usize, k.x), (1usize, k.y), (2usize, k.z)] {
            if let Some(c) = col_of(&vars, ctx, self.a, i) {
                put_jac(&mut values, 0, c, -comp)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 0, c, comp)?;
            }
        }
        // ∂r/∂â = d·(∂â×b̂), ∂r/∂b̂ = d·(â×∂b̂) — по параметрам карты.
        // ∂r/∂â = d·(∂â×b̂), ∂r/∂b̂ = d·(â×∂b̂) — along the chart parameters.
        let at = dir_dtheta(ta, pa);
        let ap = dir_dphi(ta, pa);
        let bt = dir_dtheta(tb, pb);
        let bp = dir_dphi(tb, pb);
        if let Some(c) = col_of(&vars, ctx, self.a, LINE_THETA) {
            put_jac(&mut values, 0, c, d.dot(at.cross(b_dir)))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.a, LINE_PHI) {
            put_jac(&mut values, 0, c, d.dot(ap.cross(b_dir)))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.b, LINE_THETA) {
            put_jac(&mut values, 0, c, d.dot(a_dir.cross(bt)))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.b, LINE_PHI) {
            put_jac(&mut values, 0, c, d.dot(a_dir.cross(bp)))?;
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
        let (ta, pa) = line_angles(ctx, self.a);
        let (tb, pb) = line_angles(ctx, self.b);
        let a_dir = dir_chart(ta, pa);
        let b_dir = dir_chart(tb, pb);
        let s = a_dir.cross(b_dir).norm();
        if s < EPS_GUARD.max(ctx.tol.angular) {
            return Some(Degeneracy::NearSingular {
                cond: 1.0 / s.max(EPS_GUARD),
            });
        }
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        Some(AnalyticPattern::PlaneAlign)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coplanar_counts_match_math_table() {
        let c = Coplanar::new(crate::testutil::eid_at(0), crate::testutil::eid_at(1));
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
        assert_eq!(c.arity(), 2);
    }

    #[test]
    fn coplanar_hint_is_plane_align() {
        let c = Coplanar::new(crate::testutil::eid_at(0), crate::testutil::eid_at(1));
        assert!(matches!(
            c.analytic_hint(),
            Some(AnalyticPattern::PlaneAlign)
        ));
    }
}
