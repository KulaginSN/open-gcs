// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/tangent.rs
// Назначение: касание в 3D — консервативный вариант «сфера–сфера».
// Purpose   : 3D tangency — the conservative sphere–sphere variant.
//
// Математика: MATH.md §5 — Tangent surf-surf; §4 — знаковое касание
//             |c₁−c₂| − (R₁ + σR₂), σ задаёт ветвь.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result, EPS_GUARD};
use ogcs_math::Vec3;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::d2::tangent::TangentSide;
use crate::degeneracy::Degeneracy;
use crate::formulation::{col_of, collect_vars, put_jac, read_vec3, zero_values};

/// Локальный индекс радиуса в блоке сферы `[cx, cy, cz, r]`.
/// Local index of the radius in the sphere block `[cx, cy, cz, r]`.
const SPHERE_RADIUS: usize = 3;
/// Число параметров сферы. / The sphere parameter count.
const SPHERE_PARAMS: usize = 4;

/// Знак ветви касания. / The tangency branch sign.
fn side_sign(side: TangentSide) -> f64 {
    match side {
        TangentSide::External => 1.0,
        TangentSide::Internal => -1.0,
        // Auto консервативно выбирает внешнее касание; ветвь фиксирует
        // огласатель в `ogcs-branch` (MATH.md §16).
        // Auto conservatively picks external tangency; the branch is fixed by
        // `ogcs-branch` (MATH.md §16).
        TangentSide::Auto => 1.0,
    }
}

/// Касание в 3D. Консервативная реализация — касание двух сфер:
/// `|c_a − c_b| − (R_a + σ R_b)`. Одна невязка, снимает 1 DOF.
/// 3D tangency. The conservative implementation is the tangency of two spheres:
/// `|c_a − c_b| − (R_a + σ R_b)`. One residual, removes 1 DOF.
///
/// # Математика / Math
/// `MATH.md` §4: касание — знаковое расстояние, модуль теряет ветвь;
/// `σ = +1` — внешнее, `σ = −1` — внутреннее.
/// `MATH.md` §4: tangency is a signed distance; `σ = +1` external, `−1` internal.
///
/// # Раскладка сферы / Sphere layout
/// Блок сферы — 4 параметра: центр `(x, y, z)` и радиус `r ≥ 0`.
/// The sphere block is four parameters: the centre `(x, y, z)` and radius `r ≥ 0`.
///
/// # Ограничения / Limitations
/// Поверхностные варианты (5 невязок + параметры точки касания) требуют
/// `SurfaceEval` и в замороженной сигнатуре недостижимы — см. «Запросы».
/// The surface variants (five residuals plus contact-point parameters) need
/// `SurfaceEval` and are unreachable with the frozen signature — see Requests.
///
/// # Вырождения / Degeneracies
/// Совпадающие центры → `Degeneracy::ZeroLength`; невязка остаётся конечной.
/// Coincident centres → `Degeneracy::ZeroLength`; the residual stays finite.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct Tangent3 {
    /// Первая сфера. / The first sphere.
    pub a: EntityId,
    /// Вторая сфера. / The second sphere.
    pub b: EntityId,
    /// Ветвь касания. / The tangency branch.
    pub side: TangentSide,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl Tangent3 {
    /// Создаёт ограничение касания. / Creates a tangency constraint.
    pub fn new(a: EntityId, b: EntityId, side: TangentSide) -> Self {
        Self {
            a,
            b,
            side,
            ents: [a, b],
        }
    }

    /// Центры и радиусы двух сфер. / The centres and radii of the two spheres.
    fn parts(&self, ctx: &EvalCtx) -> (Vec3, f64, Vec3, f64) {
        let sa = ctx.x.get(ctx.layout.range(self.a)).unwrap_or(&[]);
        let sb = ctx.x.get(ctx.layout.range(self.b)).unwrap_or(&[]);
        let ca = read_vec3(ctx, self.a);
        let cb = read_vec3(ctx, self.b);
        let ra = sa.get(SPHERE_RADIUS).copied().unwrap_or(0.0).abs();
        let rb = sb.get(SPHERE_RADIUS).copied().unwrap_or(0.0).abs();
        (ca, ra, cb, rb)
    }
}

impl Constraint for Tangent3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Tangent3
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
            return Err(ogcs_core::Error::InvalidModel("tangent3: out too short"));
        }
        let (ca, ra, cb, rb) = self.parts(ctx);
        out[0] = (ca - cb).norm() - (ra + side_sign(self.side) * rb);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let (ca, _ra, cb, _rb) = self.parts(ctx);
        let diff = ca - cb;
        let len = diff.norm();
        let w = if len > EPS_GUARD {
            diff * (1.0 / len)
        } else {
            Vec3::default()
        };
        let sg = side_sign(self.side);
        let vars = collect_vars(ctx, &[(self.a, SPHERE_PARAMS), (self.b, SPHERE_PARAMS)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        // ∂r/∂c_a = ŵ, ∂r/∂c_b = −ŵ, ∂r/∂R_a = −1, ∂r/∂R_b = −σ.
        // ∂r/∂c_a = ŵ, ∂r/∂c_b = −ŵ, ∂r/∂R_a = −1, ∂r/∂R_b = −σ.
        for (i, comp) in [(0usize, w.x), (1usize, w.y), (2usize, w.z)] {
            if let Some(c) = col_of(&vars, ctx, self.a, i) {
                put_jac(&mut values, 0, c, comp)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 0, c, -comp)?;
            }
        }
        if let Some(c) = col_of(&vars, ctx, self.a, SPHERE_RADIUS) {
            put_jac(&mut values, 0, c, -1.0)?;
        }
        if let Some(c) = col_of(&vars, ctx, self.b, SPHERE_RADIUS) {
            put_jac(&mut values, 0, c, -sg)?;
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
        let (ca, _ra, cb, _rb) = self.parts(ctx);
        let eps = ctx.tol.abs_linear(ctx.scale);
        if (ca - cb).norm() < eps {
            return Some(Degeneracy::ZeroLength { e: self.a });
        }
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
    fn tangent3_counts_match_math_table() {
        let c = Tangent3::new(
            crate::testutil::eid_at(0),
            crate::testutil::eid_at(1),
            TangentSide::External,
        );
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }

    #[test]
    fn tangent3_side_sign_follows_branch() {
        assert_eq!(side_sign(TangentSide::External), 1.0);
        assert_eq!(side_sign(TangentSide::Internal), -1.0);
        assert_eq!(side_sign(TangentSide::Auto), 1.0);
    }
}
