// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/lock.rs
// Назначение: жёсткая фиксация двух тел — относительное преобразование постоянно.
// Purpose   : rigid lock of two bodies — the relative transform is constant.
//
// Математика: MATH.md §5 — Lock: относительное преобразование = const, 6 невязок;
//             §7 — экспонента/логарифм SE(3).
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{BodyId, EntityId, Result, VarId};
use ogcs_math::{exp_so3, log_se3, Transform3, Vec3};

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{put_jac, zero_values};

/// Число параметров каркаса тела. / Body frame parameter count.
const FRAME_PARAMS: usize = 6;

/// VarId переменной каркаса тела по глобальной позиции `6·body.index()+local`.
/// The VarId of a body-frame variable at global position `6·body.index()+local`.
///
/// Допущение: каркасы тел лежат в векторе `x` подряд; позиции берутся из раскладки.
/// Assumption: body frames are contiguous in `x`; positions come from the layout.
fn frame_var(ctx: &EvalCtx, b: BodyId, local: usize) -> VarId {
    let idx = b.index().saturating_mul(FRAME_PARAMS).saturating_add(local);
    ctx.layout.var_at(idx)
}

/// Читает каркас тела. / Reads a body frame.
fn frame_of(ctx: &EvalCtx, b: BodyId) -> Transform3 {
    let base = b.index().saturating_mul(FRAME_PARAMS);
    let mut p = [0.0f64; FRAME_PARAMS];
    for i in 0..FRAME_PARAMS {
        p[i] = ctx.x.get(base + i).copied().unwrap_or(0.0);
    }
    let trans = Vec3 {
        x: p[0],
        y: p[1],
        z: p[2],
    };
    let w = Vec3 {
        x: p[3],
        y: p[4],
        z: p[5],
    };
    Transform3 {
        rot: exp_so3(w),
        trans,
    }
}

/// Жёсткая фиксация двух тел: относительное преобразование постоянно.
/// Rigid lock of two bodies: the relative transform is constant.
///
/// # Математика / Math
/// `MATH.md` §5: `Lock: относительное преобразование = const`, 6 невязок,
/// снимают 6 DOF. Невязка — `ξ = log_se3(T_a⁻¹ ∘ T_b)`; опорное преобразование
/// в замороженном составе полей отсутствует, поэтому целью является
/// тождественное относительное преобразование. См. «Запросы».
/// `MATH.md` §5: the residual is `ξ = log_se3(T_a⁻¹ ∘ T_b)`; the frozen field
/// layout carries no reference transform, so the identity relative transform is
/// the target. See Requests.
///
/// # Якобиан / Jacobian
/// Используется касательная линеаризация `δξ ≈ δ_b − δ_a` (`MATH.md` §7),
/// точная вблизи совмещённого состояния; для больших относительных поворотов
/// требуется сопряжённое представление `Ad` — см. «Запросы».
/// The tangent linearization `δξ ≈ δ_b − δ_a` (`MATH.md` §7) is used, exact near
/// the aligned state; large relative rotations need the adjoint `Ad` form.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short output slice.
pub struct LockMate {
    /// Первое тело. / The first body.
    pub a: BodyId,
    /// Второе тело. / The second body.
    pub b: BodyId,
}

impl Constraint for LockMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Lock
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &[]
    }

    fn residual_count(&self) -> usize {
        6
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 6 {
            return Err(ogcs_core::Error::InvalidModel("lock mate: out too short"));
        }
        let ta = frame_of(ctx, self.a);
        let tb = frame_of(ctx, self.b);
        let rel = ta.inverse().compose(&tb);
        let xi = log_se3(&rel);
        for i in 0..6usize {
            out[i] = xi[i];
        }
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let mut vars: ogcs_core::SmallVec<VarId, 8> = ogcs_core::SmallVec::new();
        for local in 0..FRAME_PARAMS {
            vars.push(frame_var(ctx, self.a, local));
        }
        for local in 0..FRAME_PARAMS {
            vars.push(frame_var(ctx, self.b, local));
        }
        let ncols = vars.len();
        let mut values = zero_values(6, ncols);
        // Касательная линеаризация: ∂ξ/∂δ_a = −I₆, ∂ξ/∂δ_b = +I₆.
        // Tangent linearization: ∂ξ/∂δ_a = −I₆, ∂ξ/∂δ_b = +I₆.
        for i in 0..6usize {
            put_jac(&mut values, i, i, -1.0)?;
            put_jac(&mut values, i, FRAME_PARAMS + i, 1.0)?;
        }
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        6
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        Some(AnalyticPattern::RigidFit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_core::{Arena, BodyTag};

    #[test]
    fn lock_mate_counts_match_math_table() {
        let mut arena = Arena::<BodyTag>::new();
        let a = arena.insert(BodyTag);
        let b = arena.insert(BodyTag);
        let c = LockMate { a, b };
        assert_eq!(c.residual_count(), 6);
        assert_eq!(c.dof_removed(), 6);
        assert_eq!(c.arity(), 2);
    }

    #[test]
    fn lock_mate_hint_is_rigid_fit() {
        let mut arena = Arena::<BodyTag>::new();
        let a = arena.insert(BodyTag);
        let b = arena.insert(BodyTag);
        let c = LockMate { a, b };
        assert!(matches!(c.analytic_hint(), Some(AnalyticPattern::RigidFit)));
    }
}
