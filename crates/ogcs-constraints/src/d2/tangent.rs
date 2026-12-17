// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/tangent.rs
// Назначение: касание окружностей и прямой с окружностью в 2D (знаковый зазор).
// Purpose   : 2D tangency of circles and line–circle (signed gap).
//
// Математика: MATH.md §3.4 (знаковое касание), §4 (TangentCircleCircle,
//             TangentLineCircle), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    circle_center, circle_radius, line2_dir, line_chain, need_params, put, safe_scale,
    signed_tangent_gap,
};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Error, Result, SmallVec, EPS_GUARD};
use ogcs_math::Vec2;

/// Сторона касания. / The tangency side.
///
/// # Математика / Math
/// `MATH.md` §4: `σ = +1` внешнее, `σ = −1` внутреннее; `Auto` выбирает ветвь,
/// ближайшую к касанию (знак сохраняется, модуль не берётся).
/// `MATH.md` §4: `σ = +1` external, `σ = −1` internal; `Auto` picks the branch
/// closest to tangency (the sign is kept, no absolute value).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum TangentSide {
    /// Внутреннее касание. / Internal tangency.
    Internal,
    /// Внешнее касание. / External tangency.
    External,
    /// Ближайшая ветвь. / The nearest branch.
    #[default]
    Auto,
}

/// Касание двух сущностей 2D: окружность–окружность или прямая–окружность.
/// 2D tangency: circle–circle or line–circle.
///
/// # Математика / Math
/// `MATH.md` §4: окружности — `|c₁−c₂| − (R₁+σR₂)`; прямая–окружность —
/// `cross(û, c−a) − σR`.
/// `MATH.md` §4: circles — `|c₁−c₂| − (R₁+σR₂)`; line–circle — `cross(û, c−a) − σR`.
///
/// # Вырождения / Degeneracies
/// Нулевой радиус → `Degeneracy::ZeroRadius`; невязка остаётся конечной.
/// A zero radius yields `Degeneracy::ZeroRadius`; the residual stays finite.
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая сущность; `InvalidModel` — неподдерживаемая пара.
/// `DanglingRef` — missing entity; `InvalidModel` — unsupported pair.
pub struct Tangent2 {
    /// Первая сущность. / The first entity.
    pub a: EntityId,
    /// Вторая сущность. / The second entity.
    pub b: EntityId,
    /// Сторона касания. / The tangency side.
    pub side: TangentSide,
    ents: SmallVec<EntityId, 2>,
}

impl Tangent2 {
    /// Создаёт касание. / Creates a tangency constraint.
    pub fn new(a: EntityId, b: EntityId, side: TangentSide) -> Self {
        Self {
            a,
            b,
            side,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    /// Эффективная сторона для пары окружностей при `Auto`.
    /// The effective side for a circle pair under `Auto`.
    fn effective_side(&self, pa: &[f64], pb: &[f64]) -> TangentSide {
        if self.side != TangentSide::Auto {
            return self.side;
        }
        let d = (circle_center(pa) - circle_center(pb)).norm();
        let r1 = circle_radius(pa);
        let r2 = circle_radius(pb);
        if (d - (r1 + r2)).abs() <= (d - (r1 - r2).abs()).abs() {
            TangentSide::External
        } else {
            TangentSide::Internal
        }
    }
}

impl Constraint for Tangent2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Tangent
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
        let pa = need_params(ctx, self.a, 3)?;
        let pb = need_params(ctx, self.b, 3)?;
        let s = safe_scale(ctx.scale);
        let r = match (pa.len(), pb.len()) {
            (3, 3) => signed_tangent_gap(pa, pb, self.side),
            (4, 3) | (3, 4) => {
                let (pl, pc) = if pa.len() == 4 { (pa, pb) } else { (pb, pa) };
                let u = line2_dir(pl);
                let a = Vec2 { x: pl[0], y: pl[1] };
                let cross = u.cross(circle_center(pc) - a);
                let sigma = match self.side {
                    TangentSide::External => 1.0,
                    TangentSide::Internal => -1.0,
                    TangentSide::Auto => {
                        if cross >= 0.0 {
                            1.0
                        } else {
                            -1.0
                        }
                    }
                };
                cross - sigma * circle_radius(pc)
            }
            _ => return Err(Error::InvalidModel("unsupported tangency pair")),
        };
        put(out, 0, r / s)
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 3)?;
        let pb = need_params(ctx, self.b, 3)?;
        let s = safe_scale(ctx.scale);
        let mut vars: Vec<_> = Vec::new();
        let mut vals: Vec<f64> = Vec::new();
        match (pa.len(), pb.len()) {
            (3, 3) => {
                let c1 = circle_center(pa);
                let c2 = circle_center(pb);
                let dvec = c1 - c2;
                let d = dvec.norm();
                let w = if d > EPS_GUARD {
                    dvec * (1.0 / d)
                } else {
                    Vec2 { x: 0.0, y: 0.0 }
                };
                let side = self.effective_side(pa, pb);
                let r1 = circle_radius(pa);
                let r2 = circle_radius(pb);
                let (sr1, sr2) = match side {
                    TangentSide::External => (-1.0, -1.0),
                    // gap = d − |r1−r2|: производные по знаку разности радиусов.
                    // gap = d − |r1−r2|: derivatives follow the radius-difference sign.
                    _ => {
                        let sg = if r1 - r2 >= 0.0 { 1.0 } else { -1.0 };
                        (-sg, sg)
                    }
                };
                vars.extend(entity_vars(ctx.layout, self.a, 3));
                vars.extend(entity_vars(ctx.layout, self.b, 3));
                vals.extend_from_slice(&[w.x / s, w.y / s, sr1 / s, -w.x / s, -w.y / s, sr2 / s]);
            }
            (4, 3) | (3, 4) => {
                let (el, ec, pl, pc) = if pa.len() == 4 {
                    (self.a, self.b, pa, pb)
                } else {
                    (self.b, self.a, pb, pa)
                };
                let u = line2_dir(pl);
                let a = Vec2 { x: pl[0], y: pl[1] };
                let w = circle_center(pc) - a;
                let cross = u.cross(w);
                let sigma = match self.side {
                    TangentSide::External => 1.0,
                    TangentSide::Internal => -1.0,
                    TangentSide::Auto => {
                        if cross >= 0.0 {
                            1.0
                        } else {
                            -1.0
                        }
                    }
                };
                // ∂r/∂c = perp(û); ∂r/∂a = −perp(û) плюс цепное правило по û;
                // ∂r/∂R = −σ.
                // ∂r/∂c = perp(û); ∂r/∂a = −perp(û) plus the chain rule over û;
                // ∂r/∂R = −σ.
                let gc = u.perp() * (1.0 / s);
                let mut gl = line_chain(w.perp() * (-1.0 / s), pl);
                if let Some(v) = gl.get_mut(0) {
                    *v -= gc.x;
                }
                if let Some(v) = gl.get_mut(1) {
                    *v -= gc.y;
                }
                vars.extend(entity_vars(ctx.layout, el, 4));
                vals.extend_from_slice(&gl);
                vars.extend(entity_vars(ctx.layout, ec, 3));
                vals.extend_from_slice(&[gc.x, gc.y, -sigma / s]);
            }
            _ => return Err(Error::InvalidModel("unsupported tangency pair")),
        }
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy> {
        for &e in &self.ents {
            let p = crate::formulation::params(ctx, e);
            if p.len() == 3 && circle_radius(p) <= EPS_GUARD {
                return Some(Degeneracy::ZeroRadius { e });
            }
        }
        None
    }
    fn analytic_hint(&self) -> Option<crate::constraint::AnalyticPattern> {
        Some(crate::constraint::AnalyticPattern::TangentLines)
    }
}

#[cfg(test)]
mod tests {
    use super::{Tangent2, TangentSide};
    use crate::constraint::Constraint;
    use crate::degeneracy::Degeneracy;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn tangent2_external_normal_zero_gap_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 1.0]), (id[1], 3, &[3.0, 0.0, 2.0])]);
        let con = Tangent2::new(id[0], id[1], TangentSide::External);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn tangent2_internal_boundary_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 3.0]), (id[1], 3, &[1.0, 0.0, 2.0])]);
        let con = Tangent2::new(id[0], id[1], TangentSide::Internal);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn tangent2_line_circle_normal_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 4.0, 0.0]),
            (id[1], 3, &[2.0, 1.0, 1.0]),
        ]);
        let con = Tangent2::new(id[0], id[1], TangentSide::External);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn tangent2_zero_radius_degeneracy() {
        let id = eids(2);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 0.0]), (id[1], 3, &[3.0, 0.0, 2.0])]);
        let con = Tangent2::new(id[0], id[1], TangentSide::Auto);
        assert_eq!(
            con.degeneracy(&c.eval()),
            Some(Degeneracy::ZeroRadius { e: id[0] })
        );
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0].is_finite());
    }

    #[test]
    fn tangent2_unsupported_pair_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 3, &[0.0, 0.0, 1.0])]);
        let con = Tangent2::new(id[0], id[1], TangentSide::Auto);
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }
}
