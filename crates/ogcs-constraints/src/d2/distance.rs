// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/distance.rs
// Назначение: размер расстояния в 2D: точка–точка, точка–прямая, прямая–прямая.
// Purpose   : 2D distance dimension: point–point, point–line, line–line.
//
// Математика: MATH.md §3.1 (|p−q|−d), §4 (Distance, DistancePointLine,
//             DistanceLineLine), §0 (цепное правило прямой)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{line2_dir, line_chain, need_params, p2, put, safe_scale};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Error, ParamId, Result, SmallVec, EPS_GUARD};
use ogcs_math::Vec2;

/// Значение размера: константа или параметр выражения.
/// A dimension value: a constant or an expression parameter.
///
/// # Допущение / Assumption
/// `EvalCtx` не содержит таблицу параметров (D-008/D-009): ациклические параметры
/// вычисляются верхним уровнем до решения и материализуются в `Const`.
/// Несматериализованный `Param` даёт типизированную ошибку, а не скрытый ноль.
/// `EvalCtx` carries no parameter table (D-008/D-009): acyclic parameters are
/// evaluated upstream and materialized into `Const`. An unmaterialized `Param`
/// yields a typed error rather than a silent zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Value {
    /// Константа во внутренних единицах. / A constant in internal units.
    Const(f64),
    /// Параметр выражения (разрешается верхним уровнем).
    /// An expression parameter (resolved by the upper level).
    Param(ParamId),
}

impl Value {
    /// Разрешает значение. / Resolves the value.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` для несматериализованного параметра.
    /// `InvalidModel` for an unmaterialized parameter.
    pub fn resolve(&self) -> Result<f64> {
        match self {
            Value::Const(v) => Ok(*v),
            Value::Param(_) => Err(Error::InvalidModel("parametric value not materialized")),
        }
    }
}

/// Разрешает значение в контексте вычисления (см. [`Value::resolve`]).
/// Resolves a value in an evaluation context (see [`Value::resolve`]).
pub(crate) fn resolve_value(_ctx: &EvalCtx, v: &Value) -> Result<f64> {
    v.resolve()
}

/// Расстояние между сущностями 2D со знаковым выбором стороны.
/// A 2D distance between entities with a signed side choice.
///
/// # Математика / Math
/// `MATH.md` §4: точка–точка `|p−q|−d`; точка–прямая `cross(û,w)−σd`;
/// параллельные прямые `cross(û, a₂−a₁)−σd`; `σ` — знак текущей стороны
/// (ветвь сохраняется, §3.4).
/// `MATH.md` §4: the three forms; `σ` is the sign of the current side (the branch
/// is preserved, §3.4).
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая сущность; `InvalidModel` — неподдерживаемая пара
/// или несматериализованное значение.
/// `DanglingRef` — missing entity; `InvalidModel` — unsupported pair or an
/// unmaterialized value.
pub struct Distance2 {
    /// Первая сущность. / The first entity.
    pub a: EntityId,
    /// Вторая сущность. / The second entity.
    pub b: EntityId,
    /// Значение расстояния. / The distance value.
    pub value: Value,
    ents: SmallVec<EntityId, 2>,
}

impl Distance2 {
    /// Создаёт размер расстояния. / Creates a distance dimension.
    pub fn new(a: EntityId, b: EntityId, value: Value) -> Self {
        Self {
            a,
            b,
            value,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    /// Знак текущей стороны для знаковых форм. / The current-side sign for signed forms.
    fn sigma(raw: f64) -> f64 {
        if raw >= 0.0 {
            1.0
        } else {
            -1.0
        }
    }
}

impl Constraint for Distance2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Distance
    }
    fn dimension(&self) -> Option<f64> {
        self.value.resolve().ok()
    }
    fn set_dimension(&mut self, value: f64) -> Result<()> {
        self.value = Value::Const(value);
        Ok(())
    }
    fn bind_param(&mut self, param: ogcs_core::ParamId) -> ogcs_core::Result<()> {
        self.value = Value::Param(param);
        Ok(())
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
        let pa = need_params(ctx, self.a, 2)?;
        let pb = need_params(ctx, self.b, 2)?;
        let d = resolve_value(ctx, &self.value)?;
        let r = match (pa.len(), pb.len()) {
            (2, 2) => (p2(pa) - p2(pb)).norm() - d,
            (2, 4) | (4, 2) => {
                let (pp, pl) = if pa.len() == 2 { (pa, pb) } else { (pb, pa) };
                let u = line2_dir(pl);
                let a = Vec2 { x: pl[0], y: pl[1] };
                let raw = u.cross(p2(pp) - a);
                raw - Self::sigma(raw) * d
            }
            (4, 4) => {
                let u = line2_dir(pa);
                let a1 = Vec2 { x: pa[0], y: pa[1] };
                let a2 = Vec2 { x: pb[0], y: pb[1] };
                let raw = u.cross(a2 - a1);
                raw - Self::sigma(raw) * d
            }
            _ => return Err(Error::InvalidModel("unsupported distance pair")),
        };
        put(out, 0, r / safe_scale(ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 2)?;
        let pb = need_params(ctx, self.b, 2)?;
        resolve_value(ctx, &self.value)?;
        let s = safe_scale(ctx.scale);
        let mut vars: Vec<_> = Vec::new();
        let mut vals: Vec<f64> = Vec::new();
        match (pa.len(), pb.len()) {
            (2, 2) => {
                let dv = p2(pa) - p2(pb);
                let l = dv.norm();
                let w = if l > EPS_GUARD {
                    dv * (1.0 / l)
                } else {
                    Vec2 { x: 0.0, y: 0.0 }
                };
                vars.extend(entity_vars(ctx.layout, self.a, 2));
                vars.extend(entity_vars(ctx.layout, self.b, 2));
                vals.extend_from_slice(&[w.x / s, w.y / s, -w.x / s, -w.y / s]);
            }
            (2, 4) | (4, 2) => {
                let (ep, el, pp, pl) = if pa.len() == 2 {
                    (self.a, self.b, pa, pb)
                } else {
                    (self.b, self.a, pb, pa)
                };
                let u = line2_dir(pl);
                let a = Vec2 { x: pl[0], y: pl[1] };
                let w = p2(pp) - a;
                vars.extend(entity_vars(ctx.layout, ep, 2));
                let gp = u.perp() * (1.0 / s);
                vals.extend_from_slice(&[gp.x, gp.y]);
                vars.extend(entity_vars(ctx.layout, el, 4));
                // ∂r/∂a = −perp(û) — прямая зависимость от начала прямой;
                // поверх неё действует цепное правило по û.
                // ∂r/∂a = −perp(û) — a direct dependence on the line start;
                // the chain rule over û is added on top of it.
                let mut gl = line_chain(w.perp() * (-1.0 / s), pl);
                if let Some(v) = gl.get_mut(0) {
                    *v -= gp.x;
                }
                if let Some(v) = gl.get_mut(1) {
                    *v -= gp.y;
                }
                vals.extend_from_slice(&gl);
            }
            (4, 4) => {
                let u = line2_dir(pa);
                let a1 = Vec2 { x: pa[0], y: pa[1] };
                let a2 = Vec2 { x: pb[0], y: pb[1] };
                let w = a2 - a1;
                // ∂r/∂a₂ = perp(û); ∂r/∂a₁ = −perp(û); ∂r/∂û = −perp(w).
                // ∂r/∂a₂ = perp(û); ∂r/∂a₁ = −perp(û); ∂r/∂û = −perp(w).
                let g = u.perp() * (1.0 / s);
                let mut la = line_chain(w.perp() * (-1.0 / s), pa);
                if let Some(v) = la.get_mut(0) {
                    *v -= g.x;
                }
                if let Some(v) = la.get_mut(1) {
                    *v -= g.y;
                }
                vars.extend(entity_vars(ctx.layout, self.a, 4));
                vals.extend_from_slice(&la);
                vars.extend(entity_vars(ctx.layout, self.b, 4));
                vals.extend_from_slice(&[g.x, g.y, 0.0, 0.0]);
            }
            _ => return Err(Error::InvalidModel("unsupported distance pair")),
        }
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy> {
        // Точка–точка: совпадающие точки дают вырожденную (нулевую) дистанцию.
        // Point–point: coincident points yield a degenerate (zero) distance.
        let pa = need_params(ctx, self.a, 2).ok()?;
        let pb = need_params(ctx, self.b, 2).ok()?;
        if pa.len() != 2 || pb.len() != 2 {
            return None;
        }
        let eps = ctx.tol.abs_linear(ctx.scale);
        if (p2(pa) - p2(pb)).norm() < eps {
            return Some(Degeneracy::ZeroLength { e: self.a });
        }
        None
    }
    fn analytic_hint(&self) -> Option<crate::constraint::AnalyticPattern> {
        Some(crate::constraint::AnalyticPattern::TwoDistances)
    }
}

#[cfg(test)]
mod tests {
    use super::{Distance2, Value};
    use crate::constraint::Constraint;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::{Arena, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn distance2_normal_point_point_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[3.0, 4.0])]);
        let con = Distance2::new(id[0], id[1], Value::Const(5.0));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert_eq!(con.dof_removed(), 1);
        fd_check(&con, &c);
    }

    #[test]
    fn distance2_point_line_signed_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[1.0, 2.0]), (id[1], 4, &[0.0, 0.0, 4.0, 0.0])]);
        let con = Distance2::new(id[0], id[1], Value::Const(2.0));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn distance2_line_line_boundary_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 4.0, 0.0]),
            (id[1], 4, &[0.0, 3.0, 4.0, 3.0]),
        ]);
        let con = Distance2::new(id[0], id[1], Value::Const(3.0));
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn distance2_coincident_points_stay_finite() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[1.0, 1.0]), (id[1], 2, &[1.0, 1.0])]);
        let con = Distance2::new(id[0], id[1], Value::Const(0.0));
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0].is_finite());
    }

    #[test]
    fn distance2_unmaterialized_param_errors() {
        let id = eids(2);
        let mut pa = Arena::<ParamTag>::new();
        let pid = pa.insert(ParamTag);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[1.0, 0.0])]);
        let con = Distance2::new(id[0], id[1], Value::Param(pid));
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }
}
