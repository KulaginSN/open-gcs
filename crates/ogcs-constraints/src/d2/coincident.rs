// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/coincident.rs
// Назначение: совпадение точек и принадлежность точки кривой в 2D.
// Purpose   : 2D point coincidence and point-on-curve membership.
//
// Математика: MATH.md §4 (Coincident: p−q, 2 ур.; PointOnLine: cross(û,w);
//             PointOnCircle: |p−c|−R), §3.6 (масштабирование)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::formulation::{
    circle_center, circle_radius, line2_dir, line_chain, need_params, p2, put, safe_scale,
};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Error, Result, SmallVec, VarId, EPS_GUARD};
use ogcs_geometry::ParamLayout;

/// Конец отрезка, к которому привязывается точка. / Line endpoint a point is attached to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LineEnd {
    /// Начало `(ax, ay)`, параметры 0..2. / Start `(ax, ay)`, parameters 0..2.
    Start,
    /// Конец `(bx, by)`, параметры 2..4. / End `(bx, by)`, parameters 2..4.
    End,
}

impl LineEnd {
    /// Смещение координат конца в параметрах отрезка. / Offset of the endpoint coordinates in the line parameters.
    fn offset(self) -> usize {
        match self {
            Self::Start => 0,
            Self::End => 2,
        }
    }
}

/// Координаты конца отрезка из его параметров `[ax, ay, bx, by]`.
/// Endpoint coordinates from line parameters `[ax, ay, bx, by]`.
fn line_end_point(pl: &[f64], end: LineEnd) -> Result<ogcs_math::Vec2> {
    let o = end.offset();
    let x = *pl.get(o).ok_or(Error::InvalidModel(
        "coincident2: line parameters too short",
    ))?;
    let y = *pl.get(o + 1).ok_or(Error::InvalidModel(
        "coincident2: line parameters too short",
    ))?;
    Ok(ogcs_math::Vec2 { x, y })
}

/// Совпадение двух точек или точки и конца отрезка: `p − q`, 2 невязки, снимает 2 DOF.
/// Coincidence of two points, or of a point and a line endpoint: `p − q`, 2 residuals, removes 2 DOF.
///
/// # Математика / Math
/// `MATH.md` §4: `∂p = I₂`, `∂q = −I₂`. Для конца отрезка `q` — его координаты
/// (параметры 0..2 или 2..4), производная по ним `−I₂`.
/// `MATH.md` §4: `∂p = I₂`, `∂q = −I₂`. For a line endpoint `q` is its coordinates
/// (parameters 0..2 or 2..4), with derivative `−I₂`.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей сущности; `InvalidModel`, если при селекторе `b`
/// не отрезок (4 параметра). / `DanglingRef` for a missing entity; `InvalidModel` if
/// `b` is not a line (4 parameters) when the selector is set.
pub struct Coincident2 {
    /// Первая точка. / The first point.
    pub a: EntityId,
    /// Вторая точка, либо отрезок при `end`. / The second point, or a line when `end` is set.
    pub b: EntityId,
    /// Селектор конца отрезка `b`; `None` — точка–точка. / Endpoint selector for `b`; `None` — point–point.
    pub end: Option<LineEnd>,
    ents: SmallVec<EntityId, 2>,
}

impl Coincident2 {
    /// Создаёт совпадение точек. / Creates a point coincidence.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self {
            a,
            b,
            end: None,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }

    /// Привязывает точку `point` к концу `end` отрезка `line`.
    /// Attaches point `point` to the `end` endpoint of line `line`.
    pub fn at_line_end(point: EntityId, line: EntityId, end: LineEnd) -> Self {
        Self {
            a: point,
            b: line,
            end: Some(end),
            ents: SmallVec::from_slice(&[point, line]),
        }
    }
}

impl Constraint for Coincident2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Coincident
    }
    fn arity(&self) -> usize {
        2
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    /// Селектор конца сужает зависимость от отрезка до координат выбранного конца.
    /// The endpoint selector narrows the line dependency to the chosen endpoint coordinates.
    fn dependency_vars(&self, layout: &ParamLayout) -> Vec<VarId> {
        let mut vars = entity_vars(layout, self.a, 2);
        match self.end {
            None => {
                for v in entity_vars(layout, self.b, 2) {
                    if !vars.contains(&v) {
                        vars.push(v);
                    }
                }
            }
            Some(end) => {
                let o = end.offset();
                for local in o..o.saturating_add(2) {
                    let v = layout.var_of(self.b, local);
                    if !vars.contains(&v) {
                        vars.push(v);
                    }
                }
            }
        }
        vars
    }
    fn residual_count(&self) -> usize {
        2
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let pa = need_params(ctx, self.a, 2)?;
        let q = match self.end {
            None => p2(need_params(ctx, self.b, 2)?),
            Some(end) => line_end_point(need_params(ctx, self.b, 4)?, end)?,
        };
        let d = p2(pa) - q;
        let s = safe_scale(ctx.scale);
        put(out, 0, d.x / s)?;
        put(out, 1, d.y / s)
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        need_params(ctx, self.a, 2)?;
        let s = safe_scale(ctx.scale);
        let mut vars = entity_vars(ctx.layout, self.a, 2);
        match self.end {
            None => {
                need_params(ctx, self.b, 2)?;
                vars.extend(entity_vars(ctx.layout, self.b, 2));
                let vals = [1.0 / s, 0.0, -1.0 / s, 0.0, 0.0, 1.0 / s, 0.0, -1.0 / s];
                fill_block(out, &vars, &vals);
            }
            Some(end) => {
                need_params(ctx, self.b, 4)?;
                vars.extend(entity_vars(ctx.layout, self.b, 4));
                // Строки по 6 столбцов: [p.x, p.y, a.x, a.y, b.x, b.y]; ∂q = −I₂ на выбранном конце.
                // Rows of 6 columns: [p.x, p.y, a.x, a.y, b.x, b.y]; ∂q = −I₂ on the chosen end.
                let o = 2 + end.offset();
                let mut vals = [0.0; 12];
                vals[0] = 1.0 / s;
                vals[o] = -1.0 / s;
                vals[6 + 1] = 1.0 / s;
                vals[6 + o + 1] = -1.0 / s;
                fill_block(out, &vars, &vals);
            }
        }
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        2
    }
    /// Селектор конца хранится в `fix_targets`, чтобы переживать сериализацию:
    /// `[]` — точка–точка, `[0.0]` — начало, `[1.0]` — конец.
    /// The endpoint selector is kept in `fix_targets` so it survives serialization:
    /// `[]` — point–point, `[0.0]` — start, `[1.0]` — end.
    fn fix_targets(&self) -> &[f64] {
        match self.end {
            None => &[],
            Some(LineEnd::Start) => &[0.0],
            Some(LineEnd::End) => &[1.0],
        }
    }
}

/// Точка на кривой: знаковое расстояние до прямой или окружности, 1 невязка.
/// Point on a curve: signed distance to a line or circle, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: прямая — `cross(û, p−a)`; окружность — `|p−c| − R`.
/// `MATH.md` §4: line — `cross(û, p−a)`; circle — `|p−c| − R`.
///
/// # Допущение / Assumption
/// Параметрическая форма `p − C(t)` с переменной `t` (`MATH.md` §4, PointOnCurve)
/// требует вида сущности и её `CurveEval`, недоступных в `EvalCtx` (D-008);
/// кривая распознаётся по числу параметров (4 — прямая, 3 — окружность),
/// параметр `t` вводит верхний уровень. Прочие кривые → типизированная ошибка.
/// The parametric form `p − C(t)` with variable `t` needs the entity kind and its
/// `CurveEval`, unavailable in `EvalCtx` (D-008); the curve is recognized by its
/// parameter count (4 — line, 3 — circle), and `t` is introduced by the upper
/// level. Other curves yield a typed error.
///
/// # Ошибки / Errors
/// `DanglingRef` — отсутствующая сущность; `InvalidModel` — неподдерживаемая кривая.
/// `DanglingRef` — missing entity; `InvalidModel` — unsupported curve.
pub struct PointOnCurve2 {
    /// Точка. / The point.
    pub point: EntityId,
    /// Кривая (прямая или окружность). / The curve (a line or a circle).
    pub curve: EntityId,
    ents: SmallVec<EntityId, 2>,
}

impl PointOnCurve2 {
    /// Создаёт принадлежность точки кривой. / Creates point-on-curve membership.
    pub fn new(point: EntityId, curve: EntityId) -> Self {
        Self {
            point,
            curve,
            ents: SmallVec::from_slice(&[point, curve]),
        }
    }
}

impl Constraint for PointOnCurve2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Coincident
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
        let pp = need_params(ctx, self.point, 2)?;
        let pc = need_params(ctx, self.curve, 3)?;
        let p = p2(pp);
        let s = safe_scale(ctx.scale);
        let r = match pc.len() {
            4 => {
                let u = line2_dir(pc);
                let a = ogcs_math::Vec2 { x: pc[0], y: pc[1] };
                u.cross(p - a)
            }
            3 => (p - circle_center(pc)).norm() - circle_radius(pc),
            _ => return Err(Error::InvalidModel("unsupported curve for PointOnCurve2")),
        };
        put(out, 0, r / s)
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pp = need_params(ctx, self.point, 2)?;
        let pc = need_params(ctx, self.curve, 3)?;
        let p = p2(pp);
        let s = safe_scale(ctx.scale);
        let mut vars = entity_vars(ctx.layout, self.point, 2);
        let mut vals: Vec<f64> = Vec::new();
        match pc.len() {
            4 => {
                let u = line2_dir(pc);
                let a = ogcs_math::Vec2 { x: pc[0], y: pc[1] };
                let w = p - a;
                // ∂r/∂p = perp(û); ∂r/∂û = −perp(w); далее цепное правило прямой.
                // ∂r/∂p = perp(û); ∂r/∂û = −perp(w); then the line chain rule.
                let gp = u.perp() * (1.0 / s);
                vals.extend_from_slice(&[gp.x, gp.y]);
                vars.extend(entity_vars(ctx.layout, self.curve, 4));
                // ∂r/∂a = −perp(û) — прямая зависимость от начала прямой;
                // поверх неё действует цепное правило по û.
                // ∂r/∂a = −perp(û) — a direct dependence on the line start;
                // the chain rule over û is added on top of it.
                let mut gl = line_chain(w.perp() * (-1.0 / s), pc);
                if let Some(v) = gl.get_mut(0) {
                    *v -= gp.x;
                }
                if let Some(v) = gl.get_mut(1) {
                    *v -= gp.y;
                }
                vals.extend_from_slice(&gl);
            }
            3 => {
                let c = circle_center(pc);
                let d = p - c;
                let l = d.norm();
                let w = if l > EPS_GUARD {
                    d * (1.0 / l)
                } else {
                    ogcs_math::Vec2 { x: 0.0, y: 0.0 }
                };
                vals.extend_from_slice(&[w.x / s, w.y / s]);
                vars.extend(entity_vars(ctx.layout, self.curve, 3));
                vals.extend_from_slice(&[-w.x / s, -w.y / s, -1.0 / s]);
            }
            _ => return Err(Error::InvalidModel("unsupported curve for PointOnCurve2")),
        }
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
    fn analytic_hint(&self) -> Option<crate::constraint::AnalyticPattern> {
        Some(crate::constraint::AnalyticPattern::PointOnLineDistance)
    }
}

#[cfg(test)]
mod tests {
    use super::{Coincident2, LineEnd, PointOnCurve2};
    use crate::constraint::Constraint;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn coincident2_normal_zero_when_equal() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[1.0, 2.0]), (id[1], 2, &[1.0, 2.0])]);
        let con = Coincident2::new(id[0], id[1]);
        let mut r = [9.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert!(close(r[1], 0.0));
        assert_eq!(con.dof_removed(), 2);
        fd_check(&con, &c);
    }

    #[test]
    fn coincident2_boundary_offset_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[3.0, 4.0])]);
        let con = Coincident2::new(id[0], id[1]);
        let mut r = [0.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], -3.0));
        assert!(close(r[1], -4.0));
        fd_check(&con, &c);
    }

    #[test]
    fn coincident2_missing_entity_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0])]);
        let con = Coincident2::new(id[0], id[1]);
        let mut r = [0.0; 2];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn coincident2_line_end_start_zero_at_start() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 4, &[0.0, 0.0, 4.0, 0.0])]);
        let con = Coincident2::at_line_end(id[0], id[1], LineEnd::Start);
        let mut r = [9.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert!(close(r[1], 0.0));
        assert_eq!(con.dof_removed(), 2);
        fd_check(&con, &c);
    }

    #[test]
    fn coincident2_line_end_end_offset_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[4.0, 1.0]), (id[1], 4, &[0.0, 0.0, 4.0, 0.0])]);
        let con = Coincident2::at_line_end(id[0], id[1], LineEnd::End);
        let mut r = [0.0; 2];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        assert!(close(r[1], 1.0));
        fd_check(&con, &c);
    }

    #[test]
    fn coincident2_line_end_rejects_non_line() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 3, &[0.0, 0.0, 2.0])]);
        let con = Coincident2::at_line_end(id[0], id[1], LineEnd::End);
        let mut r = [0.0; 2];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn coincident2_line_end_depends_only_on_selected_endpoint() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 4, &[0.0, 0.0, 4.0, 0.0])]);
        let l = c.layout();
        let start = Coincident2::at_line_end(id[0], id[1], LineEnd::Start);
        assert_eq!(
            start.dependency_vars(l),
            vec![
                l.var_of(id[0], 0),
                l.var_of(id[0], 1),
                l.var_of(id[1], 0),
                l.var_of(id[1], 1),
            ]
        );
        let end = Coincident2::at_line_end(id[0], id[1], LineEnd::End);
        assert_eq!(
            end.dependency_vars(l),
            vec![
                l.var_of(id[0], 0),
                l.var_of(id[0], 1),
                l.var_of(id[1], 2),
                l.var_of(id[1], 3),
            ]
        );
    }

    #[test]
    fn coincident2_point_point_depends_on_all_coordinates() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[3.0, 4.0])]);
        let l = c.layout();
        let con = Coincident2::new(id[0], id[1]);
        assert_eq!(
            con.dependency_vars(l),
            vec![
                l.var_of(id[0], 0),
                l.var_of(id[0], 1),
                l.var_of(id[1], 0),
                l.var_of(id[1], 1),
            ]
        );
    }

    #[test]
    fn point_on_curve2_normal_on_line() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[2.0, 0.0]), (id[1], 4, &[0.0, 0.0, 4.0, 0.0])]);
        let con = PointOnCurve2::new(id[0], id[1]);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn point_on_curve2_boundary_on_circle() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[3.0, 0.0]), (id[1], 3, &[0.0, 0.0, 2.0])]);
        let con = PointOnCurve2::new(id[0], id[1]);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 1.0));
        fd_check(&con, &c);
    }

    #[test]
    fn point_on_curve2_unsupported_curve_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 5, &[0.0; 5])]);
        let con = PointOnCurve2::new(id[0], id[1]);
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }
}
