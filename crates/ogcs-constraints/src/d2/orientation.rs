// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/orientation.rs
// Назначение: ориентационные ограничения 2D: горизонталь, вертикаль, параллельность,
//             перпендикулярность, коллинеарность.
// Purpose   : 2D orientation constraints: horizontal, vertical, parallel,
//             perpendicular, collinear.
//
// Математика: MATH.md §4 (Horizontal: û_y; Vertical: û_x; Parallel: cross(û,v̂),
//             1 ур.; Perpendicular: dot(û,v̂); Collinear как PointOnLine), §0 (P_u)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff.

use crate::constraint::{entity_vars, fill_block, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    line2_dir, line_chain, need_params, p2, put, safe_scale, scale_residual, ResidualKind,
};
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, SmallVec};
use ogcs_math::Vec2;

/// Горизонтальность прямой: `û_y`, 1 невязка.
/// Line horizontality: `û_y`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂û = (0,1)`; угловая невязка масштабируется `·s` (§3.6).
/// `MATH.md` §4: `∂û = (0,1)`; the angular residual is scaled `·s` (§3.6).
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей прямой. / `DanglingRef` for a missing line.
pub struct Horizontal2 {
    /// Прямая. / The line.
    pub line: EntityId,
    ents: SmallVec<EntityId, 1>,
}

impl Horizontal2 {
    /// Создаёт горизонтальность. / Creates a horizontality constraint.
    pub fn new(line: EntityId) -> Self {
        Self {
            line,
            ents: SmallVec::from_slice(&[line]),
        }
    }
}

impl Constraint for Horizontal2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Horizontal
    }
    fn arity(&self) -> usize {
        1
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        1
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let p = need_params(ctx, self.line, 4)?;
        put(
            out,
            0,
            scale_residual(line2_dir(p).y, ResidualKind::Angle, ctx.scale),
        )
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let p = need_params(ctx, self.line, 4)?;
        let g = Vec2 {
            x: 0.0,
            y: safe_scale(ctx.scale),
        };
        let vars = entity_vars(ctx.layout, self.line, 4);
        let vals = line_chain(g, p);
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

/// Вертикальность прямой: `û_x`, 1 невязка.
/// Line verticality: `û_x`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂û = (1,0)`. / `MATH.md` §4: the same derivative.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей прямой. / `DanglingRef` for a missing line.
pub struct Vertical2 {
    /// Прямая. / The line.
    pub line: EntityId,
    ents: SmallVec<EntityId, 1>,
}

impl Vertical2 {
    /// Создаёт вертикальность. / Creates a verticality constraint.
    pub fn new(line: EntityId) -> Self {
        Self {
            line,
            ents: SmallVec::from_slice(&[line]),
        }
    }
}

impl Constraint for Vertical2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Vertical
    }
    fn arity(&self) -> usize {
        1
    }
    fn entities(&self) -> &[EntityId] {
        &self.ents
    }
    fn residual_count(&self) -> usize {
        1
    }
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let p = need_params(ctx, self.line, 4)?;
        put(
            out,
            0,
            scale_residual(line2_dir(p).x, ResidualKind::Angle, ctx.scale),
        )
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let p = need_params(ctx, self.line, 4)?;
        let g = Vec2 {
            x: safe_scale(ctx.scale),
            y: 0.0,
        };
        let vars = entity_vars(ctx.layout, self.line, 4);
        let vals = line_chain(g, p);
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

/// Параллельность двух прямых: **одна** невязка `cross(û, v̂)`.
/// Parallelism of two lines: a **single** residual `cross(û, v̂)`.
///
/// # Математика / Math
/// `MATH.md` §3.2, §4: две невязки избыточны; `∂û = (v̂_y, −v̂_x)`,
/// `∂v̂ = perp(û)ᵀ`.
/// `MATH.md` §3.2, §4: two residuals would be redundant; the same derivatives.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей прямой. / `DanglingRef` for a missing line.
pub struct Parallel2 {
    /// Первая прямая. / The first line.
    pub a: EntityId,
    /// Вторая прямая. / The second line.
    pub b: EntityId,
    ents: SmallVec<EntityId, 2>,
}

impl Parallel2 {
    /// Создаёт параллельность. / Creates a parallelism constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self {
            a,
            b,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }
}

impl Constraint for Parallel2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Parallel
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
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let r = line2_dir(pa).cross(line2_dir(pb));
        put(out, 0, scale_residual(r, ResidualKind::Angle, ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let u = line2_dir(pa);
        let v = line2_dir(pb);
        let s = safe_scale(ctx.scale);
        let gu = Vec2 { x: v.y, y: -v.x } * s;
        let gv = u.perp() * s;
        let mut vars = entity_vars(ctx.layout, self.a, 4);
        vars.extend(entity_vars(ctx.layout, self.b, 4));
        let mut vals = line_chain(gu, pa).to_vec();
        vals.extend_from_slice(&line_chain(gv, pb));
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy> {
        // Направление прямой не определено при нулевой длине.
        // A line's direction is undefined at zero length.
        let eps = ctx.tol.abs_linear(ctx.scale);
        for &e in &self.ents {
            let Ok(p) = need_params(ctx, e, 4) else {
                continue;
            };
            let dx = p[2] - p[0];
            let dy = p[3] - p[1];
            if dx.hypot(dy) < eps {
                return Some(Degeneracy::ZeroLength { e });
            }
        }
        None
    }
}

/// Перпендикулярность двух прямых: `dot(û, v̂)`, 1 невязка.
/// Perpendicularity of two lines: `dot(û, v̂)`, 1 residual.
///
/// # Математика / Math
/// `MATH.md` §4: `∂û = v̂ᵀ`, `∂v̂ = ûᵀ`. / `MATH.md` §4: the same derivatives.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей прямой. / `DanglingRef` for a missing line.
pub struct Perpendicular2 {
    /// Первая прямая. / The first line.
    pub a: EntityId,
    /// Вторая прямая. / The second line.
    pub b: EntityId,
    ents: SmallVec<EntityId, 2>,
}

impl Perpendicular2 {
    /// Создаёт перпендикулярность. / Creates a perpendicularity constraint.
    pub fn new(a: EntityId, b: EntityId) -> Self {
        Self {
            a,
            b,
            ents: SmallVec::from_slice(&[a, b]),
        }
    }
}

impl Constraint for Perpendicular2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Perpendicular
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
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let r = line2_dir(pa).dot(line2_dir(pb));
        put(out, 0, scale_residual(r, ResidualKind::Angle, ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pa = need_params(ctx, self.a, 4)?;
        let pb = need_params(ctx, self.b, 4)?;
        let u = line2_dir(pa);
        let v = line2_dir(pb);
        let s = safe_scale(ctx.scale);
        let mut vars = entity_vars(ctx.layout, self.a, 4);
        vars.extend(entity_vars(ctx.layout, self.b, 4));
        let mut vals = line_chain(v * s, pa).to_vec();
        vals.extend_from_slice(&line_chain(u * s, pb));
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

/// Коллинеарность точки и прямой: `cross(û, p−a)`, как PointOnLine.
/// Collinearity of a point and a line: `cross(û, p−a)`, as PointOnLine.
///
/// # Математика / Math
/// `MATH.md` §4: `∂p = perp(û)ᵀ`, `∂û = −perp(w)ᵀ`.
/// `MATH.md` §4: the same derivatives.
///
/// # Ошибки / Errors
/// `DanglingRef` для отсутствующей сущности. / `DanglingRef` for a missing entity.
pub struct Collinear2 {
    /// Точка. / The point.
    pub point: EntityId,
    /// Прямая. / The line.
    pub line: EntityId,
    ents: SmallVec<EntityId, 2>,
}

impl Collinear2 {
    /// Создаёт коллинеарность. / Creates a collinearity constraint.
    pub fn new(point: EntityId, line: EntityId) -> Self {
        Self {
            point,
            line,
            ents: SmallVec::from_slice(&[point, line]),
        }
    }
}

impl Constraint for Collinear2 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Collinear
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
        let pl = need_params(ctx, self.line, 4)?;
        let a = Vec2 { x: pl[0], y: pl[1] };
        let r = line2_dir(pl).cross(p2(pp) - a);
        put(out, 0, scale_residual(r, ResidualKind::Length, ctx.scale))
    }
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        let pp = need_params(ctx, self.point, 2)?;
        let pl = need_params(ctx, self.line, 4)?;
        let u = line2_dir(pl);
        let a = Vec2 { x: pl[0], y: pl[1] };
        let w = p2(pp) - a;
        let s = safe_scale(ctx.scale);
        let gp = u.perp() * (1.0 / s);
        let mut vars = entity_vars(ctx.layout, self.point, 2);
        let mut vals = vec![gp.x, gp.y];
        vars.extend(entity_vars(ctx.layout, self.line, 4));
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
        fill_block(out, &vars, &vals);
        Ok(())
    }
    fn dof_removed(&self) -> usize {
        1
    }
}

#[cfg(test)]
mod tests {
    use super::{Collinear2, Horizontal2, Parallel2, Perpendicular2, Vertical2};
    use crate::constraint::Constraint;
    use crate::testutil::{ctx, eids, fd_check};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn horizontal2_normal_zero_for_horizontal_line() {
        let id = eids(1);
        let c = ctx(&[(id[0], 4, &[0.0, 1.0, 3.0, 1.0])]);
        let con = Horizontal2::new(id[0]);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn vertical2_boundary_tilted_line_and_fd() {
        let id = eids(1);
        let c = ctx(&[(id[0], 4, &[0.0, 0.0, 3.0, 4.0])]);
        let con = Vertical2::new(id[0]);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.6));
        fd_check(&con, &c);
    }

    #[test]
    fn horizontal2_missing_line_errors() {
        let id = eids(1);
        let c = ctx(&[]);
        let con = Horizontal2::new(id[0]);
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn parallel2_normal_single_residual_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 3.0, 4.0]),
            (id[1], 4, &[1.0, 1.0, 4.0, 5.0]),
        ]);
        let con = Parallel2::new(id[0], id[1]);
        assert_eq!(con.residual_count(), 1);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn parallel2_boundary_crossed_lines_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 1.0, 0.0]),
            (id[1], 4, &[0.0, 0.0, 0.0, 1.0]),
        ]);
        let con = Parallel2::new(id[0], id[1]);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 1.0));
        fd_check(&con, &c);
    }

    #[test]
    fn perpendicular2_normal_zero_and_fd() {
        let id = eids(2);
        let c = ctx(&[
            (id[0], 4, &[0.0, 0.0, 1.0, 0.0]),
            (id[1], 4, &[0.0, 0.0, 0.0, 1.0]),
        ]);
        let con = Perpendicular2::new(id[0], id[1]);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn perpendicular2_missing_line_errors() {
        let id = eids(2);
        let c = ctx(&[(id[0], 4, &[0.0, 0.0, 1.0, 0.0])]);
        let con = Perpendicular2::new(id[0], id[1]);
        let mut r = [0.0; 1];
        assert!(con.residuals(&c.eval(), &mut r).is_err());
    }

    #[test]
    fn collinear2_normal_on_line_and_fd() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[2.0, 2.0]), (id[1], 4, &[0.0, 0.0, 4.0, 4.0])]);
        let con = Collinear2::new(id[0], id[1]);
        let mut r = [9.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(close(r[0], 0.0));
        fd_check(&con, &c);
    }

    #[test]
    fn collinear2_boundary_degenerate_line_stays_finite() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[1.0, 1.0]), (id[1], 4, &[2.0, 2.0, 2.0, 2.0])]);
        let con = Collinear2::new(id[0], id[1]);
        let mut r = [0.0; 1];
        con.residuals(&c.eval(), &mut r).unwrap();
        assert!(r[0].is_finite());
    }
}
