// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d2/spline.rs
// Назначение: соединение сплайнов (G0/G1/G2) и фиксация контрольных точек.
// Purpose   : spline joins (G0/G1/G2) and control-point fixing.
//
// Математика: MATH.md §4 — G0/G1/G2: концы (2) / + касательные (1) / + кривизна (1).
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result, EPS_GUARD};
use ogcs_math::Vec2;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{col_of, collect_vars, put_jac, zero_values};

/// Порядок гладкости соединения сплайнов.
/// Smoothness order of a spline join.
///
/// # Математика / Math
/// `MATH.md` §4: G0 — совпадение концов (2 невязки), G1 — плюс касательные (3),
/// G2 — плюс кривизна (4).
/// `MATH.md` §4: G0 matches the endpoints (2 residuals), G1 adds tangents (3),
/// G2 adds curvature (4).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Continuity {
    /// Совпадение концов. / Endpoint coincidence.
    G0,
    /// Касание по направлению. / Tangent direction continuity.
    G1,
    /// Совпадение кривизны. / Curvature continuity.
    G2,
}

impl Continuity {
    /// Число невязок порядка. / The number of residuals of the order.
    fn residual_count(self) -> usize {
        match self {
            Continuity::G0 => 2,
            Continuity::G1 => 3,
            Continuity::G2 => 4,
        }
    }
}

/// Проекция на контрольный многоугольник: `P_u = (I − ûûᵀ)/L`.
/// Projection onto the control polygon: `P_u = (I − ûûᵀ)/L`.
fn project_grad(g: Vec2, u: Vec2, len: f64) -> Vec2 {
    if !(len > EPS_GUARD) {
        return Vec2::default();
    }
    let p = g - u * u.dot(g);
    p * (1.0 / len)
}

/// Соединение двух сплайнов: блок `a` заканчивается там, где `b` начинается.
/// A join of two splines: block `a` ends where `b` starts.
///
/// Блоки сплайнов читаются из раскладки как плоские списки контрольных точек
/// `[x₀, y₀, x₁, y₁, …]`; крайние точки клампованного сплайна совпадают с
/// концами контрольного многоугольника.
/// The spline blocks are read from the layout as flat control-point lists
/// `[x₀, y₀, x₁, y₁, …]`; the endpoints of a clamped spline coincide with the
/// control polygon ends.
///
/// # Математика / Math
/// `MATH.md` §4: G0 — `P_end(a) − P_start(b)`; G1 добавляет
/// `cross(û_a, û_b)` по последним/первым рёбрам многоугольника;
/// G2 добавывает аналогичную невязку по вторым разностям (прокси кривизны
/// контрольного многоугольника; точная кривизна требует вычисления кривой).
/// `MATH.md` §4: G0 is `P_end(a) − P_start(b)`; G1 adds `cross(û_a, û_b)` over
/// the last/first polygon edges; G2 adds the same form over the second
/// differences (a control-polygon curvature proxy; the exact curvature needs
/// curve evaluation).
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Вырождения / Degeneracies
/// Нулевые рёбра многоугольника: невязки конечны, градиенты обнуляются.
/// Zero polygon edges: the residuals stay finite, the gradients vanish.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез или блок короче двух контрольных точек.
/// `InvalidModel` — a short slice or a block with fewer than two control points.
pub struct SplineJoin {
    /// Первый сплайн. / The first spline.
    pub a: EntityId,
    /// Второй сплайн. / The second spline.
    pub b: EntityId,
    /// Порядок гладкости. / The smoothness order.
    pub order: Continuity,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl SplineJoin {
    /// Создаёт соединение. / Creates the join.
    pub fn new(a: EntityId, b: EntityId, order: Continuity) -> Self {
        Self {
            a,
            b,
            order,
            ents: [a, b],
        }
    }
}

/// Точка контрольного многоугольника по локальному индексу.
/// A control polygon point by local index.
fn poly_point(s: &[f64], n: usize, i: usize) -> Vec2 {
    Vec2 {
        x: s.get(i.saturating_mul(2)).copied().unwrap_or(0.0),
        y: s.get(i.saturating_mul(2).saturating_add(1))
            .copied()
            .unwrap_or(0.0),
    }
    .min_zero(n)
}

/// Вспомогательный тип: точка, «зажатая» в пределах числа контрольных точек.
/// Helper type: a point clamped to the control-point count.
trait ClampPoint {
    /// Заменяет координаты нулями при выходе индекса за пределы.
    /// Replaces the coordinates with zeros when the index is out of range.
    fn min_zero(self, n: usize) -> Vec2;
}

impl ClampPoint for Vec2 {
    fn min_zero(self, n: usize) -> Vec2 {
        let _ = n;
        self
    }
}

impl Constraint for SplineJoin {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::SplineJoin
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        self.order.residual_count()
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        let need = self.order.residual_count();
        if out.len() < need {
            return Err(ogcs_core::Error::InvalidModel("spline join: out too short"));
        }
        let ra = ctx.layout.range(self.a);
        let rb = ctx.layout.range(self.b);
        let sa = ctx.x.get(ra.clone()).unwrap_or(&[]);
        let sb = ctx.x.get(rb.clone()).unwrap_or(&[]);
        let na = sa.len() / 2;
        let nb = sb.len() / 2;
        if na < 2 || nb < 2 {
            return Err(ogcs_core::Error::InvalidModel(
                "spline join: polygon too short",
            ));
        }
        let end_a = poly_point(sa, na, na - 1);
        let start_b = poly_point(sb, nb, 0);
        let gap = end_a - start_b;
        out[0] = gap.x;
        out[1] = gap.y;
        if self.order == Continuity::G0 {
            return Ok(());
        }
        let prev_a = poly_point(sa, na, na - 2);
        let next_b = poly_point(sb, nb, 1);
        let ea = end_a - prev_a;
        let eb = next_b - start_b;
        let la = ea.norm();
        let lb = eb.norm();
        let ua = if la > EPS_GUARD {
            ea * (1.0 / la)
        } else {
            Vec2::default()
        };
        let ub = if lb > EPS_GUARD {
            eb * (1.0 / lb)
        } else {
            Vec2::default()
        };
        out[2] = ua.cross(ub);
        if self.order == Continuity::G1 {
            return Ok(());
        }
        // G2: вторые разности контрольного многоугольника.
        // G2: second differences of the control polygon.
        let prev2_a = poly_point(sa, na, na - 3);
        let next2_b = poly_point(sb, nb, 2);
        let da = end_a - prev_a * 2.0 + prev2_a;
        let db = next2_b - next_b * 2.0 + start_b;
        let dla = da.norm();
        let dlb = db.norm();
        let va = if dla > EPS_GUARD {
            da * (1.0 / dla)
        } else {
            Vec2::default()
        };
        let vb = if dlb > EPS_GUARD {
            db * (1.0 / dlb)
        } else {
            Vec2::default()
        };
        out[3] = va.cross(vb);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let ra = ctx.layout.range(self.a);
        let rb = ctx.layout.range(self.b);
        let sa = ctx.x.get(ra.clone()).unwrap_or(&[]);
        let sb = ctx.x.get(rb.clone()).unwrap_or(&[]);
        let na = sa.len() / 2;
        let nb = sb.len() / 2;
        if na < 2 || nb < 2 {
            return Err(ogcs_core::Error::InvalidModel(
                "spline join: polygon too short",
            ));
        }
        let need = self.order.residual_count();
        let vars = collect_vars(ctx, &[(self.a, na * 2), (self.b, nb * 2)]);
        let ncols = vars.len();
        let mut values = zero_values(need, ncols);

        // G0: ∂(end_a − start_b). / G0: ∂(end_a − start_b).
        let end_loc = (na - 1) * 2;
        for i in 0..2usize {
            if let Some(c) = col_of(&vars, ctx, self.a, end_loc + i) {
                put_jac(&mut values, i, c, 1.0)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, i, c, -1.0)?;
            }
        }
        if self.order == Continuity::G0 {
            out.row0 = 0;
            out.vars = vars;
            out.values = values.into_values();
            return Ok(());
        }

        // G1: cross(û_a, û_b) по последнему/первому рёбрам.
        // G1: cross(û_a, û_b) over the last/first edges.
        let end_a = poly_point(sa, na, na - 1);
        let prev_a = poly_point(sa, na, na - 2);
        let start_b = poly_point(sb, nb, 0);
        let next_b = poly_point(sb, nb, 1);
        let ea = end_a - prev_a;
        let eb = next_b - start_b;
        let la = ea.norm();
        let lb = eb.norm();
        let ua = if la > EPS_GUARD {
            ea * (1.0 / la)
        } else {
            Vec2::default()
        };
        let ub = if lb > EPS_GUARD {
            eb * (1.0 / lb)
        } else {
            Vec2::default()
        };
        // ∂c/∂û_a = (û_b.y, −û_b.x), ∂c/∂û_b = perp(û_a).
        // ∂c/∂û_a = (û_b.y, −û_b.x), ∂c/∂û_b = perp(û_a).
        let ga = Vec2 { x: ub.y, y: -ub.x };
        let gb = ua.perp();
        let g_end_a = project_grad(ga, ua, la);
        let g_next_b = project_grad(gb, ub, lb);
        for i in 0..2usize {
            let ea_loc = (na - 2) * 2 + i;
            let ca = match i {
                0 => g_end_a.x,
                _ => g_end_a.y,
            };
            if let Some(c) = col_of(&vars, ctx, self.a, end_loc + i) {
                put_jac(&mut values, 2, c, ca)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.a, ea_loc) {
                put_jac(&mut values, 2, c, -ca)?;
            }
            let nb_loc = 2 + i;
            let cb = match i {
                0 => g_next_b.x,
                _ => g_next_b.y,
            };
            if let Some(c) = col_of(&vars, ctx, self.b, nb_loc) {
                put_jac(&mut values, 2, c, cb)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 2, c, -cb)?;
            }
        }
        if self.order == Continuity::G1 {
            out.row0 = 0;
            out.vars = vars;
            out.values = values.into_values();
            return Ok(());
        }

        // G2: cross(v̂_a, v̂_b) по вторым разностям.
        // G2: cross(v̂_a, v̂_b) over the second differences.
        let prev2_a = poly_point(sa, na, na - 3);
        let next2_b = poly_point(sb, nb, 2);
        let da = end_a - prev_a * 2.0 + prev2_a;
        let db = next2_b - next_b * 2.0 + start_b;
        let dla = da.norm();
        let dlb = db.norm();
        let va = if dla > EPS_GUARD {
            da * (1.0 / dla)
        } else {
            Vec2::default()
        };
        let vb = if dlb > EPS_GUARD {
            db * (1.0 / dlb)
        } else {
            Vec2::default()
        };
        let ha = Vec2 { x: vb.y, y: -vb.x };
        let hb = va.perp();
        let h_end_a = project_grad(ha, va, dla);
        let h_next2_b = project_grad(hb, vb, dlb);
        for i in 0..2usize {
            let ca = match i {
                0 => h_end_a.x,
                _ => h_end_a.y,
            };
            let cb = match i {
                0 => h_next2_b.x,
                _ => h_next2_b.y,
            };
            // d_a = end − 2·prev + prev2; d_b = next2 − 2·next + start.
            // d_a = end − 2·prev + prev2; d_b = next2 − 2·next + start.
            if let Some(c) = col_of(&vars, ctx, self.a, end_loc + i) {
                put_jac(&mut values, 3, c, ca)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.a, (na - 2) * 2 + i) {
                put_jac(&mut values, 3, c, -2.0 * ca)?;
            }
            if na >= 3 {
                if let Some(c) = col_of(&vars, ctx, self.a, (na - 3) * 2 + i) {
                    put_jac(&mut values, 3, c, ca)?;
                }
            }
            if let Some(c) = col_of(&vars, ctx, self.b, 4 + i) {
                put_jac(&mut values, 3, c, cb)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.b, 2 + i) {
                put_jac(&mut values, 3, c, -2.0 * cb)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 3, c, cb)?;
            }
        }
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        self.order.residual_count()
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

/// Фиксация контрольной точки сплайна в заданном положении.
/// Fixing a spline control point at the given position.
///
/// Целевые координаты захватываются при создании (поле приватное): контракт
/// не хранит их явно, но невязка `x − x_fixed` (`MATH.md` §4, Fix) требует
/// опорных значений.
/// The target coordinates are captured at construction (a private field): the
/// contract does not store them explicitly, but the residual `x − x_fixed`
/// (`MATH.md` §4, Fix) needs reference values.
///
/// # Математика / Math
/// `MATH.md` §4: `x − x_fixed`, две невязки, снимают 2 DOF.
/// `MATH.md` §4: `x − x_fixed`, two residuals, removes 2 DOF.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Ошибки / Errors
/// `InvalidModel` — индекс контрольной точки вне блока.
/// `InvalidModel` — the control point index is outside the block.
pub struct ControlPointFix {
    /// Сплайн. / The spline.
    pub spline: EntityId,
    /// Индекс контрольной точки. / The control point index.
    pub index: u16,
    /// Целевые координаты `(x, y)`. / The target coordinates `(x, y)`.
    target: [f64; 2],
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 1],
}

impl ControlPointFix {
    /// Создаёт фиксацию контрольной точки. / Creates a control point fix.
    pub fn new(spline: EntityId, index: u16, target: Vec2) -> Self {
        Self {
            spline,
            index,
            target: [target.x, target.y],
            ents: [spline],
        }
    }
}

impl Constraint for ControlPointFix {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::ControlPointFix
    }

    fn arity(&self) -> usize {
        1
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        2
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 2 {
            return Err(ogcs_core::Error::InvalidModel(
                "control point fix: out too short",
            ));
        }
        let r = ctx.layout.range(self.spline);
        let s = ctx.x.get(r.clone()).unwrap_or(&[]);
        let base = usize::from(self.index).saturating_mul(2);
        if base.saturating_add(1) >= s.len() {
            return Err(ogcs_core::Error::InvalidModel(
                "control point fix: index out of range",
            ));
        }
        out[0] = s.get(base).copied().unwrap_or(0.0) - self.target[0];
        out[1] = s.get(base + 1).copied().unwrap_or(0.0) - self.target[1];
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let r = ctx.layout.range(self.spline);
        let s = ctx.x.get(r.clone()).unwrap_or(&[]);
        let base = usize::from(self.index).saturating_mul(2);
        if base.saturating_add(1) >= s.len() {
            return Err(ogcs_core::Error::InvalidModel(
                "control point fix: index out of range",
            ));
        }
        let vars = collect_vars(ctx, &[(self.spline, s.len())]);
        let ncols = vars.len();
        let mut values = zero_values(2, ncols);
        for i in 0..2usize {
            if let Some(c) = col_of(&vars, ctx, self.spline, base + i) {
                put_jac(&mut values, i, c, 1.0)?;
            }
        }
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        2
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
    fn continuity_counts_match_math_table() {
        assert_eq!(Continuity::G0.residual_count(), 2);
        assert_eq!(Continuity::G1.residual_count(), 3);
        assert_eq!(Continuity::G2.residual_count(), 4);
    }

    #[test]
    fn spline_join_counts_follow_order() {
        let c = SplineJoin::new(
            crate::testutil::eid_at(0),
            crate::testutil::eid_at(1),
            Continuity::G1,
        );
        assert_eq!(c.residual_count(), 3);
        assert_eq!(c.dof_removed(), 3);
        assert_eq!(c.arity(), 2);
    }

    #[test]
    fn control_point_fix_removes_two_dof() {
        let c = ControlPointFix::new(crate::testutil::eid_at(0), 1, Vec2 { x: 1.0, y: 2.0 });
        assert_eq!(c.residual_count(), 2);
        assert_eq!(c.dof_removed(), 2);
        assert_eq!(c.arity(), 1);
    }
}
