// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/mates.rs
// Назначение: составные сопряжения — вставка/шарнир, призма, ширина.
// Purpose   : composite mates — insert/revolute, slider, width.
//
// Математика: MATH.md §5 — Insert/Revolute: совпадение опорных точек (3) + оси (2);
//             Slider: оси + запрет поворота + боковой сдвиг; Width: симметрия.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result, EPS_GUARD};
use ogcs_math::Vec3;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::d2::distance::Value;
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    col_of, collect_vars, complement_basis, dir_chart, dir_dphi, dir_dtheta, put_jac, zero_values,
};

/// Число параметров блока оси/плоскости: начало (3) + карта направления (2).
/// Axis/plane block parameter count: origin (3) + direction chart (2).
const AXIS_PARAMS: usize = 5;
/// Локальный индекс азимута. / Local index of the azimuth.
const A_THETA: usize = 3;
/// Локальный индекс возвышения. / Local index of the elevation.
const A_PHI: usize = 4;

/// Начало оси/плоскости. / The axis/plane origin.
fn origin_of(ctx: &EvalCtx, e: EntityId) -> Vec3 {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    Vec3 {
        x: s.first().copied().unwrap_or(0.0),
        y: s.get(1).copied().unwrap_or(0.0),
        z: s.get(2).copied().unwrap_or(0.0),
    }
}

/// Углы направления оси/плоскости. / The axis/plane direction angles.
fn angles_of(ctx: &EvalCtx, e: EntityId) -> (f64, f64) {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    (
        s.get(A_THETA).copied().unwrap_or(0.0),
        s.get(A_PHI).copied().unwrap_or(0.0),
    )
}

/// Общая реализация «совпадение опорных точек + соосность».
/// Shared implementation of “base-point coincidence + coaxiality”.
fn insert_residuals(
    ctx: &EvalCtx,
    axis_a: EntityId,
    axis_b: EntityId,
    flip: bool,
    out: &mut [f64],
) {
    let oa = origin_of(ctx, axis_a);
    let ob = origin_of(ctx, axis_b);
    let (ta, pa) = angles_of(ctx, axis_a);
    let (tb, pb) = angles_of(ctx, axis_b);
    let a_dir = dir_chart(ta, pa);
    let mut b_dir = dir_chart(tb, pb);
    if flip {
        b_dir = b_dir * -1.0;
    }
    let d = oa - ob;
    out[0] = d.x;
    out[1] = d.y;
    out[2] = d.z;
    let (e1, e2) = complement_basis(a_dir);
    out[3] = e1.dot(b_dir);
    out[4] = e2.dot(b_dir);
}

/// Общая сборка якобиана для «точек + осей».
/// Shared Jacobian assembly for the “points + axes” residual set.
fn insert_jacobian(
    ctx: &EvalCtx,
    axis_a: EntityId,
    axis_b: EntityId,
    flip: bool,
    out: &mut ogcs_autodiff::JacobianBlock,
) -> Result<()> {
    let (ta, pa) = angles_of(ctx, axis_a);
    let (tb, pb) = angles_of(ctx, axis_b);
    let a_dir = dir_chart(ta, pa);
    let sign = if flip { -1.0 } else { 1.0 };
    let (e1, e2) = complement_basis(a_dir);
    let bt = dir_dtheta(tb, pb) * sign;
    let bp = dir_dphi(tb, pb) * sign;
    let vars = collect_vars(ctx, &[(axis_a, AXIS_PARAMS), (axis_b, AXIS_PARAMS)]);
    let ncols = vars.len();
    let mut values = zero_values(5, ncols);
    // Совпадение опорных точек: ∂/∂o_a = I, ∂/∂o_b = −I.
    // Base-point coincidence: ∂/∂o_a = I, ∂/∂o_b = −I.
    for i in 0..3usize {
        if let Some(c) = col_of(&vars, ctx, axis_a, i) {
            put_jac(&mut values, i, c, 1.0)?;
        }
        if let Some(c) = col_of(&vars, ctx, axis_b, i) {
            put_jac(&mut values, i, c, -1.0)?;
        }
    }
    // Оси: базис {e₁,e₂} заморожен, производные только по направлению `b`.
    // Axes: the basis {e₁,e₂} is frozen, derivatives only w.r.t. direction `b`.
    if let Some(c) = col_of(&vars, ctx, axis_b, A_THETA) {
        put_jac(&mut values, 3, c, e1.dot(bt))?;
        put_jac(&mut values, 4, c, e2.dot(bt))?;
    }
    if let Some(c) = col_of(&vars, ctx, axis_b, A_PHI) {
        put_jac(&mut values, 3, c, e1.dot(bp))?;
        put_jac(&mut values, 4, c, e2.dot(bp))?;
    }
    out.row0 = 0;
    out.vars = vars;
    out.values = values.into_values();
    Ok(())
}

/// Вставка: совпадение опорных точек и соосность, остаётся вращение.
/// Insert mate: base-point coincidence and coaxiality, rotation remains.
///
/// # Математика / Math
/// `MATH.md` §5: 5 невязок, снимают 5 DOF (остаётся вращение вокруг оси).
/// `MATH.md` §5: five residuals removing 5 DOF (rotation about the axis remains).
///
/// # Раскладка оси / Axis layout
/// Пять параметров: начало `(x, y, z)` и направление `(θ, φ)` в карте `S²`.
/// Five parameters: the origin `(x, y, z)` and direction `(θ, φ)` on `S²`.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short output slice.
pub struct InsertMate {
    /// Первая ось. / The first axis.
    pub axis_a: EntityId,
    /// Вторая ось. / The second axis.
    pub axis_b: EntityId,
    /// Инвертировать направление второй оси. / Flip the second axis direction.
    pub flip: bool,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl InsertMate {
    /// Создаёт сопряжение. / Creates the mate.
    pub fn new(axis_a: EntityId, axis_b: EntityId, flip: bool) -> Self {
        Self {
            axis_a,
            axis_b,
            flip,
            ents: [axis_a, axis_b],
        }
    }
}

impl Constraint for InsertMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Insert
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        5
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 5 {
            return Err(ogcs_core::Error::InvalidModel("insert mate: out too short"));
        }
        insert_residuals(ctx, self.axis_a, self.axis_b, self.flip, out);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        insert_jacobian(ctx, self.axis_a, self.axis_b, self.flip, out)
    }

    fn dof_removed(&self) -> usize {
        5
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        Some(AnalyticPattern::AxisAlign)
    }
}

/// Шарнир (вращательное сопряжение): совпадение точек и соосность.
/// Revolute mate: base-point coincidence and coaxiality, 1 DOF remains.
///
/// # Математика / Math
/// `MATH.md` §5: `Insert / Revolute` — 5 невязок, остаётся 1 DOF (вращение).
/// `MATH.md` §5: `Insert / Revolute` — five residuals, one DOF remains.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short output slice.
pub struct RevoluteMate {
    /// Первая ось. / The first axis.
    pub axis_a: EntityId,
    /// Вторая ось. / The second axis.
    pub axis_b: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl RevoluteMate {
    /// Создаёт сопряжение. / Creates the mate.
    pub fn new(axis_a: EntityId, axis_b: EntityId) -> Self {
        Self {
            axis_a,
            axis_b,
            ents: [axis_a, axis_b],
        }
    }
}

impl Constraint for RevoluteMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Revolute
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        5
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 5 {
            return Err(ogcs_core::Error::InvalidModel(
                "revolute mate: out too short",
            ));
        }
        insert_residuals(ctx, self.axis_a, self.axis_b, false, out);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        insert_jacobian(ctx, self.axis_a, self.axis_b, false, out)
    }

    fn dof_removed(&self) -> usize {
        5
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        Some(AnalyticPattern::AxisAlign)
    }
}

/// Призматическое сопряжение: ось лежит в плоскости.
/// Slider mate: the axis lies in the plane.
///
/// # Математика / Math
/// `MATH.md` §5: `Slider` — оси (2) + запрет поворота (1) + боковой сдвиг (2).
/// Полный набор требует ориентации тела и опорного направления в плоскости,
/// которых нет в замороженном составе полей; реализованы вычислимые невязки:
/// начало оси в плоскости и направление оси в плоскости. См. «Запросы».
/// `MATH.md` §5: the full slider needs the body attitude and an in-plane reference
/// direction, which the frozen field layout lacks; the computable residuals are
/// implemented: the axis origin on the plane and the axis direction in the plane.
///
/// # Раскладка / Layout
/// Ось и плоскость — по 5 параметров: начало `(x, y, z)` + направление `(θ, φ)`.
/// Axis and plane are five parameters each: origin `(x, y, z)` + direction `(θ, φ)`.
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short output slice.
pub struct SliderMate {
    /// Ось. / The axis.
    pub axis: EntityId,
    /// Плоскость. / The plane.
    pub plane: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl SliderMate {
    /// Создаёт сопряжение. / Creates the mate.
    pub fn new(axis: EntityId, plane: EntityId) -> Self {
        Self {
            axis,
            plane,
            ents: [axis, plane],
        }
    }
}

impl Constraint for SliderMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Slider
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        2
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 2 {
            return Err(ogcs_core::Error::InvalidModel("slider mate: out too short"));
        }
        let o_a = origin_of(ctx, self.axis);
        let o_p = origin_of(ctx, self.plane);
        let (ta, pa) = angles_of(ctx, self.axis);
        let (tn, pn) = angles_of(ctx, self.plane);
        let a_dir = dir_chart(ta, pa);
        let n = dir_chart(tn, pn);
        out[0] = (o_a - o_p).dot(n);
        out[1] = a_dir.dot(n);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let o_a = origin_of(ctx, self.axis);
        let o_p = origin_of(ctx, self.plane);
        let (ta, pa) = angles_of(ctx, self.axis);
        let (tn, pn) = angles_of(ctx, self.plane);
        let a_dir = dir_chart(ta, pa);
        let n = dir_chart(tn, pn);
        let nt = dir_dtheta(tn, pn);
        let np = dir_dphi(tn, pn);
        let at = dir_dtheta(ta, pa);
        let ap = dir_dphi(ta, pa);
        let w = o_a - o_p;
        let vars = collect_vars(ctx, &[(self.axis, AXIS_PARAMS), (self.plane, AXIS_PARAMS)]);
        let ncols = vars.len();
        let mut values = zero_values(2, ncols);
        // r0 = (o_a − o_p)·n̂. / r0 = (o_a − o_p)·n̂.
        for i in 0..3usize {
            let ni = match i {
                0 => n.x,
                1 => n.y,
                _ => n.z,
            };
            if let Some(c) = col_of(&vars, ctx, self.axis, i) {
                put_jac(&mut values, 0, c, ni)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.plane, i) {
                put_jac(&mut values, 0, c, -ni)?;
            }
        }
        if let Some(c) = col_of(&vars, ctx, self.plane, A_THETA) {
            put_jac(&mut values, 0, c, w.dot(nt))?;
            put_jac(&mut values, 1, c, a_dir.dot(nt))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.plane, A_PHI) {
            put_jac(&mut values, 0, c, w.dot(np))?;
            put_jac(&mut values, 1, c, a_dir.dot(np))?;
        }
        // r1 = â·n̂, производные по направлению оси. / r1 = â·n̂, axis-direction derivatives.
        if let Some(c) = col_of(&vars, ctx, self.axis, A_THETA) {
            put_jac(&mut values, 1, c, at.dot(n))?;
        }
        if let Some(c) = col_of(&vars, ctx, self.axis, A_PHI) {
            put_jac(&mut values, 1, c, ap.dot(n))?;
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

/// Ширина: расстояние между двумя точками равно заданной величине.
/// Width: the distance between two points equals the given value.
///
/// # Математика / Math
/// `MATH.md` §5: `Width` — симметрия относительно срединной плоскости (3 невязки).
/// Полный вариант требует две опорные плоскости и срединную плоскость; в
/// замороженном составе полей `{a, b, width}` реализована вычислимая форма —
/// расстояние между точками `|p_a − p_b| − width`. См. «Запросы».
/// `MATH.md` §5: the full width mate needs two wall planes and a median plane; the
/// frozen field layout `{a, b, width}` allows the computable form — the distance
/// between two points `|p_a − p_b| − width`. See Requests.
///
/// # Единицы / Units
/// Внутренние безразмерные (длина). / Dimensionless internal (length).
///
/// # Вырождения / Degeneracies
/// Совпадающие точки → `Degeneracy::ZeroLength`.
/// Coincident points → `Degeneracy::ZeroLength`.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct WidthMate {
    /// Первая точка. / The first point.
    pub a: EntityId,
    /// Вторая точка. / The second point.
    pub b: EntityId,
    /// Ширина. / The width.
    pub width: Value,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl WidthMate {
    /// Создаёт сопряжение. / Creates the mate.
    pub fn new(a: EntityId, b: EntityId, width: Value) -> Self {
        Self {
            a,
            b,
            width,
            ents: [a, b],
        }
    }
}

impl Constraint for WidthMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::WidthMate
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
            return Err(ogcs_core::Error::InvalidModel("width mate: out too short"));
        }
        let pa = origin_of(ctx, self.a);
        let pb = origin_of(ctx, self.b);
        let w = self.width.resolve()?;
        out[0] = (pa - pb).norm() - w;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let pa = origin_of(ctx, self.a);
        let pb = origin_of(ctx, self.b);
        let diff = pa - pb;
        let len = diff.norm();
        let w = if len > EPS_GUARD {
            diff * (1.0 / len)
        } else {
            Vec3::default()
        };
        let vars = collect_vars(ctx, &[(self.a, 3), (self.b, 3)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        for i in 0..3usize {
            let wi = match i {
                0 => w.x,
                1 => w.y,
                _ => w.z,
            };
            if let Some(c) = col_of(&vars, ctx, self.a, i) {
                put_jac(&mut values, 0, c, wi)?;
            }
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                put_jac(&mut values, 0, c, -wi)?;
            }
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
        let pa = origin_of(ctx, self.a);
        let pb = origin_of(ctx, self.b);
        let eps = ctx.tol.abs_linear(ctx.scale);
        if (pa - pb).norm() < eps {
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
    use ogcs_core::{Arena, EntityTag};

    fn eids(n: usize) -> Vec<EntityId> {
        let mut arena = Arena::<EntityTag>::new();
        (0..n).map(|_| arena.insert(EntityTag)).collect()
    }

    #[test]
    fn insert_mate_counts_match_math_table() {
        let ids = eids(2);
        let c = InsertMate::new(ids[0], ids[1], false);
        assert_eq!(c.residual_count(), 5);
        assert_eq!(c.dof_removed(), 5);
        assert_eq!(c.arity(), 2);
    }

    #[test]
    fn revolute_mate_counts_match_math_table() {
        let ids = eids(2);
        let c = RevoluteMate::new(ids[0], ids[1]);
        assert_eq!(c.residual_count(), 5);
        assert_eq!(c.dof_removed(), 5);
    }

    #[test]
    fn slider_mate_is_conservative_two_residuals() {
        let ids = eids(2);
        let c = SliderMate::new(ids[0], ids[1]);
        assert_eq!(c.residual_count(), 2);
        assert_eq!(c.dof_removed(), 2);
    }

    #[test]
    fn width_mate_is_single_residual() {
        let ids = eids(2);
        let c = WidthMate::new(ids[0], ids[1], Value::Const(10.0));
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }
}
