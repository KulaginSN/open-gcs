// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/mechanical.rs
// Назначение: механические связи — передача, рейка, винт, кулачок, путь, кардан.
// Purpose   : mechanical joints — gear, rack-pinion, screw, cam, path, universal.
//
// Математика: MATH.md §5 — Gear, RackPinion, Screw, Cam/Path, UniversalJoint.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{BodyId, EntityId, Result, VarId, EPS_GUARD};
use ogcs_math::{exp_so3, jacobian_exp_so3, wrap_pi, Mat3, Transform3, Vec3};

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{put_jac, zero_values};

/// Число параметров каркаса тела: перенос (3) + касательный вектор so3 (3).
/// Body frame parameter count: translation (3) + so3 tangent vector (3).
const FRAME_PARAMS: usize = 6;
/// Локальный индекс `x` переноса. / Local index of the translation `x`.
const F_TX: usize = 0;
/// Локальный индекс `z` вращения. / Local index of the rotation `z`.
const F_WZ: usize = 5;
/// Локальный индекс угла вращения в блоке оси винта (расширенная раскладка).
/// Local index of the rotation angle in the screw-axis block (extended layout).
const SCREW_ANGLE: usize = 5;
/// Число параметров блока оси винта. / Screw-axis block parameter count.
const SCREW_PARAMS: usize = 6;

/// VarId переменной каркаса тела по глобальной позиции `6·body.index()+local`.
/// The VarId of a body-frame variable at global position `6·body.index()+local`.
///
/// Допущение: каркасы тел лежат в векторе `x` подряд; позиции берутся из раскладки.
/// Assumption: body frames are contiguous in `x`; positions come from the layout.
fn frame_var(ctx: &EvalCtx, b: BodyId, local: usize) -> VarId {
    let idx = b.index().saturating_mul(FRAME_PARAMS).saturating_add(local);
    ctx.layout.var_at(idx)
}

/// Читает каркас тела из глобального вектора.
/// Reads a body frame from the global vector.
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

/// Читает параметр блока сущности. / Reads an entity-block parameter.
fn ent_param(ctx: &EvalCtx, e: EntityId, i: usize) -> f64 {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    s.get(i).copied().unwrap_or(0.0)
}

/// Кососимметричная матрица `[v]×`. / The skew-symmetric matrix `[v]×`.
fn skew(v: Vec3) -> Mat3 {
    Mat3 {
        m: crate::formulation::skew(v),
    }
}

/// Произведение матриц 3×3. / The 3×3 matrix product.
fn mat3_mul(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut r = [[0.0f64; 3]; 3];
    for i in 0..3usize {
        for j in 0..3usize {
            let mut s = 0.0;
            for k in 0..3usize {
                s += a.m[i][k] * b.m[k][j];
            }
            r[i][j] = s;
        }
    }
    Mat3 { m: r }
}

/// `Mᵀ·v`. / `Mᵀ·v`.
fn mat3_tvec(m: &Mat3, v: Vec3) -> Vec3 {
    Vec3 {
        x: m.m[0][0] * v.x + m.m[1][0] * v.y + m.m[2][0] * v.z,
        y: m.m[0][1] * v.x + m.m[1][1] * v.y + m.m[2][1] * v.z,
        z: m.m[0][2] * v.x + m.m[1][2] * v.y + m.m[2][2] * v.z,
    }
}

/// Зубчатая передача: `wrap(θ_a) − k·wrap(θ_b)`. Одна невязка, 1 DOF.
/// A gear mate: `wrap(θ_a) − k·wrap(θ_b)`. One residual, 1 DOF.
///
/// # Математика / Math
/// `MATH.md` §5: `Gear: wrap(θ_a−θ_a⁰) − k·wrap(θ_b−θ_b⁰)`. Опорные углы `θ⁰`
/// в замороженном составе полей отсутствуют, поэтому приняты нулевыми; угол
/// тела — компонента `z` касательного вектора каркаса (см. «Запросы»).
/// `MATH.md` §5: the reference angles `θ⁰` are absent from the frozen field
/// layout and are taken as zero; the body angle is the `z` component of the
/// frame tangent vector (see Requests).
///
/// # Единицы / Units
/// Углы в радианах; `ratio` безразмерный. / Angles in radians; `ratio` dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct GearMate {
    /// Первое тело. / The first body.
    pub a: BodyId,
    /// Второе тело. / The second body.
    pub b: BodyId,
    /// Передаточное отношение. / The gear ratio.
    pub ratio: f64,
}

impl Constraint for GearMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Gear
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &[]
    }

    fn residual_count(&self) -> usize {
        1
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.is_empty() {
            return Err(ogcs_core::Error::InvalidModel("gear mate: out too short"));
        }
        let wa = ctx
            .x
            .get(self.a.index().saturating_mul(FRAME_PARAMS) + F_WZ)
            .copied()
            .unwrap_or(0.0);
        let wb = ctx
            .x
            .get(self.b.index().saturating_mul(FRAME_PARAMS) + F_WZ)
            .copied()
            .unwrap_or(0.0);
        out[0] = wrap_pi(wa) - self.ratio * wrap_pi(wb);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let mut vars: ogcs_core::SmallVec<VarId, 8> = ogcs_core::SmallVec::new();
        vars.push(frame_var(ctx, self.a, F_WZ));
        vars.push(frame_var(ctx, self.b, F_WZ));
        let mut values = zero_values(1, 2);
        // ∂wrap/∂θ = 1 вне разрыва. / ∂wrap/∂θ = 1 away from the discontinuity.
        put_jac(&mut values, 0, 0, 1.0)?;
        put_jac(&mut values, 0, 1, -self.ratio)?;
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

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

/// Реечная передача: `Δs − R·Δθ`. Одна невязка, 1 DOF.
/// A rack-and-pinion mate: `Δs − R·Δθ`. One residual, 1 DOF.
///
/// # Математика / Math
/// `MATH.md` §5: `RackPinion: Δs − R·Δθ`. Перемещение рейки — компонента `x`
/// переноса каркаса, угол шестерни — компонента `z` вращения (см. «Запросы»).
/// `MATH.md` §5: the rack travel is the frame translation `x` component and the
/// pinion angle is the rotation `z` component (see Requests).
///
/// # Единицы / Units
/// `Δs` — длина, `pitch_radius` — длина, `Δθ` — радианы.
/// `Δs` is a length, `pitch_radius` a length, `Δθ` radians.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct RackPinion {
    /// Рейка. / The rack.
    pub rack: BodyId,
    /// Шестерня. / The pinion.
    pub pinion: BodyId,
    /// Радиус качения. / The pitch radius.
    pub pitch_radius: f64,
}

impl Constraint for RackPinion {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::RackPinion
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &[]
    }

    fn residual_count(&self) -> usize {
        1
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.is_empty() {
            return Err(ogcs_core::Error::InvalidModel("rack pinion: out too short"));
        }
        let s = ctx
            .x
            .get(self.rack.index().saturating_mul(FRAME_PARAMS) + F_TX)
            .copied()
            .unwrap_or(0.0);
        let th = ctx
            .x
            .get(self.pinion.index().saturating_mul(FRAME_PARAMS) + F_WZ)
            .copied()
            .unwrap_or(0.0);
        out[0] = s - self.pitch_radius * wrap_pi(th);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let mut vars: ogcs_core::SmallVec<VarId, 8> = ogcs_core::SmallVec::new();
        vars.push(frame_var(ctx, self.rack, F_TX));
        vars.push(frame_var(ctx, self.pinion, F_WZ));
        let mut values = zero_values(1, 2);
        put_jac(&mut values, 0, 0, 1.0)?;
        put_jac(&mut values, 0, 1, -self.pitch_radius)?;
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

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

/// Винтовое сопряжение: `Δs − (lead/2π)·Δθ`. Одна невязка, 1 DOF.
/// A screw mate: `Δs − (lead/2π)·Δθ`. One residual, 1 DOF.
///
/// # Математика / Math
/// `MATH.md` §5: `Screw: Δs − (lead/2π)·Δθ`. Ось представлена расширенным
/// блоком из 6 параметров: начало (3), направление (2) и угол `ψ` (1);
/// `Δs` — проекция начала на направление. См. «Запросы».
/// `MATH.md` §5: the axis is an extended six-parameter block: origin (3),
/// direction (2) and angle `ψ` (1); `Δs` is the origin projection onto the
/// direction. See Requests.
///
/// # Единицы / Units
/// `lead` — длина на оборот; углы в радианах.
/// `lead` is a length per turn; angles in radians.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct ScrewMate {
    /// Ось винта. / The screw axis.
    pub axis: EntityId,
    /// Шаг винта. / The screw lead.
    pub lead: f64,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 1],
}

impl ScrewMate {
    /// Создаёт сопряжение. / Creates the mate.
    pub fn new(axis: EntityId, lead: f64) -> Self {
        Self {
            axis,
            lead,
            ents: [axis],
        }
    }
}

impl Constraint for ScrewMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::ScrewMate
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
        if out.is_empty() {
            return Err(ogcs_core::Error::InvalidModel("screw mate: out too short"));
        }
        let o = Vec3 {
            x: ent_param(ctx, self.axis, 0),
            y: ent_param(ctx, self.axis, 1),
            z: ent_param(ctx, self.axis, 2),
        };
        let th = ent_param(ctx, self.axis, 3);
        let ph = ent_param(ctx, self.axis, 4);
        let psi = ent_param(ctx, self.axis, SCREW_ANGLE);
        let dir = crate::formulation::dir_chart(th, ph);
        let ds = o.dot(dir);
        let k = self.lead / (2.0 * core::f64::consts::PI);
        out[0] = ds - k * psi;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let o = Vec3 {
            x: ent_param(ctx, self.axis, 0),
            y: ent_param(ctx, self.axis, 1),
            z: ent_param(ctx, self.axis, 2),
        };
        let th = ent_param(ctx, self.axis, 3);
        let ph = ent_param(ctx, self.axis, 4);
        let dir = crate::formulation::dir_chart(th, ph);
        let dt = crate::formulation::dir_dtheta(th, ph);
        let dp = crate::formulation::dir_dphi(th, ph);
        let k = self.lead / (2.0 * core::f64::consts::PI);
        let vars = crate::formulation::collect_vars(ctx, &[(self.axis, SCREW_PARAMS)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        // ∂(o·d̂)/∂o = d̂. / ∂(o·d̂)/∂o = d̂.
        for i in 0..3usize {
            let di = match i {
                0 => dir.x,
                1 => dir.y,
                _ => dir.z,
            };
            if let Some(c) = crate::formulation::col_of(&vars, ctx, self.axis, i) {
                put_jac(&mut values, 0, c, di)?;
            }
        }
        if let Some(c) = crate::formulation::col_of(&vars, ctx, self.axis, 3) {
            put_jac(&mut values, 0, c, o.dot(dt))?;
        }
        if let Some(c) = crate::formulation::col_of(&vars, ctx, self.axis, 4) {
            put_jac(&mut values, 0, c, o.dot(dp))?;
        }
        if let Some(c) = crate::formulation::col_of(&vars, ctx, self.axis, SCREW_ANGLE) {
            put_jac(&mut values, 0, c, -k)?;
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

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

/// Кулачковое сопряжение: точка-толкатель на поверхности кулачка.
/// A cam mate: the follower point on the cam surface.
///
/// # Математика / Math
/// `MATH.md` §5: `Cam/Path: точка на кривой/поверхности (1–3 невязки)`. Точное
/// вычисление требует запросов к геометрии (`SurfaceEval`), недоступных через
/// `EvalCtx`; реализована консервативная форма «точка на сфере» по блоку
/// кулачка `[cx, cy, cz, r]`. См. «Запросы».
/// `MATH.md` §5: the exact form needs geometry queries (`SurfaceEval`) that are
/// unreachable through `EvalCtx`; a conservative point-on-sphere form is
/// implemented from the cam block `[cx, cy, cz, r]`. See Requests.
///
/// # Единицы / Units
/// Внутренние безразмерные (длина). / Dimensionless internal (length).
///
/// # Вырождения / Degeneracies
/// Совпадение точки и центра → `Degeneracy::ZeroLength`.
/// Point-centre coincidence → `Degeneracy::ZeroLength`.
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct CamMate {
    /// Кулачок. / The cam.
    pub cam: EntityId,
    /// Толкатель (точка). / The follower (a point).
    pub follower: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl CamMate {
    /// Создаёт сопряжение. / Creates the mate.
    pub fn new(cam: EntityId, follower: EntityId) -> Self {
        Self {
            cam,
            follower,
            ents: [cam, follower],
        }
    }
}

impl Constraint for CamMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::CamMate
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
            return Err(ogcs_core::Error::InvalidModel("cam mate: out too short"));
        }
        let c = Vec3 {
            x: ent_param(ctx, self.cam, 0),
            y: ent_param(ctx, self.cam, 1),
            z: ent_param(ctx, self.cam, 2),
        };
        let r = ent_param(ctx, self.cam, 3).abs();
        let p = Vec3 {
            x: ent_param(ctx, self.follower, 0),
            y: ent_param(ctx, self.follower, 1),
            z: ent_param(ctx, self.follower, 2),
        };
        out[0] = (p - c).norm() - r;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let c = Vec3 {
            x: ent_param(ctx, self.cam, 0),
            y: ent_param(ctx, self.cam, 1),
            z: ent_param(ctx, self.cam, 2),
        };
        let p = Vec3 {
            x: ent_param(ctx, self.follower, 0),
            y: ent_param(ctx, self.follower, 1),
            z: ent_param(ctx, self.follower, 2),
        };
        let diff = p - c;
        let len = diff.norm();
        let w = if len > EPS_GUARD {
            diff * (1.0 / len)
        } else {
            Vec3::default()
        };
        let vars = crate::formulation::collect_vars(ctx, &[(self.cam, 4), (self.follower, 3)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        for i in 0..3usize {
            let wi = match i {
                0 => w.x,
                1 => w.y,
                _ => w.z,
            };
            if let Some(col) = crate::formulation::col_of(&vars, ctx, self.cam, i) {
                put_jac(&mut values, 0, col, -wi)?;
            }
            if let Some(col) = crate::formulation::col_of(&vars, ctx, self.follower, i) {
                put_jac(&mut values, 0, col, wi)?;
            }
        }
        if let Some(col) = crate::formulation::col_of(&vars, ctx, self.cam, 3) {
            put_jac(&mut values, 0, col, -1.0)?;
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
        let c = Vec3 {
            x: ent_param(ctx, self.cam, 0),
            y: ent_param(ctx, self.cam, 1),
            z: ent_param(ctx, self.cam, 2),
        };
        let p = Vec3 {
            x: ent_param(ctx, self.follower, 0),
            y: ent_param(ctx, self.follower, 1),
            z: ent_param(ctx, self.follower, 2),
        };
        let eps = ctx.tol.abs_linear(ctx.scale);
        if (p - c).norm() < eps {
            return Some(Degeneracy::ZeroLength { e: self.follower });
        }
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

/// Сопряжение по пути: точка удерживается на кривой.
/// A path mate: the point is kept on a curve.
///
/// # Математика / Math
/// `MATH.md` §5: `Cam/Path: точка на кривой/поверхности (1–3 невязки)`. Как и
/// для кулачка, точная форма требует запросов к геометрии; реализована
/// консервативная форма «точка на сфере» по блоку кривой `[cx, cy, cz, r]`.
/// `MATH.md` §5: as with the cam mate, the exact form needs geometry queries; a
/// conservative point-on-sphere form is implemented. See Requests.
///
/// # Единицы / Units
/// Внутренние безразмерные (длина). / Dimensionless internal (length).
///
/// # Ошибки / Errors
/// `InvalidModel` — пустой срез. / `InvalidModel` — empty output slice.
pub struct PathMate {
    /// Точка. / The point.
    pub point: EntityId,
    /// Кривая. / The curve.
    pub curve: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 2],
}

impl PathMate {
    /// Создаёт сопряжение. / Creates the mate.
    pub fn new(point: EntityId, curve: EntityId) -> Self {
        Self {
            point,
            curve,
            ents: [point, curve],
        }
    }
}

impl Constraint for PathMate {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::PathMate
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
            return Err(ogcs_core::Error::InvalidModel("path mate: out too short"));
        }
        let c = Vec3 {
            x: ent_param(ctx, self.curve, 0),
            y: ent_param(ctx, self.curve, 1),
            z: ent_param(ctx, self.curve, 2),
        };
        let r = ent_param(ctx, self.curve, 3).abs();
        let p = Vec3 {
            x: ent_param(ctx, self.point, 0),
            y: ent_param(ctx, self.point, 1),
            z: ent_param(ctx, self.point, 2),
        };
        out[0] = (p - c).norm() - r;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let c = Vec3 {
            x: ent_param(ctx, self.curve, 0),
            y: ent_param(ctx, self.curve, 1),
            z: ent_param(ctx, self.curve, 2),
        };
        let p = Vec3 {
            x: ent_param(ctx, self.point, 0),
            y: ent_param(ctx, self.point, 1),
            z: ent_param(ctx, self.point, 2),
        };
        let diff = p - c;
        let len = diff.norm();
        let w = if len > EPS_GUARD {
            diff * (1.0 / len)
        } else {
            Vec3::default()
        };
        let vars = crate::formulation::collect_vars(ctx, &[(self.curve, 4), (self.point, 3)]);
        let ncols = vars.len();
        let mut values = zero_values(1, ncols);
        for i in 0..3usize {
            let wi = match i {
                0 => w.x,
                1 => w.y,
                _ => w.z,
            };
            if let Some(col) = crate::formulation::col_of(&vars, ctx, self.curve, i) {
                put_jac(&mut values, 0, col, -wi)?;
            }
            if let Some(col) = crate::formulation::col_of(&vars, ctx, self.point, i) {
                put_jac(&mut values, 0, col, wi)?;
            }
        }
        if let Some(col) = crate::formulation::col_of(&vars, ctx, self.curve, 3) {
            put_jac(&mut values, 0, col, -1.0)?;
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
        let c = Vec3 {
            x: ent_param(ctx, self.curve, 0),
            y: ent_param(ctx, self.curve, 1),
            z: ent_param(ctx, self.curve, 2),
        };
        let p = Vec3 {
            x: ent_param(ctx, self.point, 0),
            y: ent_param(ctx, self.point, 1),
            z: ent_param(ctx, self.point, 2),
        };
        let eps = ctx.tol.abs_linear(ctx.scale);
        if (p - c).norm() < eps {
            return Some(Degeneracy::ZeroLength { e: self.point });
        }
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

/// Карданный шарнир: совпадение центров и перпендикулярность осей.
/// A universal joint: centre coincidence and perpendicular axes.
///
/// # Математика / Math
/// `MATH.md` §5: `UniversalJoint: совпадение центра (3) + â·b̂ (1)`, 4 невязки,
/// снимают 4 DOF. Ось тела — образ локальной `z` при вращении каркаса
/// `R(ω)·ẑ`; производная по `ω` — `−R[ẑ]×J_r(ω)` (`MATH.md` §7).
/// `MATH.md` §5: centre coincidence (3) plus `â·b̂` (1); the body axis is the
/// rotated local `z`, with derivative `−R[ẑ]×J_r(ω)` (`MATH.md` §7).
///
/// # Единицы / Units
/// Внутренние безразмерные. / Dimensionless internal.
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short output slice.
pub struct UniversalJoint {
    /// Первое тело. / The first body.
    pub a: BodyId,
    /// Второе тело. / The second body.
    pub b: BodyId,
}

impl UniversalJoint {
    /// Центр и ось тела: `(t, R(ω)·ẑ)`. / The body centre and axis: `(t, R(ω)·ẑ)`.
    fn axis(ctx: &EvalCtx, b: BodyId) -> (Vec3, Vec3) {
        let tr = frame_of(ctx, b);
        let z = Vec3 {
            x: 0.0,
            y: 0.0,
            z: 1.0,
        };
        (tr.trans, tr.rot.rotate(z))
    }
}

impl Constraint for UniversalJoint {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::UniversalJoint
    }

    fn arity(&self) -> usize {
        2
    }

    fn entities(&self) -> &[EntityId] {
        &[]
    }

    fn residual_count(&self) -> usize {
        4
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 4 {
            return Err(ogcs_core::Error::InvalidModel(
                "universal joint: out too short",
            ));
        }
        let (ta, aa) = Self::axis(ctx, self.a);
        let (tb, ab) = Self::axis(ctx, self.b);
        let d = ta - tb;
        out[0] = d.x;
        out[1] = d.y;
        out[2] = d.z;
        out[3] = aa.dot(ab);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let (_ta, aa) = Self::axis(ctx, self.a);
        let (_tb, ab) = Self::axis(ctx, self.b);
        let base_a = self.a.index().saturating_mul(FRAME_PARAMS);
        let base_b = self.b.index().saturating_mul(FRAME_PARAMS);
        let wa = Vec3 {
            x: ctx.x.get(base_a + 3).copied().unwrap_or(0.0),
            y: ctx.x.get(base_a + 4).copied().unwrap_or(0.0),
            z: ctx.x.get(base_a + 5).copied().unwrap_or(0.0),
        };
        let wb = Vec3 {
            x: ctx.x.get(base_b + 3).copied().unwrap_or(0.0),
            y: ctx.x.get(base_b + 4).copied().unwrap_or(0.0),
            z: ctx.x.get(base_b + 5).copied().unwrap_or(0.0),
        };
        let z = Vec3 {
            x: 0.0,
            y: 0.0,
            z: 1.0,
        };
        // ∂(R ẑ)/∂ω = −R [ẑ]× J_r(ω). / ∂(R ẑ)/∂ω = −R [ẑ]× J_r(ω).
        let ra = exp_so3(wa).to_matrix();
        let rb = exp_so3(wb).to_matrix();
        let sza = skew(z);
        let szb = skew(z);
        let ja = jacobian_exp_so3(wa);
        let jb = jacobian_exp_so3(wb);
        let ma = mat3_mul(&mat3_mul(&ra, &sza), &ja);
        let mb = mat3_mul(&mat3_mul(&rb, &szb), &jb);
        let ga = mat3_tvec(&ma, ab) * -1.0;
        let gb = mat3_tvec(&mb, aa) * -1.0;
        let mut vars: ogcs_core::SmallVec<VarId, 8> = ogcs_core::SmallVec::new();
        for local in 0..FRAME_PARAMS {
            vars.push(frame_var(ctx, self.a, local));
        }
        for local in 0..FRAME_PARAMS {
            vars.push(frame_var(ctx, self.b, local));
        }
        let ncols = vars.len();
        let mut values = zero_values(4, ncols);
        // Совпадение центров: ∂/∂t_a = I, ∂/∂t_b = −I.
        // Centre coincidence: ∂/∂t_a = I, ∂/∂t_b = −I.
        for i in 0..3usize {
            put_jac(&mut values, i, i, 1.0)?;
            put_jac(&mut values, i, FRAME_PARAMS + i, -1.0)?;
        }
        // Перпендикулярность осей. / Axis perpendicularity.
        put_jac(&mut values, 3, 3, ga.x)?;
        put_jac(&mut values, 3, 4, ga.y)?;
        put_jac(&mut values, 3, 5, ga.z)?;
        put_jac(&mut values, 3, FRAME_PARAMS + 3, gb.x)?;
        put_jac(&mut values, 3, FRAME_PARAMS + 4, gb.y)?;
        put_jac(&mut values, 3, FRAME_PARAMS + 5, gb.z)?;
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
    use ogcs_core::{Arena, BodyTag, EntityTag};

    fn bids(n: usize) -> Vec<BodyId> {
        let mut arena = Arena::<BodyTag>::new();
        (0..n).map(|_| arena.insert(BodyTag)).collect()
    }

    fn eids(n: usize) -> Vec<EntityId> {
        let mut arena = Arena::<EntityTag>::new();
        (0..n).map(|_| arena.insert(EntityTag)).collect()
    }

    #[test]
    fn gear_mate_counts_match_math_table() {
        let b = bids(2);
        let c = GearMate {
            a: b[0],
            b: b[1],
            ratio: 2.0,
        };
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }

    #[test]
    fn rack_pinion_counts_match_math_table() {
        let b = bids(2);
        let c = RackPinion {
            rack: b[0],
            pinion: b[1],
            pitch_radius: 5.0,
        };
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }

    #[test]
    fn screw_mate_counts_match_math_table() {
        let e = eids(1);
        let c = ScrewMate::new(e[0], 2.0);
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }

    #[test]
    fn cam_mate_counts_match_math_table() {
        let e = eids(2);
        let c = CamMate::new(e[0], e[1]);
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }

    #[test]
    fn path_mate_counts_match_math_table() {
        let e = eids(2);
        let c = PathMate::new(e[0], e[1]);
        assert_eq!(c.residual_count(), 1);
        assert_eq!(c.dof_removed(), 1);
    }

    #[test]
    fn universal_joint_counts_match_math_table() {
        let b = bids(2);
        let c = UniversalJoint { a: b[0], b: b[1] };
        assert_eq!(c.residual_count(), 4);
        assert_eq!(c.dof_removed(), 4);
    }
}
