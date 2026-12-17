// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/formulation.rs
// Назначение: правила устойчивых невязок и вспомогательные чтецы параметров.
// Purpose   : robust-residual rules and parameter-reading helpers.
//
// Математика: MATH.md §3 (формы невязок), §4 (2D-каталог), §8 (углы), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry.

use crate::constraint::EvalCtx;
use crate::d2::tangent::TangentSide;
use ogcs_core::{EntityId, Error, Result, SmallVec, VarId, EPS_GUARD};
use ogcs_geometry::{Circle2, Line2, Point2};
use ogcs_math::{atan2_robust, wrap_pi, Vec2, Vec3};

/// Категория невязки для масштабирования строки якобиана.
/// The residual category for Jacobian-row scaling.
///
/// # Математика / Math
/// `MATH.md` §3.6: линейные невязки делятся на масштаб, угловые умножаются на
/// характерное плечо.
/// `MATH.md` §3.6: linear residuals are divided by the scale, angular ones are
/// multiplied by the characteristic lever arm.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResidualKind {
    /// Линейная невязка. / A length residual.
    Length,
    /// Угловая невязка. / An angular residual.
    Angle,
}

// ── Вспомогательные чтецы параметров сущностей ──────────────────────────────
// ── Entity parameter-reading helpers ─────────────────────────────────────────

/// Срез параметров сущности из глобального вектора `x`.
/// An entity's parameter slice from the global vector `x`.
///
/// # Вырождения / Degeneracies
/// Неизвестная сущность → пустой срез (без паник).
/// An unknown entity yields an empty slice (no panic).
pub(crate) fn params<'a>(ctx: &'a EvalCtx, e: EntityId) -> &'a [f64] {
    let r = ctx.layout.range(e);
    ctx.x.get(r).unwrap_or(&[])
}

/// Параметр по локальному индексу с нулевым запасным значением.
/// A parameter by local index with a zero fallback.
pub(crate) fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Координаты точки (2 параметра). / The point coordinates (2 parameters).
pub(crate) fn p2(p: &[f64]) -> Vec2 {
    Point2::get(p)
}

/// Концы прямой `(a, b)` (4 параметра). / The line endpoints `(a, b)` (4 parameters).
pub(crate) fn line2_ends(p: &[f64]) -> (Vec2, Vec2) {
    (
        Vec2 {
            x: at(p, 0),
            y: at(p, 1),
        },
        Vec2 {
            x: at(p, 2),
            y: at(p, 3),
        },
    )
}

/// Единичное направление прямой. / The line's unit direction.
pub(crate) fn line2_dir(p: &[f64]) -> Vec2 {
    Line2::dir(p)
}

/// Центр окружности. / The circle centre.
pub(crate) fn circle_center(p: &[f64]) -> Vec2 {
    Circle2::center(p)
}

/// Радиус окружности (модуль). / The circle radius (absolute).
pub(crate) fn circle_radius(p: &[f64]) -> f64 {
    Circle2::radius(p).abs()
}

// ── Публичные правила невязок ───────────────────────────────────────────────
// ── Public residual rules ───────────────────────────────────────────────────

/// Расстояние: `|p − q| − d`, а не квадратичная форма.
/// Distance: `|p − q| − d`, not the quadratic form.
///
/// # Математика / Math
/// `MATH.md` §3.1: квадратичная форма меняет масштаб и вырождается при `d → 0`.
/// `MATH.md` §3.1: the quadratic form rescales and degenerates as `d → 0`.
///
/// # Единицы / Units
/// Входы и результат — внутренние единицы длины.
/// Inputs and result are internal length units.
pub fn distance_residual(p: Vec2, q: Vec2, d: f64) -> f64 {
    (p - q).norm() - d
}

/// Параллельность 2D: **одна** невязка `cross(û, v̂)`.
/// 2D parallelism: a **single** residual `cross(û, v̂)`.
///
/// # Математика / Math
/// `MATH.md` §3.2: две невязки были бы избыточны; `u`, `v` — единичные направления.
/// `MATH.md` §3.2: two residuals would be redundant; `u`, `v` are unit directions.
///
/// # Единицы / Units
/// Безразмерная величина. / A dimensionless quantity.
pub fn parallel_2d(u: Vec2, v: Vec2) -> f64 {
    u.cross(v)
}

/// Перпендикулярность 2D: `dot(û, v̂)`.
/// 2D perpendicularity: `dot(û, v̂)`.
///
/// # Математика / Math
/// `MATH.md` §4: `dot(û, v̂)` равно нулю для ортогональных направлений.
/// `MATH.md` §4: `dot(û, v̂)` is zero for orthogonal directions.
pub fn perpendicular_2d(u: Vec2, v: Vec2) -> f64 {
    u.dot(v)
}

/// Угловая невязка: `wrap(atan2(cross, dot) − target)`.
/// Angular residual: `wrap(atan2(cross, dot) − target)`.
///
/// # Математика / Math
/// `MATH.md` §3.3, §8: `atan2` вместо `acos` (конечная производная у 0 и π).
/// `MATH.md` §3.3, §8: `atan2` instead of `acos` (finite derivative near 0 and π).
pub fn angle_residual(u: Vec2, v: Vec2, target: f64) -> f64 {
    wrap_pi(atan2_robust(u.cross(v), u.dot(v)) - target)
}

/// Знаковый зазор касания двух окружностей (модуль терял бы ветвь).
/// The signed tangency gap of two circles (an absolute value would lose the branch).
///
/// # Математика / Math
/// `MATH.md` §3.4, §4: `gap = |c₁−c₂| − (r₁ + σ·r₂)`, `σ = +1` внешнее,
/// `σ = −1` внутреннее. `Auto` выбирает ближайшую к касанию ветвь.
/// `MATH.md` §3.4, §4: `gap = |c₁−c₂| − (r₁ + σ·r₂)`, `σ = +1` external,
/// `σ = −1` internal. `Auto` picks the branch closest to tangency.
///
/// # Единицы / Units
/// Зазор — внутренние единицы длины. / The gap is in internal length units.
pub fn signed_tangent_gap(pa: &[f64], pb: &[f64], side: TangentSide) -> f64 {
    let c1 = circle_center(pa);
    let c2 = circle_center(pb);
    let r1 = circle_radius(pa);
    let r2 = circle_radius(pb);
    let d = (c1 - c2).norm();
    let external = d - (r1 + r2);
    let internal = d - (r1 - r2).abs();
    match side {
        TangentSide::External => external,
        TangentSide::Internal => internal,
        TangentSide::Auto => {
            if external.abs() <= internal.abs() {
                external
            } else {
                internal
            }
        }
    }
}

/// Масштабирует невязку к единицам длины модели.
/// Scales a residual to the model's length units.
///
/// # Математика / Math
/// `MATH.md` §3.6: линейные `r/s`, угловые `r·L_char`.
/// `MATH.md` §3.6: linear `r/s`, angular `r·L_char`.
///
/// # Единицы / Units
/// Результат — безразмерная уравновешенная величина.
/// The result is a dimensionless balanced quantity.
pub fn scale_residual(r: f64, kind: ResidualKind, scale: f64) -> f64 {
    let s = safe_scale(scale);
    match kind {
        ResidualKind::Length => r / s,
        ResidualKind::Angle => r * s,
    }
}

// ── Внутренние помощники якобианов ───────────────────────────────────────────
// ── Internal Jacobian helpers ────────────────────────────────────────────────

/// Безопасный масштаб: неконечный или нулевой заменяется единицей.
/// A safe scale: a non-finite or zero value is replaced by one.
pub(crate) fn safe_scale(scale: f64) -> f64 {
    if scale.is_finite() && scale > EPS_GUARD {
        scale
    } else {
        1.0
    }
}

/// Параметры сущности с проверкой минимальной длины.
/// Entity parameters with a minimum-length check.
///
/// # Ошибки / Errors
/// `DanglingRef`, если сущность отсутствует или параметров меньше `min`.
/// `DanglingRef` if the entity is absent or has fewer than `min` parameters.
pub(crate) fn need_params<'a>(ctx: &'a EvalCtx, e: EntityId, min: usize) -> Result<&'a [f64]> {
    let p = params(ctx, e);
    if p.len() < min {
        return Err(Error::DanglingRef { entity: e });
    }
    Ok(p)
}

/// Записывает невязку в слот с проверкой границ.
/// Writes a residual into a slot with a bounds check.
///
/// # Ошибки / Errors
/// `InvalidModel`, если буфер короче ожидаемого.
/// `InvalidModel` if the buffer is shorter than expected.
pub(crate) fn put(out: &mut [f64], i: usize, v: f64) -> Result<()> {
    let slot = out
        .get_mut(i)
        .ok_or(Error::InvalidModel("residual buffer too small"))?;
    *slot = v;
    Ok(())
}

/// Буфер значений блока якобиана: построчно, ширина `ncols`.
/// A Jacobian-block value buffer: row-major with width `ncols`.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct JacValues {
    ncols: usize,
    data: SmallVec<f64, 32>,
}

impl JacValues {
    /// Отдаёт накопленные значения блока. / Hands over the accumulated block values.
    pub(crate) fn into_values(self) -> SmallVec<f64, 32> {
        self.data
    }
}

/// Нулевой буфер `rows × ncols` для блока якобиана.
/// A zero buffer of `rows × ncols` for a Jacobian block.
pub(crate) fn zero_values(rows: usize, ncols: usize) -> JacValues {
    let len = rows.checked_mul(ncols).unwrap_or(0);
    let mut data: SmallVec<f64, 32> = SmallVec::new();
    data.resize(len, 0.0);
    JacValues { ncols, data }
}

/// Точка 3D из 3 параметров (нули для недостающих). / A 3D point from 3 parameters (zeros if missing).
pub(crate) fn read_vec3(ctx: &EvalCtx, e: EntityId) -> Vec3 {
    let p = params(ctx, e);
    Vec3 {
        x: at(p, 0),
        y: at(p, 1),
        z: at(p, 2),
    }
}

/// Сферические координаты направления `(θ, φ)` из первых двух параметров.
/// Spherical direction chart `(θ, φ)` from the first two parameters.
pub(crate) fn read_dir2(ctx: &EvalCtx, e: EntityId) -> (f64, f64) {
    let p = params(ctx, e);
    (at(p, 0), at(p, 1))
}

/// Единичное направление из карты `(θ, φ)` (`MATH.md` §2).
/// The unit direction from the chart `(θ, φ)` (`MATH.md` §2).
pub(crate) fn dir_chart(th: f64, ph: f64) -> Vec3 {
    dir3(&[th, ph])
}

/// `∂d/∂θ` направления из карты `(θ, φ)`. / `∂d/∂θ` of the chart direction.
pub(crate) fn dir_dtheta(th: f64, ph: f64) -> Vec3 {
    dir3_jac(&[th, ph]).0
}

/// `∂d/∂φ` направления из карты `(θ, φ)`. / `∂d/∂φ` of the chart direction.
pub(crate) fn dir_dphi(th: f64, ph: f64) -> Vec3 {
    dir3_jac(&[th, ph]).1
}

/// Ортонормированный базис `(e₁, e₂)` в плоскости, перпендикулярной `a`.
/// An orthonormal basis `(e₁, e₂)` of the plane perpendicular to `a`.
///
/// # Вырождения / Degeneracies
/// Нулевой `a` → базис по осям `x`, `y` (без паник и без деления на ноль).
/// A zero `a` yields the `x`, `y` axes (no panic, no division by zero).
pub(crate) fn complement_basis(a: Vec3) -> (Vec3, Vec3) {
    let n = a.dot(a).sqrt();
    if n <= EPS_GUARD {
        return (
            Vec3 {
                x: 1.0,
                y: 0.0,
                z: 0.0,
            },
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0,
            },
        );
    }
    let an = Vec3 {
        x: a.x / n,
        y: a.y / n,
        z: a.z / n,
    };
    complement(an)
}

/// Прибавляет элемент якобиана в ячейку `(row, col)` с проверкой границ.
/// Adds a Jacobian entry into cell `(row, col)` with a bounds check.
///
/// # Математика / Math
/// Накопление: вклады одной переменной по разным веткам складываются (цепное правило).
/// Accumulation: contributions of one variable from several branches add up (chain rule).
///
/// # Ошибки / Errors
/// `InvalidModel`, если ячейка вне блока: это ошибка сборки, а не допустимый вход,
/// поэтому она не маскируется молчаливым отбрасыванием.
/// `InvalidModel` if the cell lies outside the block: this is an assembly bug, not a
/// valid input, so it is not hidden by silently dropping the entry.
pub(crate) fn put_jac(buf: &mut JacValues, row: usize, col: usize, v: f64) -> Result<()> {
    if col >= buf.ncols {
        return Err(Error::InvalidModel("jacobian column outside block"));
    }
    let idx = row
        .checked_mul(buf.ncols)
        .and_then(|b| b.checked_add(col))
        .ok_or(Error::InvalidModel("jacobian index overflow"))?;
    let slot = buf
        .data
        .get_mut(idx)
        .ok_or(Error::InvalidModel("jacobian row outside block"))?;
    *slot += v;
    Ok(())
}

/// Список переменных блока: координаты перечисленных сущностей по порядку, без повторов.
/// The block's variable list: the listed entities' coordinates in order, without repeats.
///
/// # Вырождения / Degeneracies
/// Координаты сверх диапазона сущности отбрасываются.
/// Coordinates beyond the entity's range are dropped.
pub(crate) fn collect_vars(ctx: &EvalCtx, ents: &[(EntityId, usize)]) -> SmallVec<VarId, 8> {
    let mut out: SmallVec<VarId, 8> = SmallVec::new();
    for &(e, len) in ents {
        let avail = ctx.layout.range(e).len();
        for k in 0..len.min(avail) {
            let v = ctx.layout.var_of(e, k);
            if !out.contains(&v) {
                out.push(v);
            }
        }
    }
    out
}

/// Столбец блока для локальной координаты сущности, если она в блоке.
/// The block column of an entity's local coordinate, if it is in the block.
pub(crate) fn col_of(vars: &[VarId], ctx: &EvalCtx, e: EntityId, local: usize) -> Option<usize> {
    if local >= ctx.layout.range(e).len() {
        return None;
    }
    let target = ctx.layout.var_of(e, local);
    vars.iter().position(|&v| v == target)
}

/// Цепное правило для прямой: градиент по `û` → градиенты по `(ax, ay, bx, by)`.
/// Line chain rule: a gradient w.r.t. `û` → gradients w.r.t. `(ax, ay, bx, by)`.
///
/// # Математика / Math
/// `MATH.md` §0: `∂û/∂b = P_u = (I − ûûᵀ)/L`, `∂û/∂a = −P_u`.
/// `MATH.md` §0: the same two expressions.
///
/// # Вырождения / Degeneracies
/// `L ≤ EPS_GUARD` → нулевой градиент (направление не определено).
/// `L ≤ EPS_GUARD` yields a zero gradient (the direction is undefined).
pub(crate) fn line_chain(g_u: Vec2, p: &[f64]) -> [f64; 4] {
    let (a, b) = line2_ends(p);
    let d = b - a;
    let l = d.norm();
    if l <= EPS_GUARD {
        return [0.0; 4];
    }
    let u = d * (1.0 / l);
    // P_uᵀ g = (g − û (û·g)) / L. / P_uᵀ g = (g − û (û·g)) / L.
    let gb = (g_u - u * u.dot(g_u)) * (1.0 / l);
    [-gb.x, -gb.y, gb.x, gb.y]
}

/// Градиент угла `atan2(w_y, w_x)` по концу вектора `w`.
/// Gradient of the angle `atan2(w_y, w_x)` w.r.t. the vector tip `w`.
///
/// # Математика / Math
/// `∂θ/∂w = perp(w)/|w|²`; при `|w| → 0` — нулевой градиент.
/// `∂θ/∂w = perp(w)/|w|²`; a zero gradient as `|w| → 0`.
pub(crate) fn angle_grad(w: Vec2) -> Vec2 {
    let l2 = w.dot(w);
    if l2 <= EPS_GUARD {
        return Vec2 { x: 0.0, y: 0.0 };
    }
    w.perp() * (1.0 / l2)
}

/// Единичное направление 3D из локальной карты `(θ, φ)`.
/// The unit 3D direction from the local chart `(θ, φ)`.
///
/// # Математика / Math
/// `MATH.md` §2: `d = (cos φ·cos θ, cos φ·sin θ, sin φ)`.
/// `MATH.md` §2: the same chart formula.
pub(crate) fn dir3(p: &[f64]) -> Vec3 {
    let th = at(p, 0);
    let ph = at(p, 1);
    let cp = ph.cos();
    Vec3 {
        x: cp * th.cos(),
        y: cp * th.sin(),
        z: ph.sin(),
    }
}

/// Частные производные направления 3D по `(θ, φ)`.
/// Partial derivatives of the 3D direction w.r.t. `(θ, φ)`.
///
/// # Математика / Math
/// `∂d/∂θ = (−cos φ·sin θ, cos φ·cos θ, 0)`,
/// `∂d/∂φ = (−sin φ·cos θ, −sin φ·sin θ, cos φ)`.
pub(crate) fn dir3_jac(p: &[f64]) -> (Vec3, Vec3) {
    let th = at(p, 0);
    let ph = at(p, 1);
    let (st, ct) = th.sin_cos();
    let (sp, cp) = ph.sin_cos();
    (
        Vec3 {
            x: -cp * st,
            y: cp * ct,
            z: 0.0,
        },
        Vec3 {
            x: -sp * ct,
            y: -sp * st,
            z: cp,
        },
    )
}

/// Ортонормированный базис дополнения к единичному `â`.
/// An orthonormal complement basis of the unit vector `â`.
///
/// # Математика / Math
/// `MATH.md` §5: ось выбирается по наименьшей `|âᵢ|` (устойчиво); базис
/// фиксируется на итерации, производные по `eᵢ` не учитываются.
/// `MATH.md` §5: the axis is chosen by the smallest `|âᵢ|` (robust); the basis is
/// frozen per iteration and derivatives w.r.t. `eᵢ` are not taken.
pub(crate) fn complement(a: Vec3) -> (Vec3, Vec3) {
    let ax = a.x.abs();
    let ay = a.y.abs();
    let az = a.z.abs();
    let axis = if ax <= ay && ax <= az {
        Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        }
    } else if ay <= az {
        Vec3 {
            x: 0.0,
            y: 1.0,
            z: 0.0,
        }
    } else {
        Vec3 {
            x: 0.0,
            y: 0.0,
            z: 1.0,
        }
    };
    let e1 = match a.cross(axis).normalized() {
        Some(v) => v,
        None => Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        },
    };
    let e2 = a.cross(e1);
    (e1, e2)
}

/// Кососимметричная матрица `[v]×` как построчный массив 3×3.
/// The skew-symmetric matrix `[v]×` as a row-major 3×3 array.
pub(crate) fn skew(v: Vec3) -> [[f64; 3]; 3] {
    [[0.0, -v.z, v.y], [v.z, 0.0, -v.x], [-v.y, v.x, 0.0]]
}
