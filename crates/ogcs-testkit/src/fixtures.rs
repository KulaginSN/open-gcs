// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-testkit (уровень 8)
// Файл   : src/fixtures.rs
// Назначение: типовые модели (3-4-5, четырёхзвенник, избыточная параллельность,
//             нулевая длина); единственный адаптер к API нижних уровней,
//             общие константы и приватные геометрические хелперы крейта.
// Purpose   : canonical models (3-4-5, four-bar, redundant parallelism, zero
//             length); the single adapter to the lower-level API, shared
//             constants and private geometric helpers of the crate.
//
// Математика: MATH.md §1 (масштаб), §2 (параметризации), §4 (невязки 2D),
//             §15 (пересечение окружностей), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! # Предполагаемый API нижних уровней / Assumed lower-level API
//!
//! Полные контракты соседних крейтов агенту не присланы; ниже — единственный
//! список внешних вызовов, на которые опирается крейт. Все они собраны здесь и
//! в `oracle.rs`/`assert.rs` через хелперы этого файла.
//! The full contracts of neighbouring crates were not provided; the list below
//! is the single set of external calls this crate relies on. All of them are
//! funnelled through the helpers of this file.
//!
//! ```text
//! ogcs_core:
//!   EntityId, ConstraintId: Copy + Eq + Ord + Debug
//!   Error::{DanglingRef{entity}, InvalidModel(&'static str)}, Result<T>
//!   Tolerances::for_scale(f64) -> Tolerances
//! ogcs_math:
//!   Vec2 { x: f64, y: f64 }, Vec2::new(f64, f64)
//! ogcs_autodiff:
//!   trait VarLayout { fn entity_range(&self, EntityId) -> Range<usize>; .. }
//! ogcs_geometry:
//!   ParamLayout: VarLayout; trait Entity (ARCHITECTURE.md §4)
//!   EntityKind::{Point2, Line2, Circle2, Arc2, Point3, Frame3}
//!   d2::{Point2, Line2, Circle2} — единичные дескрипторы (значения в SoA модели)
//!   d3::{Point3, Frame3}         — единичные дескрипторы
//! ogcs_constraints:
//!   trait Constraint, EvalCtx{x, layout, tol, scale}, Value::Const(f64),
//!   ConstraintKind, Degeneracy
//!   Coincident2{a,b}, Distance2{a,b,value}, Horizontal2{line}, Vertical2{line},
//!   Parallel2{a,b}, Perpendicular2{a,b}, PointOnLine2{point,line},
//!   PointOnCircle2{point,circle}, Radius2{circle,value}, EqualLength2{a,b},
//!   Concentric2{a,b}, Fix2{entity,x,y}, Coincident3{a,b}, Distance3{a,b,value}
//! ogcs_model:
//!   Model: Clone + Debug; Model::new()
//!   Model::add_entity(Box<dyn Entity>, &[f64]) -> EntityId
//!   Model::add_constraint(Box<dyn Constraint>) -> ConstraintId
//!   Model::layout() -> &ParamLayout
//!   Model::params() -> &[f64]; Model::params_mut() -> &mut [f64]
//!   Model::entity_ids() -> Vec<EntityId>; Model::entity(EntityId) -> Option<&dyn Entity>
//!   Model::constraint_ids() -> Vec<ConstraintId>
//!   Model::constraint(ConstraintId) -> Option<&dyn Constraint>
//!   Model::reorder_constraints(&[ConstraintId])
//!   Model::scale_lengths(f64)   // только линейные значения / length values only
//! ogcs_solver:  SolveResult { x: Vec<f64>, signature: BranchSignature, .. }
//! ogcs_branch:  BranchSignature { hash: u64, .. }
//! ```
//!
//! Запросы к владельцам крейтов / Requests to crate owners:
//! `Constraint::as_any()` (независимый оракул размерных ограничений),
//! `Model::scale_lengths` (метаморфное масштабирование),
//! селектор конца отрезка для `Coincident2` (привязка линий к точкам).
//! `Constraint::as_any()` (independent oracle for dimensional constraints),
//! `Model::scale_lengths` (metamorphic scaling),
//! an endpoint selector for `Coincident2` (line-to-point attachment).

use ogcs_constraints::d2::coincident::{Coincident2, PointOnCurve2};
use ogcs_constraints::d2::concentric::Concentric2;
use ogcs_constraints::d2::distance::Distance2;
use ogcs_constraints::d2::equal::EqualLength;
use ogcs_constraints::d2::fix::{Fix2, FixMode};
use ogcs_constraints::d2::orientation::{
    Collinear2, Horizontal2, Parallel2, Perpendicular2, Vertical2,
};
use ogcs_constraints::d2::radius::Radius;
use ogcs_constraints::{Coincident3, Distance3, Value};
use ogcs_core::{ConstraintId, EntityId, Error, Result, Tolerances};
use ogcs_geometry::{Circle2, EntityKind, Frame3, Line2, Point2, Point3};
use ogcs_math::Vec2;
use ogcs_model::Model;

/// Защита от деления на машинный ноль. `MATH.md` §20: `EPS_GUARD`.
/// Guard against division by machine zero. `MATH.md` §20: `EPS_GUARD`.
pub(crate) const EPS_GUARD: f64 = 1e-300;

/// Порог численного ранга относительно `|R₁₁|`. `MATH.md` §20: `TAU_RANK`.
/// Numerical rank threshold relative to `|R₁₁|`. `MATH.md` §20: `TAU_RANK`.
pub(crate) const TAU_RANK: f64 = 1e-12;

/// Шаг центральной разности. `MATH.md` §20: `FD_H_REL` (∛ε машинное).
/// Central-difference step. `MATH.md` §20: `FD_H_REL` (∛machine ε).
pub(crate) const FD_H_REL: f64 = 6.06e-6;

/// Максимум строк невязки на ограничение в dd-проходе оракула.
/// Каталог `MATH.md` §4–§5 даёт максимум 6 (`Lock`), берём запас.
/// Maximum residual rows per constraint in the oracle's dd path.
/// The `MATH.md` §4–§5 catalogue peaks at 6 (`Lock`); a margin is added.
pub(crate) const ORACLE_MAX_ROWS: usize = 8;

/// Максимальная арность, обслуживаемая dd-проходом оракула.
/// Поддержанные виды имеют арность ≤ 2; запас на шаблоны.
/// Maximum arity handled by the oracle's dd path.
/// Supported kinds have arity ≤ 2; the margin covers patterns.
pub(crate) const ORACLE_MAX_ARITY: usize = 4;

/// Полная окружность, рад. Геометрическая константа, не допуск.
/// Full turn, radians. A geometric constant, not a tolerance.
pub(crate) const TAU: f64 = 2.0 * std::f64::consts::PI;

/// Минимальная длина отрезка в «корректных» генерируемых моделях:
/// держим сущности вдали от вырождения `L → 0` (`MATH.md` §4).
/// Minimum segment length in "valid" generated models: keeps entities away
/// from the `L → 0` degeneracy (`MATH.md` §4).
pub(crate) const MIN_LINE_LEN: f64 = 1e-2;

/// Минимальный радиус в генерируемых моделях (`MATH.md` §4: `R → 0`).
/// Minimum radius in generated models (`MATH.md` §4: `R → 0`).
pub(crate) const MIN_RADIUS: f64 = 1e-2;

/// Добавляет точку 2D. / Adds a 2D point.
pub(crate) fn add_point(m: &mut Model, p: Vec2) -> EntityId {
    m.add_entity_obj(Box::new(Point2), &[p.x, p.y])
}

/// Добавляет отрезок 2D по двум концам. / Adds a 2D segment by its endpoints.
pub(crate) fn add_line(m: &mut Model, a: Vec2, b: Vec2) -> EntityId {
    m.add_entity_obj(Box::new(Line2::default()), &[a.x, a.y, b.x, b.y])
}

/// Добавляет окружность 2D. / Adds a 2D circle.
pub(crate) fn add_circle(m: &mut Model, c: Vec2, r: f64) -> EntityId {
    m.add_entity_obj(Box::new(Circle2), &[c.x, c.y, r])
}

/// Добавляет точку 3D. / Adds a 3D point.
pub(crate) fn add_point3(m: &mut Model, p: [f64; 3]) -> EntityId {
    m.add_entity_obj(Box::new(Point3), &p)
}

/// Добавляет кадр 3D: перенос + единичный кватернион (`MATH.md` §2, D-015).
/// Adds a 3D frame: translation plus a unit quaternion (`MATH.md` §2, D-015).
pub(crate) fn add_frame3(m: &mut Model, t: [f64; 3], q: [f64; 4]) -> EntityId {
    m.add_entity_obj(
        Box::new(Frame3),
        &[t[0], t[1], t[2], q[0], q[1], q[2], q[3]],
    )
}

/// Закрепляет точку в заданных координатах. / Pins a point at given coordinates.
pub(crate) fn fix_point(m: &mut Model, p: EntityId, at: Vec2) -> ConstraintId {
    m.add_constraint_obj(Box::new(Fix2::new(p, FixMode::Full, &[at.x, at.y])))
}

/// Расстояние между точками 2D. / Distance between two 2D points.
pub(crate) fn distance(m: &mut Model, a: EntityId, b: EntityId, d: f64) -> ConstraintId {
    m.add_constraint_obj(Box::new(Distance2::new(a, b, Value::Const(d))))
}

/// Совпадение точек 2D. / Coincidence of two 2D points.
pub(crate) fn coincident(m: &mut Model, a: EntityId, b: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Coincident2::new(a, b)))
}

/// Горизонтальность отрезка. / Horizontality of a segment.
pub(crate) fn horizontal(m: &mut Model, l: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Horizontal2::new(l)))
}

/// Вертикальность отрезка. / Verticality of a segment.
pub(crate) fn vertical(m: &mut Model, l: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Vertical2::new(l)))
}

/// Параллельность двух отрезков. / Parallelism of two segments.
pub(crate) fn parallel(m: &mut Model, a: EntityId, b: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Parallel2::new(a, b)))
}

/// Перпендикулярность двух отрезков. / Perpendicularity of two segments.
pub(crate) fn perpendicular(m: &mut Model, a: EntityId, b: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Perpendicular2::new(a, b)))
}

/// Точка на прямой. / Point on a line.
pub(crate) fn point_on_line(m: &mut Model, p: EntityId, l: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Collinear2::new(p, l)))
}

/// Точка на окружности. / Point on a circle.
pub(crate) fn point_on_circle(m: &mut Model, p: EntityId, c: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(PointOnCurve2::new(p, c)))
}

/// Радиус окружности. / Radius of a circle.
pub(crate) fn radius(m: &mut Model, c: EntityId, r: f64) -> ConstraintId {
    m.add_constraint_obj(Box::new(Radius::new(c, Value::Const(r))))
}

/// Равенство длин двух отрезков. / Equality of two segment lengths.
pub(crate) fn equal_length(m: &mut Model, a: EntityId, b: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(EqualLength::new(a, b)))
}

/// Концентричность двух окружностей. / Concentricity of two circles.
pub(crate) fn concentric(m: &mut Model, a: EntityId, b: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Concentric2::new(a, b)))
}

/// Совпадение точек 3D. / Coincidence of two 3D points.
pub(crate) fn coincident3(m: &mut Model, a: EntityId, b: EntityId) -> ConstraintId {
    m.add_constraint_obj(Box::new(Coincident3::new(a, b)))
}

/// Расстояние между точками 3D. / Distance between two 3D points.
pub(crate) fn distance3(m: &mut Model, a: EntityId, b: EntityId, d: f64) -> ConstraintId {
    m.add_constraint_obj(Box::new(Distance3::new(a, b, Value::Const(d))))
}

/// Срез параметров сущности внутри вектора `x`.
/// Slice of an entity's parameters inside the vector `x`.
///
/// # Ошибки / Errors
/// `DanglingRef` — сущность отсутствует в раскладке или `x` короток.
/// `DanglingRef` — the entity is missing from the layout or `x` is too short.
pub(crate) fn param_slice<'a>(m: &Model, x: &'a [f64], id: EntityId) -> Result<&'a [f64]> {
    let range = m.layout().entity_range(id);
    x.get(range).ok_or(Error::DanglingRef { entity: id })
}

/// Вид сущности по идентификатору. / Entity kind by identifier.
pub(crate) fn entity_kind(m: &Model, id: EntityId) -> Option<EntityKind> {
    m.entity(id).map(|e| e.kind())
}

/// Размер рабочего буфера: максимум из `residual_count` и `param_count`.
/// Scratch buffer size: the maximum of `residual_count` and `param_count`.
pub(crate) fn scratch_len(m: &Model) -> usize {
    let mut n = 1usize;
    for id in m.constraint_ids() {
        if let Some(c) = m.constraint(id) {
            n = n.max(c.residual_count());
        }
    }
    for id in m.entity_ids() {
        if let Some(e) = m.entity(id) {
            n = n.max(e.param_count());
        }
    }
    n
}

/// Характерный масштаб модели: диагональ габаритного короба (`MATH.md` §1).
/// Characteristic model scale: the bounding-box diagonal (`MATH.md` §1`).
///
/// Габариты строятся по параметрам известных видов; неизвестные виды
/// пропускаются. При вырожденном коробе возвращается 1.0.
/// The box is built from the parameters of known kinds; unknown kinds are
/// skipped. A degenerate box yields 1.0.
pub(crate) fn scale_of(m: &Model, x: &[f64]) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for id in m.entity_ids() {
        let (Some(kind), Ok(p)) = (entity_kind(m, id), param_slice(m, x, id)) else {
            continue;
        };
        match kind {
            EntityKind::Point => grow(&mut lo, &mut hi, p, 1, 0.0),
            EntityKind::Line => {
                grow(&mut lo, &mut hi, p, 1, 0.0);
                if let Some(rest) = p.get(2..) {
                    grow(&mut lo, &mut hi, rest, 1, 0.0);
                }
            }
            EntityKind::Circle => {
                let r = p.get(2).copied().unwrap_or(0.0);
                grow(&mut lo, &mut hi, p, 1, r);
            }
            EntityKind::Arc => {
                let r = arc_radius(p);
                grow(&mut lo, &mut hi, p, 1, r);
                if let Some(rest) = p.get(2..) {
                    grow(&mut lo, &mut hi, rest, 2, 0.0);
                }
            }
            EntityKind::Point3 => grow3(&mut lo, &mut hi, p),
            EntityKind::Frame3 => grow3(&mut lo, &mut hi, p),
            _ => {}
        }
    }
    let dx = hi[0] - lo[0];
    let dy = hi[1] - lo[1];
    let dz = hi[2] - lo[2];
    let diag = dx.hypot(dy).hypot(dz);
    if diag.is_finite() && diag > EPS_GUARD {
        diag
    } else {
        // Вырожденный/пустой короб: единичный масштаб. / Degenerate/empty box: unit scale.
        1.0
    }
}

/// Допуски, привязанные к масштабу модели (`MATH.md` §1).
/// Tolerances bound to the model scale (`MATH.md` §1).
pub(crate) fn tolerances_for(m: &Model, x: &[f64]) -> Tolerances {
    Tolerances::for_scale(scale_of(m, x))
}

/// Расширяет габариты парами координат с запасом `pad`.
/// Extends the box by coordinate pairs with a `pad` margin.
fn grow(lo: &mut [f64; 3], hi: &mut [f64; 3], p: &[f64], pairs: usize, pad: f64) {
    for i in 0..pairs {
        let base = i.saturating_mul(2);
        let (Some(&x), Some(&y)) = (p.get(base), p.get(base.saturating_add(1))) else {
            continue;
        };
        lo[0] = lo[0].min(x - pad);
        hi[0] = hi[0].max(x + pad);
        lo[1] = lo[1].min(y - pad);
        hi[1] = hi[1].max(y + pad);
        lo[2] = lo[2].min(0.0);
        hi[2] = hi[2].max(0.0);
    }
}

/// Расширяет габариты тройкой координат. / Extends the box by a coordinate triple.
fn grow3(lo: &mut [f64; 3], hi: &mut [f64; 3], p: &[f64]) {
    for (k, slot_lo) in lo.iter_mut().enumerate() {
        let Some(&v) = p.get(k) else { continue };
        *slot_lo = slot_lo.min(v);
        if let Some(slot_hi) = hi.get_mut(k) {
            *slot_hi = slot_hi.max(v);
        }
    }
}

/// Радиус дуги «центр + две точки» (`MATH.md` §2).
/// Radius of a "centre + two points" arc (`MATH.md` §2).
fn arc_radius(p: &[f64]) -> f64 {
    let (Some(&cx), Some(&cy), Some(&px), Some(&py)) = (p.first(), p.get(1), p.get(2), p.get(3))
    else {
        return 0.0;
    };
    (px - cx).hypot(py - cy)
}

/// Пересечение двух окружностей, `sign = ±1` выбирает ветвь (`MATH.md` §15).
/// Intersection of two circles, `sign = ±1` selects the branch (`MATH.md` §15).
///
/// `None` — окружности не пересекаются либо центры совпали (вырождение).
/// `None` — the circles do not intersect or the centres coincide (degeneracy).
pub(crate) fn circle_circle(c1: Vec2, r1: f64, c2: Vec2, r2: f64, sign: f64) -> Option<Vec2> {
    let dx = c2.x - c1.x;
    let dy = c2.y - c1.y;
    let d = dx.hypot(dy);
    if d.is_nan() || d <= EPS_GUARD || d > r1 + r2 || d < (r1 - r2).abs() {
        return None;
    }
    let ex = dx / d;
    let ey = dy / d;
    let a = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
    let h2 = r1 * r1 - a * a;
    let h = if h2 > 0.0 { h2.sqrt() } else { 0.0 };
    Some(Vec2::new(
        c1.x + a * ex - sign * h * ey,
        c1.y + a * ey + sign * h * ex,
    ))
}

/// Расстояние между двумя точками 2D. / Distance between two 2D points.
pub(crate) fn dist2(a: Vec2, b: Vec2) -> f64 {
    (a.x - b.x).hypot(a.y - b.y)
}

/// Прямоугольный треугольник 3-4-5, полностью определённый (DOF = 0).
/// A fully constrained 3-4-5 right triangle (DOF = 0).
///
/// # Математика / Math
/// `MATH.md` §4: `r = |p − q| − d`. Катеты 3 и 4 заданы расстояниями, гипотенуза
/// 5 — расстоянием; вершины A и B закреплены, сторона AB = 4 следует из координат.
/// `MATH.md` §4: `r = |p − q| − d`. The legs 3 and 4 are distances, the hypotenuse
/// 5 is a distance; vertices A and B are pinned, side AB = 4 follows from coordinates.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы. / Dimensionless internal units.
///
/// # Вырождения / Degeneracies
/// Нет: все длины строго положительны. / None: all lengths are strictly positive.
pub fn triangle_345() -> Model {
    let mut m = Model::new();
    let a = Vec2::new(0.0, 0.0);
    let b = Vec2::new(4.0, 0.0);
    let c = Vec2::new(0.0, 3.0);
    let ia = add_point(&mut m, a);
    let ib = add_point(&mut m, b);
    let ic = add_point(&mut m, c);
    fix_point(&mut m, ia, a);
    fix_point(&mut m, ib, b);
    distance(&mut m, ia, ic, 3.0);
    distance(&mut m, ib, ic, 5.0);
    m
}

/// Плоский четырёхзвенник Грасгофа, подвижность 1 (`MATH.md` §17).
/// A planar Grashof four-bar linkage, mobility 1 (`MATH.md` §17).
///
/// # Математика / Math
/// Стойка 4, кривошип 1, шатун 3, коромысло 3: `s + l = 5 ≤ p + q = 6`.
/// Стартовая конфигурация получена пересечением окружностей (`MATH.md` §15).
/// Ground 4, crank 1, coupler 3, rocker 3: `s + l = 5 ≤ p + q = 6`.
/// The start configuration comes from a circle intersection (`MATH.md` §15).
///
/// # Единицы / Units
/// Безразмерные; подвижность — целое. / Dimensionless; mobility is an integer.
///
/// # Вырождения / Degeneracies
/// Стартовый угол 0.6 рад вдали от мёртвых точек.
/// The start angle 0.6 rad is away from dead centres.
pub fn four_bar_linkage() -> Model {
    // Длины звеньев и стартовый угол кривошипа. / Link lengths and crank start angle.
    const GROUND: f64 = 4.0;
    const CRANK: f64 = 1.0;
    const COUPLER: f64 = 3.0;
    const ROCKER: f64 = 3.0;
    const THETA0: f64 = 0.6;

    let mut m = Model::new();
    let o2 = Vec2::new(0.0, 0.0);
    let o4 = Vec2::new(GROUND, 0.0);
    let a = Vec2::new(CRANK * THETA0.cos(), CRANK * THETA0.sin());
    // Ветвь «выше стойки»; при недостижимости — детерминированный запасной вариант.
    // The "above ground" branch; a deterministic fallback if unreachable.
    let b = circle_circle(a, COUPLER, o4, ROCKER, 1.0).unwrap_or(Vec2::new(GROUND, ROCKER));

    let io2 = add_point(&mut m, o2);
    let io4 = add_point(&mut m, o4);
    let ia = add_point(&mut m, a);
    let ib = add_point(&mut m, b);
    fix_point(&mut m, io2, o2);
    fix_point(&mut m, io4, o4);
    distance(&mut m, io2, ia, CRANK);
    distance(&mut m, ia, ib, COUPLER);
    distance(&mut m, io4, ib, ROCKER);
    m
}

/// Избыточная параллельность: два одинаковых ограничения на две прямые.
/// Redundant parallelism: two identical constraints on the same two lines.
///
/// # Математика / Math
/// `MATH.md` §13: структурный анализ не видит численного совпадения строк;
/// ранг якобиана равен 1 при двух строках (`MATH.md` §9).
/// `MATH.md` §13: structural analysis misses numerically identical rows;
/// the Jacobian rank is 1 for two rows (`MATH.md` §9).
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Вырождения / Degeneracies
/// Прямые не параллельны в стартовой конфигурации — избыточность видна по рангу.
/// The lines are not parallel initially — the redundancy shows up in the rank.
pub fn redundant_parallel() -> Model {
    let mut m = Model::new();
    let l1 = add_line(&mut m, Vec2::new(0.0, 0.0), Vec2::new(4.0, 1.0));
    let l2 = add_line(&mut m, Vec2::new(0.0, 2.0), Vec2::new(3.0, 3.0));
    parallel(&mut m, l1, l2);
    parallel(&mut m, l1, l2);
    m
}

/// Патологическая модель: нулевая длина прямой и совпадающие точки.
/// Pathological model: a zero-length line and coincident points.
///
/// # Математика / Math
/// `MATH.md` §4: детектор обязан вернуть `Degeneracy`, невязка обязана остаться
/// конечной; направление при `L < ε_lin` берётся устойчиво.
/// `MATH.md` §4: the detector must return `Degeneracy` while the residual stays
/// finite; the direction for `L < ε_lin` is taken robustly.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Вырождения / Degeneracies
/// `ZeroLength` у прямой, нулевое расстояние у совпадающих точек.
/// `ZeroLength` on the line, zero distance on the coincident points.
pub fn pathological_zero_length() -> Model {
    let mut m = Model::new();
    let p = add_point(&mut m, Vec2::new(1.0, 1.0));
    let q = add_point(&mut m, Vec2::new(1.0, 1.0));
    let degenerate = add_line(&mut m, Vec2::new(2.0, 2.0), Vec2::new(2.0, 2.0));
    let regular = add_line(&mut m, Vec2::new(0.0, 0.0), Vec2::new(3.0, 1.0));
    distance(&mut m, p, q, 0.0);
    parallel(&mut m, degenerate, regular);
    m
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assert::assert_dof;
    use crate::oracle::residual_norm_high_precision;
    use ogcs_constraints::EvalCtx;

    // Малый относительный допуск проверки согласованности фикстур.
    // Small relative tolerance for fixture consistency checks.
    const FIXTURE_TOL: f64 = 1e-9;

    #[test]
    fn triangle_345_is_well_constrained_and_consistent() {
        let m = triangle_345();
        assert_dof(&m, 0);
        let x = m.params().to_vec();
        let s = scale_of(&m, &x);
        let n = residual_norm_high_precision(&m, &x);
        assert!(n <= FIXTURE_TOL * s, "norm={n}, scale={s}");
    }

    #[test]
    fn four_bar_linkage_has_mobility_one() {
        let m = four_bar_linkage();
        assert_dof(&m, 1);
        let x = m.params().to_vec();
        let s = scale_of(&m, &x);
        let n = residual_norm_high_precision(&m, &x);
        assert!(n <= FIXTURE_TOL * s, "norm={n}, scale={s}");
    }

    #[test]
    fn redundant_parallel_is_rank_deficient() {
        let m = redundant_parallel();
        // 8 параметров, две одинаковые строки → ранг 1. / 8 params, two equal rows → rank 1.
        assert_dof(&m, 7);
    }

    #[test]
    fn pathological_zero_length_keeps_residuals_finite() {
        let m = pathological_zero_length();
        let x = m.params().to_vec();
        let n = residual_norm_high_precision(&m, &x);
        assert!(n.is_finite(), "norm={n}");

        let tol = tolerances_for(&m, &x);
        let layout = m.layout();
        let ctx = EvalCtx {
            x: &x,
            layout: &layout,
            tol: &tol,
            scale: scale_of(&m, &x),
        };
        let mut detected = false;
        for id in m.constraint_ids() {
            if let Some(c) = m.constraint(id) {
                detected |= c.degeneracy(&ctx).is_some();
            }
        }
        assert!(
            detected,
            "degeneracy must be reported / вырождение обязано быть найдено"
        );
    }

    #[test]
    fn fixtures_are_bitwise_reproducible() {
        let a = triangle_345();
        let b = triangle_345();
        let xa: Vec<u64> = a.params().iter().map(|v| v.to_bits()).collect();
        let xb: Vec<u64> = b.params().iter().map(|v| v.to_bits()).collect();
        assert_eq!(xa, xb);
    }

    #[test]
    fn circle_circle_returns_point_on_both_circles() {
        let c1 = Vec2::new(0.0, 0.0);
        let c2 = Vec2::new(4.0, 0.0);
        let p = circle_circle(c1, 3.0, c2, 3.0, 1.0).unwrap();
        assert!((dist2(p, c1) - 3.0).abs() <= 1e-12);
        assert!((dist2(p, c2) - 3.0).abs() <= 1e-12);
        assert!(circle_circle(c1, 1.0, c2, 1.0, 1.0).is_none());
        assert!(circle_circle(c1, 1.0, c1, 1.0, 1.0).is_none());
    }

    #[test]
    fn scale_of_empty_model_is_unit() {
        let m = Model::new();
        let x = m.params().to_vec();
        assert_eq!(scale_of(&m, &x).to_bits(), 1.0f64.to_bits());
    }
}
