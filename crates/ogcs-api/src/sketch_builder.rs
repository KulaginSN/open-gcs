// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/sketch_builder.rs
// Назначение: удобное построение 2D-эскиза — сущности и ограничения каталога.
// Purpose   : convenient 2D sketch construction — catalog entities and constraints.
//
// Математика: MATH.md §2 (параметризации и DOF), §3–§4 (формулировки невязок 2D),
//             §1 (конверсия градусов в радианы на границе API)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: варианты EntityKind::{Point, Line, Circle, Arc, BSpline} и
//              ConstraintKind::{Coincident, Distance, Horizontal, Vertical, Parallel,
//              Perpendicular, Tangent, EqualLength, EqualRadius, Symmetric, Radius,
//              Angle, Fix} соответствуют каталогу MATH.md §2–§4.
// Assumption 1: the listed EntityKind/ConstraintKind variants match the MATH catalog.
// Допущение 2: методы построителя не возвращают Result по контракту, поэтому первая
//              ошибка запоминается в транзакции, а дескриптор-заглушка — Default-ID.
// Assumption 2: builder methods do not return Result per the contract, so the first error
//              is recorded in the transaction and a placeholder Default-ID handle is returned.
// Допущение 3: сторона касания и ветвь выбираются решателем (ogcs-branch), поэтому
//              `tangent` не принимает знак σ.
// Assumption 3: the tangency side and branch are chosen by the solver (ogcs-branch),
//              hence `tangent` takes no σ sign.

use ogcs_constraints::ConstraintKind;
use ogcs_core::{Error, EntityId, Result};
use ogcs_geometry::EntityKind;
use ogcs_model::Model;

use crate::handles::{
    ConstraintHandle, EntityHandle, LineHandle, ParamHandle, PlaneRef, PointHandle, SketchHandle,
};
use crate::session::check_finite;
use crate::transaction::{record, record_err};

/// Минимальное число опорных точек сплайна. / Minimum number of spline control points.
const MIN_SPLINE_POINTS: usize = 2;

/// Построитель 2D-эскиза на плоскости. / A 2D sketch builder on a plane.
///
/// # Математика / Math
/// `MATH.md` §2: Point — 2 параметра, Line — 4, Circle — 3, Arc — 6, BSpline — 2·#ctrl;
/// §3: невязки формулируются как `|p−q| − d`, `cross(û,v̂)`, `atan2` для углов.
/// `MATH.md` §2: the parameter counts above; §3: residuals use `|p−q| − d`,
/// `cross(û,v̂)` and `atan2` for angles.
///
/// # Единицы / Units
/// Координаты и длины — внутренние безразмерные; `angle` принимает градусы и
/// конвертирует их в радианы на этой границе (`MATH.md` §1).
/// Coordinates and lengths are internal dimensionless; `angle` takes degrees and converts
/// them to radians at this boundary (`MATH.md` §1).
///
/// # Ошибки / Errors
/// Ошибки создания и некорректных аргументов накапливаются и возвращаются из
/// `TransactionHandle::commit` с откатом; `dimension_param` возвращает ошибку сразу.
/// Creation and argument errors are recorded and returned from
/// `TransactionHandle::commit` with a rollback; `dimension_param` returns errors immediately.
pub struct SketchBuilder<'a> {
    /// Модель транзакции. / The transaction model.
    model: &'a mut Model,
    /// Слот первой ошибки транзакции. / The transaction's first-error slot.
    error: &'a mut Option<Error>,
    /// Опорная плоскость эскиза. / The supporting plane of the sketch.
    plane: PlaneRef,
}

impl<'a> SketchBuilder<'a> {
    /// Создание построителя (внутренний конструктор транзакции).
    /// Creating the builder (the internal transaction constructor).
    pub(crate) fn new(
        model: &'a mut Model,
        error: &'a mut Option<Error>,
        plane: PlaneRef,
    ) -> Self {
        Self {
            model,
            error,
            plane,
        }
    }

    /// Точка `(x, y)`. / A point `(x, y)`.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: Point — 2 параметра, 2 DOF, внутренних невязок нет.
    /// `MATH.md` §2: Point — 2 parameters, 2 DOF, no internal residuals.
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные. / Internal dimensionless units.
    pub fn point(&mut self, x: f64, y: f64) -> PointHandle {
        let x = self.scalar(x, "api: non-finite point x");
        let y = self.scalar(y, "api: non-finite point y");
        PointHandle(self.add_entity(EntityKind::Point, &[x, y]))
    }

    /// Отрезок между двумя точками. / A segment between two points.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: Line — 4 параметра; §0: `û = (b−a)/|b−a|`.
    /// `MATH.md` §2: Line — 4 parameters; §0: `û = (b−a)/|b−a|`.
    pub fn line(&mut self, a: PointHandle, b: PointHandle) -> LineHandle {
        let (ax, ay) = self.xy(a);
        let (bx, by) = self.xy(b);
        LineHandle(self.add_entity(EntityKind::Line, &[ax, ay, bx, by]))
    }

    /// Окружность с центром и радиусом. / A circle with a centre and a radius.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: Circle — 3 параметра; §4: вырождение `R → 0` детектируется ограничением.
    /// `MATH.md` §2: Circle — 3 parameters; §4: the `R → 0` degeneracy is detected by constraints.
    ///
    /// # Единицы / Units
    /// Радиус — внутренняя длина, `r ≥ 0`. / The radius is an internal length, `r ≥ 0`.
    pub fn circle(&mut self, c: PointHandle, r: f64) -> EntityHandle {
        let r = self.nonneg(r, "api: negative circle radius");
        let (cx, cy) = self.xy(c);
        EntityHandle(self.add_entity(EntityKind::Circle, &[cx, cy, r]))
    }

    /// Дуга по центру и двум крайним точкам. / An arc by centre and two end points.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: Arc — 6 параметров, 5 DOF, внутренняя невязка `|p₀−c| − |p₁−c| = 0`.
    /// `MATH.md` §2: Arc — 6 parameters, 5 DOF, internal residual `|p₀−c| − |p₁−c| = 0`.
    pub fn arc(&mut self, c: PointHandle, a: PointHandle, b: PointHandle) -> EntityHandle {
        let (cx, cy) = self.xy(c);
        let (ax, ay) = self.xy(a);
        let (bx, by) = self.xy(b);
        EntityHandle(self.add_entity(EntityKind::Arc, &[cx, cy, ax, ay, bx, by]))
    }

    /// B-сплайн по опорным точкам (узлы фиксированы).
    /// A B-spline through control points (fixed knots).
    ///
    /// # Математика / Math
    /// `MATH.md` §2: BSpline — `2·#ctrl` параметров, узлы фиксированы.
    /// `MATH.md` §2: BSpline — `2·#ctrl` parameters, fixed knots.
    ///
    /// # Ошибки / Errors
    /// Менее двух точек — `InvalidModel` (запоминается в транзакции).
    /// Fewer than two points — `InvalidModel` (recorded in the transaction).
    pub fn spline(&mut self, pts: &[PointHandle]) -> EntityHandle {
        if pts.len() < MIN_SPLINE_POINTS {
            record_err(
                self.error,
                Err(Error::InvalidModel("api: spline needs at least two points")),
            );
            return EntityHandle(EntityId::default());
        }
        let mut params: Vec<f64> = Vec::with_capacity(pts.len().saturating_mul(2));
        for p in pts {
            let (x, y) = self.xy(*p);
            params.push(x);
            params.push(y);
        }
        EntityHandle(self.add_entity(EntityKind::BSpline, &params))
    }

    /// Совмещение двух точек. / Coincidence of two points.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = p − q`, 2 невязки, снимает 2 DOF.
    /// `MATH.md` §4: `r = p − q`, 2 residuals, removes 2 DOF.
    pub fn coincident(&mut self, a: PointHandle, b: PointHandle) -> ConstraintHandle {
        self.constraint(ConstraintKind::Coincident, &[a.0, b.0], &[])
    }

    /// Расстояние между точками. / Distance between points.
    ///
    /// # Математика / Math
    /// `MATH.md` §3–§4: `r = |p−q| − d` (не квадратичная форма), 1 невязка, 1 DOF.
    /// `MATH.md` §3–§4: `r = |p−q| − d` (not the squared form), 1 residual, 1 DOF.
    ///
    /// # Единицы / Units
    /// `d ≥ 0` — внутренняя длина. / `d ≥ 0` is an internal length.
    pub fn distance(&mut self, a: PointHandle, b: PointHandle, d: f64) -> ConstraintHandle {
        let d = self.nonneg(d, "api: negative distance value");
        self.constraint(ConstraintKind::Distance, &[a.0, b.0], &[d])
    }

    /// Горизонтальность отрезка. / Horizontality of a segment.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = û_y`, 1 невязка, 1 DOF. / `r = û_y`, 1 residual, 1 DOF.
    pub fn horizontal(&mut self, l: LineHandle) -> ConstraintHandle {
        self.expect_line(l.0);
        self.constraint(ConstraintKind::Horizontal, &[l.0], &[])
    }

    /// Вертикальность отрезка. / Verticality of a segment.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = û_x`, 1 невязка, 1 DOF. / `r = û_x`, 1 residual, 1 DOF.
    pub fn vertical(&mut self, l: LineHandle) -> ConstraintHandle {
        self.expect_line(l.0);
        self.constraint(ConstraintKind::Vertical, &[l.0], &[])
    }

    /// Параллельность двух отрезков. / Parallelism of two segments.
    ///
    /// # Математика / Math
    /// `MATH.md` §3–§4: одна невязка `cross(û, v̂)`; две невязки избыточны.
    /// `MATH.md` §3–§4: a single residual `cross(û, v̂)`; two residuals would be redundant.
    pub fn parallel(&mut self, a: LineHandle, b: LineHandle) -> ConstraintHandle {
        self.expect_line(a.0);
        self.expect_line(b.0);
        self.constraint(ConstraintKind::Parallel, &[a.0, b.0], &[])
    }

    /// Перпендикулярность двух отрезков. / Perpendicularity of two segments.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = dot(û, v̂)`, 1 невязка, 1 DOF. / `r = dot(û, v̂)`, 1 residual, 1 DOF.
    pub fn perpendicular(&mut self, a: LineHandle, b: LineHandle) -> ConstraintHandle {
        self.expect_line(a.0);
        self.expect_line(b.0);
        self.constraint(ConstraintKind::Perpendicular, &[a.0, b.0], &[])
    }

    /// Касание двух кривых. / Tangency of two curves.
    ///
    /// # Математика / Math
    /// `MATH.md` §3–§4: знаковое расстояние; ветвь (внешнее/внутреннее) выбирает `ogcs-branch`.
    /// `MATH.md` §3–§4: signed distance; the branch (external/internal) is chosen by `ogcs-branch`.
    pub fn tangent(&mut self, a: EntityHandle, b: EntityHandle) -> ConstraintHandle {
        self.constraint(ConstraintKind::Tangent, &[a.0, b.0], &[])
    }

    /// Равенство длин или радиусов (по типу сущностей).
    /// Equality of lengths or radii (dispatched by entity kind).
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `EqualLength: L₁ − L₂`, `EqualRadius: R₁ − R₂`, по 1 невязке.
    /// `MATH.md` §4: `EqualLength: L₁ − L₂`, `EqualRadius: R₁ − R₂`, one residual each.
    pub fn equal(&mut self, a: EntityHandle, b: EntityHandle) -> ConstraintHandle {
        let ka = self.model.entity_kind(a.0);
        let kb = self.model.entity_kind(b.0);
        let radial = ka == EntityKind::Circle
            || kb == EntityKind::Circle
            || ka == EntityKind::Arc
            || kb == EntityKind::Arc;
        let kind = if radial {
            ConstraintKind::EqualRadius
        } else {
            ConstraintKind::EqualLength
        };
        self.constraint(kind, &[a.0, b.0], &[])
    }

    /// Симметрия двух точек относительно оси. / Symmetry of two points about an axis.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: две невязки — середина на оси и перпендикулярность `q−p` оси.
    /// `MATH.md` §4: two residuals — the midpoint on the axis and `q−p` perpendicular to it.
    pub fn symmetric(
        &mut self,
        a: PointHandle,
        b: PointHandle,
        axis: LineHandle,
    ) -> ConstraintHandle {
        self.expect_line(axis.0);
        self.constraint(ConstraintKind::Symmetric, &[a.0, b.0, axis.0], &[])
    }

    /// Радиус окружности или дуги. / Radius of a circle or an arc.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = R − d`, 1 невязка, 1 DOF. / `r = R − d`, 1 residual, 1 DOF.
    pub fn radius(&mut self, c: EntityHandle, r: f64) -> ConstraintHandle {
        let r = self.nonneg(r, "api: negative radius value");
        self.constraint(ConstraintKind::Radius, &[c.0], &[r])
    }

    /// Угол между отрезками в градусах. / The angle between segments in degrees.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: конверсия единиц на границе API; §3–§4: невязка
    /// `wrap_pi(atan2(cross, dot) − θ)`, θ в радианах.
    /// `MATH.md` §1: unit conversion at the API boundary; §3–§4: the residual
    /// `wrap_pi(atan2(cross, dot) − θ)` with θ in radians.
    ///
    /// # Единицы / Units
    /// `deg` — градусы, внутри хранятся радианы. / `deg` are degrees, radians are stored internally.
    pub fn angle(&mut self, a: LineHandle, b: LineHandle, deg: f64) -> ConstraintHandle {
        self.expect_line(a.0);
        self.expect_line(b.0);
        let deg = self.scalar(deg, "api: non-finite angle");
        let rad = deg.to_radians();
        self.constraint(ConstraintKind::Angle, &[a.0, b.0], &[rad])
    }

    /// Фиксация сущности в текущем положении. / Fixing an entity at its current placement.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `Fix: x − x_fixed`, число невязок по режиму.
    /// `MATH.md` §4: `Fix: x − x_fixed`, the residual count depends on the mode.
    pub fn fix<E: Into<EntityHandle>>(&mut self, e: E) -> ConstraintHandle {
        let e = e.into();
        let params = self.model.entity_params(e.0).to_vec();
        self.constraint(ConstraintKind::Fix, &[e.0], &params)
    }

    /// Привязка размера ограничения к параметру-выражению.
    /// Binding a constraint dimension to a parameter expression.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: параметр хранится во внутренних безразмерных единицах.
    /// `MATH.md` §1: the parameter is stored in internal dimensionless units.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel`/`DanglingRef` — неизвестный параметр или ограничение.
    /// `InvalidModel`/`DanglingRef` — an unknown parameter or constraint.
    pub fn dimension_param(&mut self, c: ConstraintHandle, p: ParamHandle) -> Result<()> {
        self.model.bind_param(c.0, p.0)
    }

    /// Завершение эскиза: регистрация плоскости в модели.
    /// Finishing the sketch: registering its plane in the model.
    ///
    /// # Математика / Math
    /// `MATH.md` §15: базис плоскости — правый ортонормированный.
    /// `MATH.md` §15: the plane basis is right-handed orthonormal.
    ///
    /// # Ошибки / Errors
    /// Ошибка плоскости запоминается и возвращается из `commit`.
    /// A plane error is recorded and returned from `commit`.
    pub fn finish(self) -> SketchHandle {
        let r = match self.plane.basis(self.model) {
            Ok((o, x, y)) => self.model.add_sketch(o, x, y),
            Err(e) => Err(e),
        };
        SketchHandle(record(self.error, r))
    }

    /// Создание сущности с накоплением ошибки. / Creating an entity while recording errors.
    fn add_entity(&mut self, kind: EntityKind, params: &[f64]) -> EntityId {
        let r = self.model.add_entity(kind, params);
        record(self.error, r)
    }

    /// Создание ограничения с накоплением ошибки. / Creating a constraint while recording errors.
    fn constraint(
        &mut self,
        kind: ConstraintKind,
        entities: &[EntityId],
        values: &[f64],
    ) -> ConstraintHandle {
        let r = self.model.add_constraint(kind, entities, values);
        ConstraintHandle(record(self.error, r))
    }

    /// Координаты точки из модели. / Point coordinates read from the model.
    fn xy(&self, p: PointHandle) -> (f64, f64) {
        let ps = self.model.entity_params(p.0);
        (
            ps.first().copied().unwrap_or(0.0),
            ps.get(1).copied().unwrap_or(0.0),
        )
    }

    /// Проверка конечности скаляра. / Finiteness check of a scalar.
    fn scalar(&mut self, v: f64, what: &'static str) -> f64 {
        match check_finite(v, what) {
            Ok(()) => v,
            Err(e) => {
                record_err(self.error, Err(e));
                0.0
            }
        }
    }

    /// Проверка неотрицательной длины. / Non-negative length check.
    fn nonneg(&mut self, v: f64, what: &'static str) -> f64 {
        let v = self.scalar(v, "api: non-finite length");
        if v < 0.0 {
            record_err(self.error, Err(Error::InvalidModel(what)));
            return 0.0;
        }
        v
    }

    /// Проверка типа «отрезок» под `debug-checks`.
    /// The "segment" kind check under `debug-checks`.
    #[cfg(feature = "debug-checks")]
    fn expect_line(&mut self, e: EntityId) {
        if self.model.entity_kind(e) != EntityKind::Line {
            record_err(
                self.error,
                Err(Error::InvalidModel("api: constraint expects a line entity")),
            );
        }
    }

    /// Без проверок типов в обычной сборке. / No kind checks in a normal build.
    #[cfg(not(feature = "debug-checks"))]
    fn expect_line(&mut self, _e: EntityId) {}
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::session::Session;
    use ogcs_core::ParamId;
    use ogcs_solver::Settings;

    #[test]
    fn builder_creates_sketch_and_commit_succeeds() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::XY);
        let a = sk.point(0.0, 0.0);
        let b = sk.point(10.0, 0.0);
        let l = sk.line(a, b);
        let _c1 = sk.horizontal(l);
        let _c2 = sk.distance(a, b, 10.0);
        let _c3 = sk.fix(a);
        let _h = sk.finish();
        assert!(tx.commit().is_ok());
    }

    #[test]
    fn distinct_points_get_distinct_handles() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::XY);
        let a = sk.point(0.0, 0.0);
        let b = sk.point(1.0, 1.0);
        assert_ne!(a, b);
        let _h = sk.finish();
        assert!(tx.commit().is_ok());
    }

    #[test]
    fn non_finite_coordinate_is_rejected_on_commit() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::XY);
        let _p = sk.point(f64::NAN, 0.0);
        let _h = sk.finish();
        assert!(tx.commit().is_err());
    }

    #[test]
    fn negative_distance_is_rejected_on_commit() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::XY);
        let a = sk.point(0.0, 0.0);
        let b = sk.point(1.0, 0.0);
        let _c = sk.distance(a, b, -1.0);
        let _h = sk.finish();
        assert!(tx.commit().is_err());
    }

    #[test]
    fn short_spline_is_rejected_on_commit() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::YZ);
        let a = sk.point(0.0, 0.0);
        let _e = sk.spline(&[a]);
        let _h = sk.finish();
        assert!(tx.commit().is_err());
    }

    #[test]
    fn rollback_discards_built_entities() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::ZX);
        let _a = sk.point(0.0, 0.0);
        let _h = sk.finish();
        tx.rollback();
        let tx2 = s.begin();
        assert!(tx2.commit().is_ok());
    }

    #[test]
    fn angle_accepts_degrees_and_circle_entities() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::XY);
        let a = sk.point(0.0, 0.0);
        let b = sk.point(1.0, 0.0);
        let c = sk.point(0.0, 1.0);
        let l1 = sk.line(a, b);
        let l2 = sk.line(a, c);
        let _ang = sk.angle(l1, l2, 90.0);
        let circ = sk.circle(a, 5.0);
        let _r = sk.radius(circ, 5.0);
        let _eq = sk.equal(circ, circ);
        let _h = sk.finish();
        assert!(tx.commit().is_ok());
    }

    #[test]
    fn unknown_parameter_binding_is_rejected() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::XY);
        let a = sk.point(0.0, 0.0);
        let b = sk.point(1.0, 0.0);
        let c = sk.distance(a, b, 1.0);
        assert!(sk
            .dimension_param(c, ParamHandle(ParamId::default()))
            .is_err());
        let _h = sk.finish();
        tx.rollback();
    }
}
