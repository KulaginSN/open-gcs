// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/constraint.rs
// Назначение: контракт ограничения, контекст вычисления и перечни видов.
// Purpose   : the constraint contract, the evaluation context and the kind catalogues.
//
// Математика: MATH.md §3 (формы невязок), §11 (якобианы), §6 (soft/ref)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — autodiff, geometry, core.

use crate::degeneracy::Degeneracy;
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{EntityId, Result, Tolerances, VarId};
use ogcs_geometry::ParamLayout;

/// Контекст вычисления невязок и якобиана ограничения.
/// The evaluation context for a constraint's residuals and Jacobian.
///
/// # Математика / Math
/// `MATH.md` §3: невязки масштабируются к единицам длины по `scale`; допуски — из
/// `tol`. `x` — глобальный вектор параметров, `layout` — раскладка по сущностям.
/// `MATH.md` §3: residuals are scaled to length units via `scale`; tolerances come
/// from `tol`. `x` is the global parameter vector, `layout` the per-entity layout.
///
/// # Единицы / Units
/// `x`/`scale` — внутренние безразмерные величины. / `x`/`scale` are internal units.
#[derive(Clone, Copy, Debug)]
pub struct EvalCtx<'a> {
    /// Глобальный вектор параметров. / The global parameter vector.
    pub x: &'a [f64],
    /// Раскладка параметров по сущностям. / The per-entity parameter layout.
    pub layout: &'a ParamLayout,
    /// Допуски модели. / The model tolerances.
    pub tol: &'a Tolerances,
    /// Характерный масштаб модели. / The model's characteristic scale.
    pub scale: f64,
}

/// Вид ограничения — ключ реестра и метка в отчётах.
/// A constraint kind — the registry key and a report label.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: an enumeration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ConstraintKind {
    /// Совпадение точек/сущностей. / Coincidence of points/entities.
    Coincident,
    /// Расстояние. / Distance.
    Distance,
    /// Угол. / Angle.
    Angle,
    /// Горизонтальность прямой. / Line horizontality.
    Horizontal,
    /// Вертикальность прямой. / Line verticality.
    Vertical,
    /// Параллельность. / Parallelism.
    Parallel,
    /// Перпендикулярность. / Perpendicularity.
    Perpendicular,
    /// Касание. / Tangency.
    Tangent,
    /// Концентричность. / Concentricity.
    Concentric,
    /// Равенство длин. / Equal length.
    EqualLength,
    /// Равенство радиусов. / Equal radius.
    EqualRadius,
    /// Равенство кривизн. / Equal curvature.
    EqualCurvature,
    /// Симметрия. / Symmetry.
    Symmetric,
    /// Середина отрезка. / Segment midpoint.
    Midpoint,
    /// Радиус. / Radius.
    Radius,
    /// Диаметр. / Diameter.
    Diameter,
    /// Длина дуги. / Arc length.
    ArcLength,
    /// Длина кривой. / Curve length.
    CurveLength,
    /// Стык сплайнов. / Spline join.
    SplineJoin,
    /// Фиксация контрольной точки. / Control-point fix.
    ControlPointFix,
    /// Линейный массив. / Linear pattern.
    LinearPattern,
    /// Круговой массив. / Circular pattern.
    CircularPattern,
    /// Фиксация сущности. / Entity fix.
    Fix,
    /// Коллинеарность. / Collinearity.
    Collinear,
    /// Соосность 3D. / 3D coaxiality.
    Coaxial,
    /// Компланарность 3D. / 3D coplanarity.
    Coplanar,
    /// Сопряжение вставкой. / Insert mate.
    Insert,
    /// Вращательное сопряжение. / Revolute mate.
    Revolute,
    /// Поступательное сопряжение. / Slider mate.
    Slider,
    /// Сопряжение по ширине. / Width mate.
    WidthMate,
    /// Зубчатое зацепление. / Gear mate.
    Gear,
    /// Реечная передача. / Rack-and-pinion.
    RackPinion,
    /// Винтовая передача. / Screw mate.
    ScrewMate,
    /// Кулачковое сопряжение. / Cam mate.
    CamMate,
    /// Траекторное сопряжение. / Path mate.
    PathMate,
    /// Карданный шарнир. / Universal joint.
    UniversalJoint,
    /// Жёсткая блокировка. / Lock mate.
    Lock,
    /// Произвольное уравнение. / Free-form equation.
    Equation,
    /// Угол 3D. / 3D angle.
    Angle3,
    /// Концентричность 3D. / 3D concentricity.
    Concentric3,
    /// Симметрия 3D. / 3D symmetry.
    Symmetric3,
    /// Совпадение 3D. / 3D coincidence.
    Coincident3,
    /// Параллельность 3D. / 3D parallelism.
    Parallel3,
    /// Перпендикулярность 3D. / 3D perpendicularity.
    Perpendicular3,
    /// Касание 3D. / 3D tangency.
    Tangent3,
    /// Расстояние 3D. / 3D distance.
    Distance3,
    /// Неравенство-диапазон. / Inequality range.
    Inequality,
    /// Справочный размер. / Reference (driven) dimension.
    Reference,
    /// Мягкое пожелание. / A soft preference.
    Soft,
}

/// Признак аналитической разрешимости ограничения.
/// A marker of an analytically solvable constraint.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: an enumeration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AnalyticPattern {
    /// Точка по двум расстояниям. / A point from two distances.
    TwoDistances,
    /// Точка по расстоянию и углу. / A point from a distance and an angle.
    DistanceAngle,
    /// Точка на прямой на расстоянии. / A point on a line at a distance.
    PointOnLineDistance,
    /// Общие касательные двух окружностей. / Common tangents of two circles.
    TangentLines,
    /// Окружность Аполлония. / An Apollonius circle.
    Apollonius,
    /// Треугольник SSS/SAS/ASA/SSA. / Triangle SSS/SAS/ASA/SSA.
    Triangle,
    /// Сопряжение дугой. / A fillet.
    Fillet,
    /// ЛСК из трёх точек. / A frame from three points.
    FrameFromPoints,
    /// Совмещение осей. / Axis alignment.
    AxisAlign,
    /// Совмещение плоскостей. / Plane alignment.
    PlaneAlign,
    /// Жёсткое совмещение Кабша. / Kabsch rigid fit.
    RigidFit,
    /// Размещение тела. / Body placement.
    BodyPlacement,
}

/// Контракт ограничения: невязки, якобиан, DOF, вырождения, аналитичность.
/// The constraint contract: residuals, Jacobian, DOF, degeneracies, analyticity.
///
/// # Математика / Math
/// `MATH.md` §3–§6: устойчивые формы невязок, каждая масштабируется к единицам
/// длины; якобианы встроенных ограничений — ручные аналитические (MATH §11).
/// `MATH.md` §3–§6: robust residual forms, each scaled to length units; built-in
/// Jacobians are hand-written analytic (MATH §11).
///
/// # Ошибки / Errors
/// `residuals`/`jacobian` возвращают типизированную ошибку при некорректном входе.
/// `residuals`/`jacobian` return a typed error on invalid input.
pub trait Constraint: Send + Sync {
    /// Вид ограничения. / The constraint kind.
    fn kind(&self) -> ConstraintKind;
    /// Число сущностей-операндов. / The number of operand entities.
    fn arity(&self) -> usize;
    /// Сущности-операнды в порядке вызова. / The operand entities in call order.
    fn entities(&self) -> &[EntityId];
    /// Переменные, от которых фактически зависит ограничение.
    /// Variables the constraint actually depends on.
    ///
    /// # Математика / Math
    /// По умолчанию — все переменные сущностей-операндов; ограничения с
    /// селектором или частичной фиксацией переопределяют набор и не создают
    /// фиктивных связей в графе зависимостей.
    /// By default — all variables of the operand entities; constraints with a
    /// selector or partial fixing override the set and create no spurious edges
    /// in the dependency graph.
    fn dependency_vars(&self, layout: &ParamLayout) -> Vec<VarId> {
        let mut vars = Vec::new();
        for &e in self.entities() {
            let count = layout.range(e).len();
            for v in entity_vars(layout, e, count) {
                if !vars.contains(&v) {
                    vars.push(v);
                }
            }
        }
        vars
    }
    /// Число скалярных невязок. / The number of scalar residuals.
    fn residual_count(&self) -> usize;
    /// Заполняет `out` значениями невязок. / Fills `out` with residual values.
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()>;
    /// Заполняет `out` плотным блоком якобиана (построчно).
    /// Fills `out` with a dense Jacobian block (row-major).
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()>;
    /// Число снимаемых степеней свободы. / The number of removed DOF.
    fn dof_removed(&self) -> usize;
    /// Масштаб невязки для уравновешивания строк якобиана.
    /// The residual scale for balancing Jacobian rows.
    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }
    /// Детектор вырождения при данных параметрах.
    /// The degeneracy detector at the given parameters.
    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }
    /// Признак аналитической разрешимости. / The analytic solvability marker.
    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
    /// Является ли справочным (driven) ограничением.
    /// Whether this is a driven (reference) constraint.
    fn is_driven(&self) -> bool {
        false
    }
    /// Значение размера ограничения (длина/угол/радиус), если оно материализовано.
    /// The constraint's dimension value (length/angle/radius), when materialized.
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные единицы модели (мм или рад).
    /// Internal dimensionless model units (mm or rad).
    ///
    /// # Вырождения / Degeneracies
    /// Немасштабируемое или параметрическое ограничение → `None`.
    /// A non-dimensional or parametric constraint yields `None`.
    fn dimension(&self) -> Option<f64> {
        None
    }
    /// Целевые значения фиксации, если ограничение их хранит.
    /// The fix target values, when the constraint stores them.
    fn fix_targets(&self) -> &[f64] {
        &[]
    }
    /// Задаёт значение размера ограничения (материализует `Value::Const`).
    /// Sets the constraint's dimension value (materializes `Value::Const`).
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` для ограничения без изменяемого размерного значения.
    /// `InvalidModel` for a constraint without an editable dimension value.
    /// Привязывает размер ограничения к параметру-выражению.
    /// Binds the constraint dimension to an expression parameter.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` для ограничения без изменяемого размерного значения.
    /// `InvalidModel` for a constraint without an editable dimension value.
    fn bind_param(&mut self, _param: ogcs_core::ParamId) -> ogcs_core::Result<()> {
        Err(ogcs_core::Error::InvalidModel(
            "constraint has no parametric dimension",
        ))
    }
    fn set_dimension(&mut self, _value: f64) -> ogcs_core::Result<()> {
        Err(ogcs_core::Error::InvalidModel(
            "constraint value is not settable",
        ))
    }
}

/// Заполняет блок якобиана списком переменных и построчными значениями.
/// Fills a Jacobian block with a variable list and row-major values.
///
/// # Сложность / Complexity
/// O(числа элементов), без аллокаций при inline-ёмкости `SmallVec`.
/// O(element count), allocation-free within the `SmallVec` inline capacity.
pub(crate) fn fill_block(out: &mut JacobianBlock, vars: &[VarId], values: &[f64]) {
    out.row0 = 0;
    out.vars.clear();
    out.values.clear();
    out.vars.extend(vars.iter().copied());
    out.values.extend(values.iter().copied());
}

/// Собирает переменные одной сущности (локальные параметры 0..count).
/// Collects an entity's variables (local parameters 0..count).
///
/// # Сложность / Complexity
/// O(count), без аллокаций при inline-ёмкости `SmallVec`.
/// O(count), allocation-free within the `SmallVec` inline capacity.
pub(crate) fn entity_vars(layout: &ParamLayout, e: EntityId, count: usize) -> Vec<VarId> {
    (0..count).map(|i| layout.var_of(e, i)).collect()
}
