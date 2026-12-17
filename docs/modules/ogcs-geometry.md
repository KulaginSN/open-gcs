# ogcs-geometry — геометрические сущности

Уровень 2. Feature-флаг `nurbs` для сплайновой геометрии.

## 1. Назначение

Описание всех сущностей 2D/3D, их параметризации (какие переменные, сколько DOF,
какие внутренние связи) и геометрических запросов: вычисление, ближайшая точка,
пересечения, ориентация, габариты.

Ключевые решения: точка на кривой хранит собственный параметр кривой как переменную
(невязка гладкая, без вложенного поиска на каждой итерации); жёсткое тело не имеет
собственных DOF — только frame; 2D-эскиз вкладывается в 3D через плоскость-frame.

## 2. Граф зависимостей

```mermaid
flowchart TB
    geom["ogcs-geometry"] --> math["ogcs-math"] --> core["ogcs-core"]

    constraints["ogcs-constraints"] -.-> geom
    branch["ogcs-branch"] -.-> geom
```

## 3. Структура

```
ogcs-geometry/src/
├── lib.rs
├── entity.rs
├── param_layout.rs
├── d2/
│   ├── point.rs ├── line.rs ├── circle.rs ├── arc.rs
│   ├── ellipse.rs ├── elliptic_arc.rs ├── conic.rs
│   ├── bezier.rs ├── bspline.rs ├── nurbs.rs └── offset.rs
├── d3/
│   ├── point.rs ├── direction.rs ├── line.rs ├── plane.rs
│   ├── circle.rs / arc.rs / ellipse.rs ├── curve.rs
│   ├── sphere.rs / cylinder.rs / cone.rs / torus.rs
│   ├── surface.rs ├── frame.rs └── body.rs
├── workplane.rs
├── derived.rs
├── queries/
│   ├── eval.rs ├── closest.rs ├── intersect.rs └── orientation.rs
├── normalize.rs
└── bbox.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{EntityId, SketchId, VarId, ParamId, BodyId, Result, SmallVec};
use ogcs_math::{Vec2, Vec3, Mat3, Transform2, Transform3, Sign};

// ── entity.rs — общий контракт сущности ───────────────────────────────────
pub trait Entity: Send + Sync {
    fn kind(&self) -> EntityKind;
    fn param_count(&self) -> usize;
    fn dof(&self) -> usize;
    fn internal_residuals(&self, p: &[f64], r: &mut [f64]) -> usize;
    fn normalize(&self, p: &mut [f64]);
    fn bbox(&self, p: &[f64]) -> BBox;
    fn as_any(&self) -> &dyn Any;
}

// ── param_layout.rs — раскладка параметров в глобальном векторе x ─────────
pub struct ParamLayout { offsets: Vec<u32>, counts: Vec<u16>, total: usize }
impl ParamLayout {
    pub fn build<'a>(entities: impl Iterator<Item = (EntityId, &'a dyn Entity)>) -> Self;
    pub fn range(&self, e: EntityId) -> Range<usize>;
    pub fn var_of(&self, e: EntityId, local: usize) -> VarId;
    pub fn total_vars(&self) -> usize;
}

// ── d2/point.rs — 2 параметра, 2 DOF ──────────────────────────────────────
pub struct Point2;
impl Point2 { pub const X: usize = 0; pub const Y: usize = 1;
              pub fn get(p: &[f64]) -> Vec2; pub fn set(p: &mut [f64], v: Vec2); }

// ── d2/line.rs — прямая/луч/отрезок через две точки ───────────────────────
pub enum LineKind { Infinite, Ray, Segment }
pub struct Line2 { pub kind: LineKind }
impl Line2 { pub fn dir(p: &[f64]) -> Vec2; pub fn eval(p: &[f64], t: f64) -> Vec2; }

// ── d2/circle.rs — cx, cy, r → 3 DOF ──────────────────────────────────────
pub struct Circle2;
impl Circle2 { pub fn center(p: &[f64]) -> Vec2; pub fn radius(p: &[f64]) -> f64;
               pub fn eval(p: &[f64], t: f64) -> Vec2; }

// ── d2/arc.rs — внутреннее условие равенства радиусов ────────────────────
pub struct Arc2;
impl Arc2 { pub fn sweep(p: &[f64]) -> f64; pub fn is_ccw(p: &[f64]) -> bool; }

// ── d2/{ellipse,elliptic_arc,conic,bezier,bspline,nurbs,offset}.rs ────────
pub struct Ellipse2;                                  // cx, cy, a, b, θ
pub struct EllipticArc2;
pub struct Conic2 { pub kind: ConicKind }             // Parabola | Hyperbola
pub struct Bezier2 { pub degree: u8, pub ctrl: Vec<EntityId> }
pub struct BSpline2 { pub degree: u8, pub ctrl: Vec<EntityId>, pub knots: Vec<f64> }
pub struct Nurbs2 { pub base: BSpline2, pub weights: Vec<ParamId> }
pub struct Offset2 { pub base: EntityId, pub dist: ParamId }

// ── d3/{point,direction,line,plane}.rs ────────────────────────────────────
pub struct Point3;                                    // 3 DOF
pub struct Direction3;                                // 2 DOF
pub struct Axis3 { pub origin: EntityId, pub dir: EntityId }
pub struct Plane3 { pub origin: EntityId, pub normal: EntityId }

// ── d3/{circle,arc,ellipse,curve,sphere,cylinder,cone,torus,surface}.rs ───
pub struct Circle3 { pub plane: EntityId, pub radius: ParamId }
pub struct Curve3 { pub kind: Curve3Kind }
pub struct Sphere { pub center: EntityId, pub radius: ParamId }
pub struct Cylinder { pub axis: EntityId, pub radius: ParamId }
pub struct Cone { pub axis: EntityId, pub half_angle: ParamId }
pub struct Torus { pub frame: EntityId, pub major: ParamId, pub minor: ParamId }
pub struct NurbsSurface { pub nu: u8, pub nv: u8, pub ctrl: Vec<EntityId> }

// ── d3/frame.rs — ЛСК, 6 DOF: t(3) + so3(3) ───────────────────────────────
pub struct Frame3;
impl Frame3 { pub fn get(p: &[f64]) -> Transform3;
              pub fn apply_tangent_delta(p: &mut [f64], dxi: &[f64; 6]); }

// ── d3/body.rs — frame + привязанная геометрия, своих DOF нет ─────────────
pub struct Body { pub frame: EntityId, pub attached: Vec<EntityId> }
impl Body { pub fn world_point(&self, local: Vec3, p: &[f64]) -> Vec3; }

// ── workplane.rs — 2D-эскиз, вложенный в 3D ───────────────────────────────
pub struct WorkPlane { pub frame: EntityId, pub sketch: SketchId }
impl WorkPlane { pub fn to_3d(&self, p2: Vec2, frame_p: &[f64]) -> Vec3;
                 pub fn to_2d(&self, p3: Vec3, frame_p: &[f64]) -> Vec2; }

// ── derived.rs ────────────────────────────────────────────────────────────
pub enum Derived {
    MidPoint { a: EntityId, b: EntityId },
    PointOnCurve { curve: EntityId, t: VarId },       // t — переменная решателя
    Projection { point: EntityId, onto: EntityId },
}

// ── queries/eval.rs ───────────────────────────────────────────────────────
pub trait CurveEval {
    fn point(&self, p: &[f64], t: f64) -> Vec2;
    fn tangent(&self, p: &[f64], t: f64) -> Vec2;
    fn normal(&self, p: &[f64], t: f64) -> Vec2;
    fn curvature(&self, p: &[f64], t: f64) -> f64;
    fn domain(&self, p: &[f64]) -> (f64, f64);
}
pub trait SurfaceEval {
    fn point(&self, p: &[f64], u: f64, v: f64) -> Vec3;
    fn normal(&self, p: &[f64], u: f64, v: f64) -> Vec3;
    fn partials(&self, p: &[f64], u: f64, v: f64) -> (Vec3, Vec3);
}

// ── queries/closest.rs — устойчивый Ньютон + подразбиение ─────────────────
pub struct ClosestResult { pub t: f64, pub point: Vec2, pub dist: f64, pub converged: bool }
pub fn closest_on_curve(c: &dyn CurveEval, p: &[f64], q: Vec2, seed: f64) -> ClosestResult;
pub fn closest_on_surface(s: &dyn SurfaceEval, p: &[f64], q: Vec3, seed: (f64, f64)) -> (f64, f64);

// ── queries/intersect.rs — все ветви пересечений ──────────────────────────
pub fn circle_circle(a: &[f64], b: &[f64]) -> SmallVec<Vec2, 2>;
pub fn line_circle(l: &[f64], c: &[f64]) -> SmallVec<Vec2, 2>;
pub fn curve_curve(a: &dyn CurveEval, b: &dyn CurveEval, pa: &[f64], pb: &[f64])
    -> SmallVec<Intersection, 8>;

// ── queries/orientation.rs ────────────────────────────────────────────────
pub fn side_of_line(p: Vec2, a: Vec2, b: Vec2) -> Sign;
pub fn winding(pts: &[Vec2]) -> Sign;

// ── normalize.rs — ренормализация после шагов решателя ────────────────────
pub fn renormalize_all<'a>(entities: impl Iterator<Item = (&'a dyn Entity, &'a mut [f64])>);

// ── bbox.rs — габариты → характерный масштаб модели ───────────────────────
pub struct BBox { pub min: Vec3, pub max: Vec3 }
impl BBox { pub fn union(&mut self, o: &BBox); pub fn diagonal(&self) -> f64; }
pub fn model_scale(bboxes: &[BBox]) -> f64;
```