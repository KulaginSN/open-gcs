# ogcs-constraints — каталог ограничений

Уровень 3.

## 1. Назначение

Математическое определение каждого ограничения: невязки, якобиан, число снимаемых
степеней свободы, условия вырождения, признак аналитической разрешимости.
Каталог 2D и 3D ограничений, сопряжения сборок, механические связи, неравенства,
произвольные уравнения, справочные и мягкие размеры, реестр плагинов.

Правила формулировки невязок (`formulation.rs`):
* расстояние — `|p−q| − d`, а не `|p−q|² − d²`;
* параллельность в 2D — одна невязка (векторное произведение нормированных направлений);
* угол — через `atan2`, не через `arccos`;
* касание — знаковое расстояние, а не модуль (сохраняется ветвь);
* каждая невязка масштабируется к единицам длины модели.

## 2. Граф зависимостей

```mermaid
flowchart TB
    cons["ogcs-constraints"] --> geom["ogcs-geometry"]
    cons --> ad["ogcs-autodiff"]
    cons --> expr["ogcs-expr"]
    geom --> math["ogcs-math"] --> core["ogcs-core"]
    ad --> sparse["ogcs-sparse"] --> math
    expr --> math

    model["ogcs-model"] -.-> cons
    analytic["ogcs-analytic"] -.-> cons
    numeric["ogcs-numeric"] -.-> cons
```

## 3. Структура

```
ogcs-constraints/src/
├── lib.rs
├── constraint.rs
├── formulation.rs
├── registry.rs
├── d2/
│   ├── coincident.rs ├── orientation.rs ├── tangent.rs ├── concentric.rs
│   ├── equal.rs ├── symmetric.rs ├── midpoint.rs ├── distance.rs
│   ├── angle.rs ├── radius.rs ├── length.rs ├── spline.rs
│   ├── pattern.rs └── fix.rs
├── d3/
│   ├── coincident.rs ├── coaxial.rs ├── coplanar.rs
│   ├── parallel.rs / perpendicular.rs ├── tangent.rs
│   ├── distance.rs / angle.rs ├── concentric.rs ├── symmetric.rs
│   ├── mates.rs ├── mechanical.rs └── lock.rs
├── inequality.rs
├── equation.rs
├── reference.rs
├── soft.rs
└── degeneracy.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{EntityId, ConstraintId, ParamId, BodyId, VarId, Tolerances, Result, SmallVec};
use ogcs_math::{Vec2, Vec3};
use ogcs_geometry::ParamLayout;
use ogcs_autodiff::JacobianBlock;
use ogcs_expr::Program;

// ── constraint.rs — контракт ограничения и признак аналитичности ──────────
pub struct EvalCtx<'a> { pub x: &'a [f64], pub layout: &'a ParamLayout,
                        pub tol: &'a Tolerances, pub scale: f64 }
pub enum AnalyticPattern { TwoDistances, DistanceAngle, PointOnLineDistance,
                          TangentLines, Apollonius, Triangle, Fillet,
                          FrameFromPoints, AxisAlign, PlaneAlign, RigidFit, BodyPlacement }
pub trait Constraint: Send + Sync {
    fn kind(&self) -> ConstraintKind;
    fn arity(&self) -> usize;
    fn entities(&self) -> &[EntityId];
    fn residual_count(&self) -> usize;
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()>;
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()>;
    fn dof_removed(&self) -> usize;
    fn scale(&self, ctx: &EvalCtx) -> f64;
    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy>;
    fn analytic_hint(&self) -> Option<AnalyticPattern>;
    fn is_driven(&self) -> bool { false }
}

// ── formulation.rs — правила устойчивых невязок ───────────────────────────
pub fn distance_residual(p: Vec2, q: Vec2, d: f64) -> f64;      // |p−q| − d
pub fn parallel_2d(u: Vec2, v: Vec2) -> f64;                    // 1 уравнение
pub fn perpendicular_2d(u: Vec2, v: Vec2) -> f64;
pub fn angle_residual(u: Vec2, v: Vec2, target: f64) -> f64;    // wrap(atan2(cross,dot) − target)
pub fn signed_tangent_gap(pa: &[f64], pb: &[f64], side: TangentSide) -> f64;
pub fn scale_residual(r: f64, kind: ResidualKind, scale: f64) -> f64;

// ── registry.rs — реестр типов и плагины пользователя ─────────────────────
pub trait ConstraintFactory { fn kind(&self) -> ConstraintKind;
                              fn create(&self, args: &ConstraintArgs) -> Result<Box<dyn Constraint>>; }
pub struct Registry { factories: DetMap<ConstraintKind, Box<dyn ConstraintFactory>> }
impl Registry { pub fn builtin() -> Self;
                pub fn register(&mut self, f: Box<dyn ConstraintFactory>);
                pub fn create(&self, kind: ConstraintKind, a: &ConstraintArgs)
                    -> Result<Box<dyn Constraint>>; }

// ── d2/coincident.rs ──────────────────────────────────────────────────────
pub struct Coincident2 { pub a: EntityId, pub b: EntityId }         // 2 невязки
pub struct PointOnCurve2 { pub point: EntityId, pub curve: EntityId } // 1 невязка, t — переменная

// ── d2/orientation.rs ─────────────────────────────────────────────────────
pub struct Horizontal2 { pub line: EntityId }        // 1
pub struct Vertical2   { pub line: EntityId }        // 1
pub struct Parallel2   { pub a: EntityId, pub b: EntityId } // 1, не 2
pub struct Perpendicular2 { pub a: EntityId, pub b: EntityId }
pub struct Collinear2  { pub point: EntityId, pub line: EntityId }

// ── d2/tangent.rs ─────────────────────────────────────────────────────────
pub enum TangentSide { Internal, External, Auto }
pub struct Tangent2 { pub a: EntityId, pub b: EntityId, pub side: TangentSide }

// ── d2/{concentric,equal,symmetric,midpoint}.rs ───────────────────────────
pub struct Concentric2 { pub a: EntityId, pub b: EntityId }
pub struct EqualLength { pub a: EntityId, pub b: EntityId }
pub struct EqualRadius { pub a: EntityId, pub b: EntityId }
pub struct EqualCurvature { pub a: EntityId, pub b: EntityId }
pub struct Symmetric2 { pub a: EntityId, pub b: EntityId, pub axis: EntityId }
pub struct Midpoint2 { pub m: EntityId, pub a: EntityId, pub b: EntityId }

// ── d2/{distance,angle,radius,length}.rs ──────────────────────────────────
pub enum Value { Const(f64), Param(ParamId) }
pub struct Distance2 { pub a: EntityId, pub b: EntityId, pub value: Value }
pub struct Angle2 { pub a: EntityId, pub b: EntityId, pub value: Value, pub oriented: bool }
pub struct Radius { pub circle: EntityId, pub value: Value }
pub struct Diameter { pub circle: EntityId, pub value: Value }
pub struct ArcLength { pub arc: EntityId, pub value: Value }
pub struct CurveLength { pub curve: EntityId, pub value: Value }

// ── d2/spline.rs ──────────────────────────────────────────────────────────
pub enum Continuity { G0, G1, G2 }
pub struct SplineJoin { pub a: EntityId, pub b: EntityId, pub order: Continuity }
pub struct ControlPointFix { pub spline: EntityId, pub index: u16 }

// ── d2/pattern.rs ─────────────────────────────────────────────────────────
pub struct LinearPattern { pub base: EntityId, pub count: u16, pub step: Value, pub dir: EntityId }
pub struct CircularPattern { pub base: EntityId, pub center: EntityId, pub count: u16, pub angle: Value }

// ── d2/fix.rs ─────────────────────────────────────────────────────────────
pub enum FixMode { Full, PositionOnly, AngleOnly }
pub struct Fix2 { pub entity: EntityId, pub mode: FixMode }

// ── d3/{coincident,coaxial,coplanar,parallel,perpendicular}.rs ────────────
pub struct Coincident3 { pub a: EntityId, pub b: EntityId }   // 3
pub struct Coaxial { pub a: EntityId, pub b: EntityId }       // 4
pub struct Coplanar { pub a: EntityId, pub b: EntityId }      // 1
pub struct Parallel3 { pub a: EntityId, pub b: EntityId }     // 2
pub struct Perpendicular3 { pub a: EntityId, pub b: EntityId }// 1

// ── d3/{tangent,distance,angle,concentric,symmetric}.rs ───────────────────
pub struct Tangent3 { pub a: EntityId, pub b: EntityId, pub side: TangentSide }
pub struct Distance3 { pub a: EntityId, pub b: EntityId, pub value: Value }
pub struct Angle3 { pub a: EntityId, pub b: EntityId, pub value: Value }
pub struct Concentric3 { pub a: EntityId, pub b: EntityId }
pub struct Symmetric3 { pub a: EntityId, pub b: EntityId, pub plane: EntityId }

// ── d3/mates.rs — составные сопряжения ────────────────────────────────────
pub struct InsertMate { pub axis_a: EntityId, pub axis_b: EntityId, pub flip: bool }
pub struct RevoluteMate { pub axis_a: EntityId, pub axis_b: EntityId }  // 1 DOF
pub struct SliderMate { pub axis: EntityId, pub plane: EntityId }
pub struct WidthMate { pub a: EntityId, pub b: EntityId, pub width: Value }

// ── d3/mechanical.rs ──────────────────────────────────────────────────────
pub struct GearMate { pub a: BodyId, pub b: BodyId, pub ratio: f64 }
pub struct RackPinion { pub rack: BodyId, pub pinion: BodyId, pub pitch_radius: f64 }
pub struct ScrewMate { pub axis: EntityId, pub lead: f64 }
pub struct CamMate { pub cam: EntityId, pub follower: EntityId }
pub struct PathMate { pub point: EntityId, pub curve: EntityId }
pub struct UniversalJoint { pub a: BodyId, pub b: BodyId }

// ── d3/lock.rs ────────────────────────────────────────────────────────────
pub struct LockMate { pub a: BodyId, pub b: BodyId }            // 6 невязок

// ── inequality.rs — ограничения-диапазоны ─────────────────────────────────
pub enum Bound { Ge(f64), Le(f64), Between(f64, f64) }
pub trait Inequality: Constraint {
    fn violation(&self, ctx: &EvalCtx) -> f64;      // >0 если нарушено
    fn is_active(&self, ctx: &EvalCtx) -> bool;
}
pub struct LimitDistance { pub a: EntityId, pub b: EntityId, pub bound: Bound }
pub struct LimitAngle { pub a: EntityId, pub b: EntityId, pub bound: Bound }

// ── equation.rs — произвольное уравнение через ogcs-expr ──────────────────
pub struct EquationConstraint { pub program: Program, pub vars: Vec<VarId> }
impl Constraint for EquationConstraint { /* якобиан через autodiff::tape */ }

// ── reference.rs — справочные (driven) размеры ────────────────────────────
pub struct DrivenDimension { pub inner: Box<dyn Constraint>, pub measured: f64 }
impl Constraint for DrivenDimension { fn is_driven(&self) -> bool { true }
                                      fn dof_removed(&self) -> usize { 0 } }

// ── soft.rs ───────────────────────────────────────────────────────────────
pub struct Soft { pub inner: Box<dyn Constraint>, pub weight: f64, pub priority: u8 }

// ── degeneracy.rs ─────────────────────────────────────────────────────────
pub enum Degeneracy {
    ZeroLength { e: EntityId }, ZeroRadius { e: EntityId },
    CoincidentAxes { a: EntityId, b: EntityId },
    CollapsedTriangle { pts: [EntityId; 3] },
    NearSingular { cond: f64 },
}
pub fn detect(c: &dyn Constraint, ctx: &EvalCtx) -> Option<Degeneracy>;
```