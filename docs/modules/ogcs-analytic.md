# ogcs-analytic — решения в замкнутой форме

Уровень 5.

## 1. Назначение

Мгновенное и точное решение типовых подзадач без итераций: распространение известных
значений, пересечение окружностей, общие касательные, задача Аполлония, треугольники,
сопряжения дугой; в 3D — ЛСК из трёх точек, совмещение осей и плоскостей, Kabsch/Horn,
размещение тела по типовым сопряжениям. Сопоставление подзадачи с шаблоном
и перечисление **всех** ветвей для передачи в `ogcs-branch`.

## 2. Граф зависимостей

```mermaid
flowchart TB
    an["ogcs-analytic"] --> cons["ogcs-constraints"]
    cons --> geom["ogcs-geometry"] --> math["ogcs-math"] --> core["ogcs-core"]
    cons --> expr["ogcs-expr"] --> math
    dec["ogcs-decompose (Subsystem)"] -.-> an
    an --> dec

    solver["ogcs-solver"] -.-> an
    branch["ogcs-branch"] -.-> an
```

> `Subsystem` берётся из `ogcs-decompose` (уровень 4), поэтому ребро
> `analytic → decompose` присутствует в графе транзитивно через уровень 4.

## 3. Структура

```
ogcs-analytic/src/
├── lib.rs
├── propagation.rs
├── d2/
│   ├── point_two_distances.rs
│   ├── point_distance_angle.rs
│   ├── point_on_line_distance.rs
│   ├── line_tangent_circles.rs
│   ├── circle_tangent_three.rs
│   ├── triangle.rs
│   └── fillet.rs
├── d3/
│   ├── frame_from_points.rs
│   ├── axis_align.rs
│   ├── plane_align.rs
│   ├── rigid_fit.rs
│   └── body_placement.rs
├── matcher.rs
└── roots.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{EntityId, VarId, SmallVec, Result};
use ogcs_math::{Vec2, Vec3, Transform3};
use ogcs_geometry::{CurveEval, ParamLayout};
use ogcs_constraints::{AnalyticPattern, TangentSide, EvalCtx};
use ogcs_model::Model;
use ogcs_decompose::Subsystem;

// ── propagation.rs ────────────────────────────────────────────────────────
pub struct PropagateResult { pub assigned: Vec<VarId>, pub remaining: Vec<ConstraintId> }
pub fn propagate(sub: &Subsystem, x: &mut [f64], ctx: &EvalCtx) -> Result<PropagateResult>;

// ── d2/point_two_distances.rs — пересечение двух окружностей (2 ветви) ────
pub struct TwoDistanceInput { pub a: Vec2, pub ra: f64, pub b: Vec2, pub rb: f64 }
pub fn solve_two_distances(i: &TwoDistanceInput) -> SmallVec<Vec2, 2>;

// ── d2/{point_distance_angle,point_on_line_distance}.rs ───────────────────
pub fn solve_distance_angle(base: Vec2, dir: f64, dist: f64, angle: f64) -> SmallVec<Vec2, 2>;
pub fn solve_point_on_line_distance(a: Vec2, b: Vec2, p: Vec2, d: f64) -> SmallVec<Vec2, 2>;

// ── d2/line_tangent_circles.rs — общие касательные (до 4) ─────────────────
pub struct CircleData { pub c: Vec2, pub r: f64 }
pub struct TangentLine { pub p: Vec2, pub q: Vec2, pub side: TangentSide }
pub fn common_tangents(a: CircleData, b: CircleData) -> SmallVec<TangentLine, 4>;

// ── d2/circle_tangent_three.rs — задача Аполлония (до 8) ──────────────────
pub fn apollonius(a: CircleData, b: CircleData, c: CircleData) -> SmallVec<CircleData, 8>;

// ── d2/triangle.rs ────────────────────────────────────────────────────────
pub enum TriangleSpec { Sss(f64, f64, f64), Sas(f64, f64, f64), Asa(f64, f64, f64), Ssa(f64, f64, f64) }
pub struct TriangleSolution { pub pts: [Vec2; 3], pub mirrored: bool }
pub fn solve_triangle(spec: TriangleSpec) -> Result<SmallVec<TriangleSolution, 2>>;

// ── d2/fillet.rs — сопряжение дугой двух кривых ───────────────────────────
pub struct FilletHint { pub near: Vec2, pub side: TangentSide }
pub struct FilletSolution { pub center: Vec2, pub r: f64, pub t0: f64, pub t1: f64 }
pub fn fillet(a: &dyn CurveEval, b: &dyn CurveEval, pa: &[f64], pb: &[f64],
              r: f64, hint: FilletHint) -> Result<SmallVec<FilletSolution, 4>>;

// ── d3/frame_from_points.rs ───────────────────────────────────────────────
pub fn frame_from_three_points(o: Vec3, x: Vec3, xy: Vec3) -> Result<Transform3>;

// ── d3/{axis_align,plane_align}.rs ────────────────────────────────────────
pub struct AxisData { /* точка + направление */ }
pub struct PlaneData { /* точка + нормаль */ }
pub fn align_axes(a: AxisData, b: AxisData, flip: bool) -> Result<Transform3>;
pub fn align_planes(a: PlaneData, b: PlaneData) -> Result<SmallVec<Transform3, 2>>;

// ── d3/rigid_fit.rs — Kabsch/Horn ─────────────────────────────────────────
pub fn kabsch(from: &[Vec3], to: &[Vec3], w: &[f64]) -> Result<Transform3>;
pub fn horn_quaternion(from: &[Vec3], to: &[Vec3]) -> Result<Transform3>;

// ── d3/body_placement.rs ──────────────────────────────────────────────────
pub struct MateSpec { /* тип сопряжения + ссылки на оси/плоскости */ }
pub fn place_body(mates: &[MateSpec], current: &Transform3) -> Result<SmallVec<Transform3, 4>>;

// ── matcher.rs ────────────────────────────────────────────────────────────
pub struct AnalyticInvocation { pub pattern: AnalyticPattern, pub inputs: Vec<VarId>,
                               pub outputs: Vec<VarId>, pub params: Vec<f64> }
pub fn match_subsystem(sub: &Subsystem, m: &Model, l: &ParamLayout) -> Option<AnalyticInvocation>;

// ── roots.rs — все ветви для ogcs-branch ──────────────────────────────────
pub struct BranchSet { pub candidates: SmallVec<Vec<f64>, 8> }
pub fn enumerate_branches(inv: &AnalyticInvocation, x: &[f64]) -> Result<BranchSet>;
pub fn apply_branch(inv: &AnalyticInvocation, cand: &[f64], x: &mut [f64]);
```