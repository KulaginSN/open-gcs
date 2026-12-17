# ogcs-branch — выбор ветви решения

Уровень 5.

## 1. Назначение

У геометрических систем почти всегда несколько корней: две точки пересечения окружностей,
касание изнутри или снаружи, зеркальные конфигурации. Пользователь ждёт, что модель
останется «той же формы». Крейт строит подпись конфигурации, сохраняет знаки ориентаций
и хиральность, выбирает ближайший к предыдущему состоянию корень, обнаруживает
«переворот» после численного решения и учитывает явные подсказки пользователя.

## 2. Граф зависимостей

```mermaid
flowchart TB
    branch["ogcs-branch"] --> geom["ogcs-geometry"] --> math["ogcs-math"] --> core["ogcs-core"]
    branch --> an["ogcs-analytic"] --> cons["ogcs-constraints"]
    cons --> geom

    solver["ogcs-solver"] -.-> branch
```

## 3. Структура

```
ogcs-branch/src/
├── lib.rs
├── signature.rs
├── orientation.rs
├── chirality.rs
├── proximity.rs
├── flip_detection.rs
└── hints.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{BitSet, DetMap, EntityId, Ids, SmallVec};
use ogcs_math::{Vec2, Vec3, Transform3, Sign};
use ogcs_geometry::{Entity, ParamLayout};
use ogcs_constraints::TangentSide;
use ogcs_analytic::BranchSet;
use ogcs_numeric::RestartPolicy;

// ── signature.rs — «подпись» конфигурации ─────────────────────────────────
pub struct BranchSignature { pub bits: BitSet, pub degenerate: BitSet, pub hash: u64 }
// 2D-биты строятся по 2D-сущностям, 3D-биты — по 3D-сущностям с 3 позиционными
// параметрами; вырожденные ориентации (точный ноль) переворотом не считаются.
pub fn compute_signature<'a>(
    entities: impl IntoIterator<Item = (EntityId, &'a dyn Entity, &'a [f64])>,
    layout: &ParamLayout) -> BranchSignature;
pub fn signatures_differ(a: &BranchSignature, b: &BranchSignature) -> Vec<usize>;

// ── orientation.rs — знаки ориентаций через точные предикаты ──────────────
pub fn triangle_sign(a: Vec2, b: Vec2, c: Vec2) -> Sign;
pub fn keep_orientation(before: Sign, after: Sign) -> bool;

// ── chirality.rs — правая/левая конфигурация ──────────────────────────────
pub fn handedness(f: &Transform3) -> Sign;
pub fn tetrahedron_sign(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Sign;

// ── proximity.rs — ближайший к предыдущему состоянию корень ───────────────
pub fn distance_to_prev(cand: &[f64], prev: &[f64], w: &[f64]) -> f64;
pub fn choose_nearest(set: &BranchSet, prev: &[f64], w: &[f64]) -> usize;

// ── flip_detection.rs ─────────────────────────────────────────────────────
pub enum FlipKind { Orientation, TangentSide, Chirality, Mirror }
pub struct Flip { pub entities: Ids, pub kind: FlipKind }
pub fn detect_flip(before: &BranchSignature, after: &BranchSignature) -> Option<Flip>;
pub enum FlipAction { Accept, Retry(RestartPolicy), Rollback }
pub fn decide(f: &Flip, verify_branches: bool) -> FlipAction;

// ── hints.rs — явные подсказки пользователя/САПР ──────────────────────────
pub enum BranchHint { ArcCcw, ArcCw, TangentInside, TangentOutside, PreferNearest, Mirror(bool) }
pub struct HintSet { pub map: DetMap<EntityId, BranchHint> }
impl HintSet { pub fn get(&self, e: EntityId) -> Option<BranchHint>;
               pub fn set(&mut self, e: EntityId, h: BranchHint); }
```