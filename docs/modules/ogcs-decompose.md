# ogcs-decompose — геометрическая декомпозиция

Уровень 4.

## 1. Назначение

Разбиение задачи на минимальные подзадачи с учётом геометрии — здесь достигается
основная скорость решателя. Структурная декомпозиция (DM + BTF), жёсткие кластеры
(pebble game, правила слияния, Оуэн, Frontier Vertex), распознавание аналитических
шаблонов, отделение рабочих плоскостей и тел, учёт симметрий, кэш декомпозиции.

Порядок работы: компоненты связности → DM-разложение (переопределённая часть отдельно
от недоопределённой) → BTF хорошо определённой части → поиск жёстких кластеров
и аналитически разрешимых шаблонов внутри блоков.

## 2. Граф зависимостей

```mermaid
flowchart TB
    dec["ogcs-decompose"] --> graph1["ogcs-graph"] --> core["ogcs-core"]
    dec --> model["ogcs-model"] --> cons["ogcs-constraints"]
    cons --> geom["ogcs-geometry"] --> math["ogcs-math"] --> core

    analysis["ogcs-analysis"] -.-> dec
```

## 3. Структура

```
ogcs-decompose/src/
├── lib.rs
├── structural.rs
├── rigid/
│   ├── cluster.rs
│   ├── pebble_game.rs
│   ├── merge_rules.rs
│   ├── owen.rs
│   ├── frontier.rs
│   └── patterns.rs
├── workplane.rs
├── bodies.rs
├── subsystem.rs
├── symmetry.rs
└── cache.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{BitSet, DetMap, EntityId, ConstraintId, VarId, BodyId, Ids, Result};
use ogcs_math::{Transform2, Transform3};
use ogcs_geometry::ParamLayout;
use ogcs_constraints::{AnalyticPattern, Constraint};
use ogcs_model::{Model, Assembly, ChangeSet};
use ogcs_graph::ConstraintGraph;

// ── structural.rs — структурная декомпозиция через DM + BTF ───────────────
pub struct Decomposition { pub subsystems: Vec<Subsystem>, pub order: Vec<u32>,
                          pub over: Vec<ConstraintId>, pub under: Vec<VarId> }
pub fn structural_decompose(m: &Model, l: &ParamLayout) -> Result<Decomposition>;

// ── rigid/cluster.rs ──────────────────────────────────────────────────────
pub struct RigidCluster { pub entities: Ids, pub internal_dof: u8, pub placement: Option<Transform3> }
pub struct ClusterForest { /* union-find по кластерам */ }
impl ClusterForest { pub fn find(&mut self, e: EntityId) -> u32;
                     pub fn merge(&mut self, a: u32, b: u32) -> u32;
                     pub fn clusters(&self) -> &[RigidCluster]; }

// ── rigid/pebble_game.rs — 2D Laman и 3D body-bar/body-hinge, O(n²) ───────
pub enum PebbleResult { Accepted, Redundant, Rejected }
pub struct RigidityReport { /* жёсткость, избыточные рёбра, остаточные DOF */ }
pub struct PebbleGame { pebbles: Vec<u8>, /* граф ориентаций */ }
impl PebbleGame {
    pub fn new_2d(n: usize) -> Self;                 // (2,3)-игра
    pub fn add_edge(&mut self, a: u32, b: u32) -> PebbleResult;
    pub fn is_rigid(&self, set: &BitSet) -> bool;
    pub fn free_pebbles(&self) -> usize;
}
pub fn body_bar_3d(n_bodies: usize, bars: &[(u32, u32, u8)]) -> RigidityReport; // Tay–Whiteley
pub fn body_hinge_3d(n_bodies: usize, hinges: &[(u32, u32)]) -> RigidityReport;

// ── rigid/merge_rules.rs ──────────────────────────────────────────────────
pub fn try_merge(a: &RigidCluster, b: &RigidCluster, shared: &[EntityId]) -> Option<RigidCluster>;

// ── rigid/owen.rs — нисходящая декомпозиция Оуэна (2D) ────────────────────
pub enum OwenNode { Triangle(Box<OwenNode>, Box<OwenNode>, Box<OwenNode>),
                    Cluster(Vec<OwenNode>), Leaf(EntityId) }
pub fn owen_decompose(g: &ConstraintGraph) -> Result<OwenNode>;

// ── rigid/frontier.rs — восходящий метод Хоффмана ─────────────────────────
pub struct ConstructionStep { pub pattern: AnalyticPattern, pub inputs: Ids, pub outputs: Ids }
pub fn frontier_vertex(g: &ConstraintGraph) -> Result<Vec<ConstructionStep>>;

// ── rigid/patterns.rs — распознавание разрешимых шаблонов ─────────────────
pub fn match_pattern(sub: &Subsystem, m: &Model) -> Option<AnalyticPattern>;

// ── workplane.rs — внутреннее решение в 2D, связь с 3D через плоскость ─────
pub fn split_workplanes(m: &Model) -> (Vec<Subsystem>, Vec<Subsystem>);

// ── bodies.rs — тела как узлы с 6 DOF, сопряжения как рёбра ───────────────
pub struct BodyGraph { pub nodes: Vec<BodyId>, pub edges: Vec<(BodyId, BodyId, ConstraintId)> }
pub fn body_graph(a: &Assembly) -> BodyGraph;

// ── subsystem.rs ──────────────────────────────────────────────────────────
pub enum SubsystemKind { Sketch2D, BodyBar3D, Rigid, Analytic(AnalyticPattern), Numeric, Expression }
pub struct Subsystem { pub id: u32, pub kind: SubsystemKind,
                      pub vars: Vec<VarId>, pub eqs: Vec<ConstraintId>,
                      pub inputs: Vec<VarId>, pub outputs: Vec<VarId> }
impl Subsystem { pub fn n_vars(&self) -> usize; pub fn n_eqs(&self) -> usize;
                 pub fn is_square(&self) -> bool; }

// ── symmetry.rs ───────────────────────────────────────────────────────────
pub struct ReductionMap { pub representative: DetMap<EntityId, EntityId>,
                         pub transform: DetMap<EntityId, Transform2> }
pub fn reduce_patterns(sub: &mut Subsystem, p: &[&dyn Constraint]) -> ReductionMap;

// ── cache.rs — локальное обновление по change_set ─────────────────────────
pub struct DecompositionCache { by_component: DetMap<u64, Arc<Decomposition>> }
impl DecompositionCache {
    pub fn update(&mut self, cs: &ChangeSet, m: &Model, l: &ParamLayout) -> Result<Arc<Decomposition>>;
    pub fn invalidate_component(&mut self, hash: u64);
}
```