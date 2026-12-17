# ogcs-graph — графовые алгоритмы

Уровень 4.

## 1. Назначение

Обобщённые графовые алгоритмы. **Крейт ничего не знает о геометрии.**
Двудольный граф «уравнения ↔ переменные», паросочетания, компоненты связности,
сильные компоненты, точки сочленения, DM-разложение и блочно-треугольная форма.
Все обходы итеративные — без переполнения стека на больших моделях.

## 2. Граф зависимостей

```mermaid
flowchart TB
    graph1["ogcs-graph"] --> core["ogcs-core"]

    decompose["ogcs-decompose"] -.-> graph1
```

## 3. Структура

```
ogcs-graph/src/
├── lib.rs
├── bipartite.rs
├── constraint_graph.rs
├── hypergraph.rs
├── matching/
│   ├── hopcroft_karp.rs
│   ├── incremental.rs
│   └── max_flow.rs
├── components.rs
├── scc.rs
├── biconnected.rs
├── dulmage_mendelsohn.rs
├── btf.rs
└── traversal.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{BitSet, SmallVec, Result};

// ── bipartite.rs — «уравнения ↔ переменные» ───────────────────────────────
pub struct Bipartite { pub n_eq: usize, pub n_var: usize, pub adj: Vec<SmallVec<u32, 4>> }
impl Bipartite { pub fn add_edge(&mut self, eq: u32, var: u32);
                 pub fn from_edges(n_eq: usize, n_var: usize,
                                   edges: &[(u32, u32)]) -> Self; }

// ── constraint_graph.rs — «сущности ↔ ограничения», веса = DOF ────────────
pub struct ConstraintGraph { pub n: usize, pub edges: Vec<(u32, u32, u16)> }
impl ConstraintGraph { pub fn neighbors(&self, v: u32) -> impl Iterator<Item = (u32, u16)>; }

// ── hypergraph.rs — ограничения арности > 2 ───────────────────────────────
pub struct HyperEdge { pub nodes: SmallVec<u32, 8>, pub weight: u16 }
pub struct HyperGraph { pub edges: Vec<HyperEdge> }

// ── matching/hopcroft_karp.rs ─────────────────────────────────────────────
pub struct Matching { pub eq_to_var: Vec<i32>, pub var_to_eq: Vec<i32>, pub size: usize }
pub fn hopcroft_karp(g: &Bipartite) -> Matching;

// ── matching/incremental.rs — поддержание при малых изменениях ────────────
pub fn update_matching(g: &Bipartite, m: &mut Matching,
                       added: &[(u32, u32)], removed: &[(u32, u32)]) -> Result<()>;

// ── matching/max_flow.rs — Dinic для взвешенных DOF-распределений ─────────
pub struct FlowNetwork { /* ёмкости */ }
pub fn dinic(net: &mut FlowNetwork, s: u32, t: u32) -> i64;

// ── components.rs ─────────────────────────────────────────────────────────
pub struct UnionFind { parent: Vec<u32>, rank: Vec<u8> }
impl UnionFind { pub fn find(&mut self, x: u32) -> u32; pub fn union(&mut self, a: u32, b: u32); }
pub struct Components { pub labels: Vec<u32>, pub count: usize }
pub fn connected_components(g: &ConstraintGraph) -> Components;

// ── scc.rs — Тарьян, итеративный ──────────────────────────────────────────
pub struct Scc { pub labels: Vec<u32>, pub count: usize }
pub fn tarjan_iterative(g: &DiGraph) -> Scc;

// ── biconnected.rs ────────────────────────────────────────────────────────
pub fn articulation_points(g: &ConstraintGraph) -> Vec<u32>;
pub fn biconnected_blocks(g: &ConstraintGraph) -> Vec<Block>;

// ── dulmage_mendelsohn.rs ─────────────────────────────────────────────────
pub struct DmDecomposition { pub over_eq: Vec<u32>, pub well_eq: Vec<u32>, pub under_var: Vec<u32>,
                            pub coarse_eq: Vec<Vec<u32>>, pub coarse_var: Vec<Vec<u32>> }
pub fn dulmage_mendelsohn(g: &Bipartite, m: &Matching) -> DmDecomposition;

// ── btf.rs ────────────────────────────────────────────────────────────────
pub struct Block { pub eqs: Vec<u32>, pub vars: Vec<u32> }
impl Block { pub fn size(&self) -> usize; pub fn is_square(&self) -> bool; }
pub struct Btf { pub blocks: Vec<Block>, pub order: Vec<u32> }
pub fn block_triangular_form(g: &Bipartite, dm: &DmDecomposition) -> Btf;

// ── traversal.rs — итеративные BFS/DFS ────────────────────────────────────
pub fn bfs(g: &ConstraintGraph, start: u32, visit: impl FnMut(u32));
pub fn dfs_iterative(g: &ConstraintGraph, start: u32, visit: impl FnMut(u32));
```