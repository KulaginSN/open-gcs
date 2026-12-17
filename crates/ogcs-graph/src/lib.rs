// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей и реэкспорты контракта.
// Purpose   : crate root — module declarations and contract re-exports.
//
// Математика: MATH.md §13 (графы и структурный анализ)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

//! Обобщённые графовые алгоритмы: двудольный граф «уравнения ↔ переменные»,
//! паросочетания, компоненты, сильные компоненты, точки сочленения,
//! разложение Дюльмажа–Мендельсона и блочно-треугольная форма.
//! Generic graph algorithms: the equations↔variables bipartite graph, matchings,
//! components, strongly connected components, articulation points, the
//! Dulmage–Mendelsohn decomposition and the block triangular form.
//!
//! Крейт ничего не знает о геометрии. Все обходы итеративные — без переполнения
//! стека на больших моделях.
//! The crate knows nothing about geometry. All traversals are iterative — no
//! stack overflow on large models.
//!
//! # Математика / Math
//! `MATH.md` §13: паросочетание Хопкрофта–Карпа, структурный DOF, DM, BTF,
//! Тарьян, точки сочленения.
//! `MATH.md` §13: Hopcroft–Karp matching, structural DOF, DM, BTF, Tarjan,
//! articulation points.
//!
//! # Детерминизм / Determinism
//! Обход в порядке возрастания индексов, стабильные сортировки с полным ключом,
//! тай-брейки по наименьшему индексу.
//! Ascending-index traversal, stable sorts with a total key, ties broken by the
//! smallest index.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod biconnected;
mod bipartite;
mod btf;
mod components;
mod constraint_graph;
mod dulmage_mendelsohn;
mod hypergraph;
mod scc;
mod traversal;

/// Паросочетания и потоки. / Matchings and flows.
pub mod matching {
    /// Паросочетание Хопкрофта–Карпа. / Hopcroft–Karp matching.
    #[path = "hopcroft_karp.rs"]
    pub mod hopcroft_karp;
    /// Инкрементальное поддержание паросочетания.
    /// Incremental matching maintenance.
    #[path = "incremental.rs"]
    pub mod incremental;
    /// Максимальный поток (Диниц). / Maximum flow (Dinic).
    #[path = "max_flow.rs"]
    pub mod max_flow;
}

pub use biconnected::{articulation_points, biconnected_blocks, BiconnectedBlock};
pub use bipartite::Bipartite;
pub use btf::{block_triangular_form, Block, Btf};
pub use components::{connected_components, Components, UnionFind};
pub use constraint_graph::ConstraintGraph;
pub use dulmage_mendelsohn::{dulmage_mendelsohn, DmDecomposition};
pub use hypergraph::{HyperEdge, HyperGraph};
pub use matching::{
    hopcroft_karp::{hopcroft_karp, Matching},
    incremental::update_matching,
    max_flow::{dinic, FlowNetwork},
};
pub use scc::{tarjan_iterative, DiGraph, Scc};
pub use traversal::{bfs, dfs_iterative};
