// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/lib.rs
// Назначение: точка входа крейта декомпозиции; только объявления модулей и реэкспорты.
// Purpose   : entry point of the decomposition crate; module declarations and re-exports only.
//
// Математика: MATH.md §13 (графы), §14 (жёсткость и декомпозиция), §15 (аналитика)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Примечание: в дереве модуля нет `rigid/mod.rs`, поэтому файлы каталога `rigid/`
// подключаются атрибутами `#[path]` прямо отсюда — лишних файлов не создаётся.
// Note: the module tree has no `rigid/mod.rs`, so files of the `rigid/` directory are
// attached via `#[path]` attributes right here — no extra files are created.

#![forbid(unsafe_code)]
#![doc = "Геометрическая декомпозиция OGCS: DM/BTF, жёсткие кластеры, шаблоны, кэш."]
#![doc = "OGCS geometric decomposition: DM/BTF, rigid clusters, patterns, cache."]

mod bodies;
mod cache;
#[path = "rigid/cluster.rs"]
mod cluster;
#[path = "rigid/frontier.rs"]
mod frontier;
#[path = "rigid/merge_rules.rs"]
mod merge_rules;
#[path = "rigid/owen.rs"]
mod owen;
#[path = "rigid/patterns.rs"]
mod patterns;
#[path = "rigid/pebble_game.rs"]
mod pebble_game;
mod structural;
mod subsystem;
mod symmetry;
mod workplane;

pub use crate::bodies::{body_graph, BodyGraph};
pub use crate::cache::DecompositionCache;
pub use crate::cluster::{ClusterForest, RigidCluster};
pub use crate::frontier::{frontier_vertex, ConstructionStep};
pub use crate::merge_rules::try_merge;
pub use crate::owen::{owen_decompose, OwenNode};
pub use crate::patterns::match_pattern;
pub use crate::pebble_game::{
    body_bar_3d, body_hinge_3d, PebbleGame, PebbleResult, RigidityReport,
};
pub use crate::structural::{structural_decompose, Decomposition};
pub use crate::subsystem::{Subsystem, SubsystemKind};
pub use crate::symmetry::{reduce_patterns, ReductionMap};
pub use crate::workplane::split_workplanes;
