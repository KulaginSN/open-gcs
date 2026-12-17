// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-branch (уровень 5)
// Файл   : src/lib.rs
// Назначение: точка входа крейта выбора ветви; только модули и реэкспорты.
// Purpose   : entry point of the branch-selection crate; modules and re-exports only.
//
// Математика: MATH.md §16 (выбор ветви), §8 (точные предикаты), §1 (допуски)
// Зависимости: только нижележащие уровни плюс ребро к `ogcs-numeric` по контракту
//              модуля (см. Cargo.toml и ARCHITECTURE.md §3).
// Dependencies: strictly lower levels plus the `ogcs-numeric` edge required by the
//              module contract (see Cargo.toml and ARCHITECTURE.md §3).

#![forbid(unsafe_code)]
#![doc = "Выбор ветви решения OGCS: подпись, близость, переворот, подсказки."]
#![doc = "OGCS branch selection: signature, proximity, flip, hints."]

mod chirality;
mod flip_detection;
mod hints;
mod orientation;
mod proximity;
mod signature;

pub use crate::chirality::{handedness, tetrahedron_sign};
pub use crate::flip_detection::{decide, detect_flip, Flip, FlipAction, FlipKind};
pub use crate::hints::{BranchHint, HintSet};
pub use crate::orientation::{keep_orientation, triangle_sign};
pub use crate::proximity::{choose_nearest, distance_to_prev};
pub use crate::signature::{compute_signature, signatures_differ, BranchSignature};
