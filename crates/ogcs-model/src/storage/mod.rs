// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/storage/mod.rs
// Назначение: объявления модулей хранилищ (SoA переменных, сущности, ограничения).
// Purpose   : storage module declarations (variable SoA, entities, constraints).
//
// Математика: MATH.md §19 (непрерывные массивы), §13 (индексы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

//! Хранилища модели: SoA переменных и арены с индексами.
//! Model stores: the variable SoA and indexed arenas.

/// Хранилище ограничений с индексом. / The constraint store with an index.
pub mod constraint_store;
/// Хранилище сущностей с индексами. / The entity store with indexes.
pub mod entity_store;
/// SoA-хранилище переменных. / The variable SoA store.
pub mod soa;
