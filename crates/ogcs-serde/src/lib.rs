// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/lib.rs
// Назначение: объявления модулей и реэкспорты публичного контракта сериализации.
// Purpose   : module declarations and re-exports of the serialization public contract.
//
// Математика: MATH.md — (форматы данных; численных формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Сериализация OGCS: читаемый JSON, компактный бинарный формат, схема, версии,
//! миграции и ввод-вывод журналов операций.
//! OGCS serialization: readable JSON, compact binary format, schema, versions,
//! migrations and operation journal I/O.
//!
//! Единый конвейер: `Model → serde_json::Value → Document → миграция → Model`.
//! Бинарный формат — тегированное дерево с варинтами и порядком ключей по возрастанию,
//! обрамлённое заголовком (магия, версия, длина, контрольная сумма CRC-32).
//! A single pipeline: `Model → serde_json::Value → Document → migration → Model`.
//! The binary format is a tagged tree with varints and ascending key order, wrapped
//! in a frame header (magic, version, length, CRC-32 checksum).
//!
//! Инварианты: детерминизм (сортировка ключей, отсутствие HashMap), итеративные
//! обходы дерева без рекурсии, типизированные ошибки вместо паник, ограничения
//! на глубину, число узлов и размер полезного груза.
//! Invariants: determinism (sorted keys, no HashMap), iterative tree traversals without
//! recursion, typed errors instead of panics, limits on depth, node count and payload size.
//!
//! Допущения: `Model`/`Journal` реализуют `Serialize`/`Deserialize` в `ogcs-model`
//! под его feature `serde` (DECISIONS.md §2); `Read`/`Write` — `std::io`.
//! Assumptions: `Model`/`Journal` implement `Serialize`/`Deserialize` in `ogcs-model`
//! under its `serde` feature (DECISIONS.md §2); `Read`/`Write` are `std::io`.
//!
//! # Математика / Math
//! `MATH.md` — численных формул нет; крейт сохраняет биты `f64` в бинарном формате.
//! `MATH.md` — no numerical formulas; the crate preserves `f64` bits in the binary format.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod binary;
mod dto;
mod journal_io;
mod json;
mod migration;
mod schema;
mod versioning;

pub use binary::{from_binary, to_binary};
pub use journal_io::{read_journal, write_journal};
pub use json::{from_json, to_json};
pub use migration::{migrate, Document};
pub use schema::{schema, Schema};
pub use versioning::{read_version, SCHEMA_VERSION};
