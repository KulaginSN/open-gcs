// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-testkit (уровень 8)
// Файл   : src/lib.rs
// Назначение: точка входа тестовой инфраструктуры; только модули и реэкспорты.
// Purpose   : entry point of the test infrastructure; modules and re-exports only.
//
// Математика: MATH.md §1, §4, §8, §9, §11, §15, §20 (по модулям)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! # OGCS testkit
//!
//! Общая база тестов: генераторы корректных моделей, типовые фикстуры,
//! независимый оракул невязок в повышенной точности, метаморфные преобразования,
//! сравнение с эталонами и проверки с допусками.
//!
//! Shared test base: generators of valid models, canonical fixtures, an
//! independent high-precision residual oracle, metamorphic transforms, golden
//! comparison and tolerance-aware assertions.
//!
//! ## Отклонения / Deviations
//!
//! 1. Функции `assert_*` и `assert_matches_golden` по контракту возвращают `()`
//!    и обязаны сигнализировать провал теста; они делают это макросом `assert!`.
//!    Это единственное место паник в крейте; крейт тестовый (уровень 8) и не
//!    линкуется в продуктивный код.
//!    The `assert_*` functions and `assert_matches_golden` return `()` by
//!    contract and must signal test failure; they do so via `assert!`. These are
//!    the only panic sites in the crate; the crate is test-only (level 8) and is
//!    never linked into production code.
//! 2. `proptest` — обычная зависимость (публичный `Strategy` в контракте).
//!    `proptest` is a normal dependency (public `Strategy` in the contract).
//! 3. Предполагаемый API нижних уровней сведён в один блок в `fixtures.rs`.
//!    The assumed lower-level API surface is consolidated in `fixtures.rs`.
//! 4. Независимость оракула ограничена беззначными видами ограничений; для
//!    размерных используется проход через трейт (см. `oracle.rs`).
//!    Oracle independence is limited to value-free constraint kinds; dimensional
//!    ones use the trait path (see `oracle.rs`).
//!
//! ## Детерминизм / Determinism
//!
//! Вся случайность — только seeded (`SplitMix64` либо seeded RNG proptest),
//! контейнеры — `Vec`/`BTreeMap`, сортировки стабильные по полному ключу ID.
//! All randomness is seeded (`SplitMix64` or proptest's seeded RNG), containers
//! are `Vec`/`BTreeMap`, sorts are stable on the full ID key.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod assert;
pub mod fixtures;
pub mod generators;
pub mod golden;
pub mod metamorphic;
pub mod oracle;

pub use assert::{
    assert_bitwise_deterministic, assert_branch_preserved, assert_dof, assert_residuals_below,
};
pub use fixtures::{
    four_bar_linkage, pathological_zero_length, redundant_parallel, triangle_345,
};
pub use generators::{arbitrary_assembly, arbitrary_sketch, well_constrained_sketch};
pub use golden::{assert_matches_golden, update_golden};
pub use metamorphic::{permute_constraints, rotate, scale, translate};
pub use oracle::{residual_norm_high_precision, verify_solution, OracleReport};
