// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей дерева и реэкспорты контракта.
// Purpose   : crate root — module tree declarations and contract re-exports.
//
// Математика: MATH.md §10 (разреженная линейная алгебра), §9 (ранг), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

//! Разреженная линейная алгебра OGCS: хранение, упорядочения, факторизации,
//! итерационные методы, ранг, нуль-пространство и кэш символьного анализа.
//! OGCS sparse linear algebra: storage, orderings, factorizations, iterative
//! methods, rank, nullspace and the symbolic-analysis cache.
//!
//! # Математика / Math
//! `MATH.md` §10: COO→CSR с суммированием дубликатов, SpMV, Pattern и его хеш,
//! AMD/COLAMD/RCM/nested dissection, разреженные Холецкий/QR/LU, CG/LSQR/LSMR.
//! `MATH.md` §10: COO→CSR with duplicate summation, SpMV, Pattern and its hash,
//! AMD/COLAMD/RCM/nested dissection, sparse Cholesky/QR/LU, CG/LSQR/LSMR.
//!
//! # Детерминизм / Determinism
//! Стабильные сортировки с полным ключом, обход в порядке возрастания индексов,
//! `DetMap` в кэше; результат не зависит от числа потоков.
//! Stable sorts with a total key, ascending-index traversal, `DetMap` in the
//! cache; the result does not depend on the thread count.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod csc;
mod csr;
mod nullspace;
mod pattern;
mod rank;
mod symbolic_cache;
mod triplet;

/// Упорядочения разреженных структур. / Orderings of sparse structures.
pub mod ordering {
    /// Приближённый минимальный степень и тип перестановки.
    /// Approximate minimum degree and the permutation type.
    #[path = "amd.rs"]
    pub mod amd;
    /// Упорядочение столбцов для QR/нормальных уравнений.
    /// Column ordering for QR/normal equations.
    #[path = "colamd.rs"]
    pub mod colamd;
    /// Вложенное рассечение итеративными сепараторами.
    /// Nested dissection with iterative separators.
    #[path = "nested_dissection.rs"]
    pub mod nested_dissection;
    /// Reverse Cuthill–McKee: уменьшение ширины ленты.
    /// Reverse Cuthill–McKee: profile/bandwidth reduction.
    #[path = "rcm.rs"]
    pub mod rcm;
}

/// Разреженные факторизации. / Sparse factorizations.
pub mod factor {
    /// Символьный и численный Холецкий для `JᵀJ + λD`.
    /// Symbolic and numeric Cholesky for `JᵀJ + λD`.
    #[path = "sparse_cholesky.rs"]
    pub mod sparse_cholesky;
    /// Разреженный LU с частичным выбором ведущего.
    /// Sparse LU with partial pivoting.
    #[path = "sparse_lu.rs"]
    pub mod sparse_lu;
    /// Разреженный QR с выбором столбцов и рангом.
    /// Sparse QR with column pivoting and rank.
    #[path = "sparse_qr.rs"]
    pub mod sparse_qr;
}

/// Итерационные методы и предобусловливание.
/// Iterative methods and preconditioning.
pub mod iterative {
    /// CG и общие типы операторов/опций/статистики.
    /// CG plus the shared operator/options/stats types.
    #[path = "cg.rs"]
    pub mod cg;
    /// LSMR для МНК. / LSMR for least squares.
    #[path = "lsmr.rs"]
    pub mod lsmr;
    /// LSQR для МНК. / LSQR for least squares.
    #[path = "lsqr.rs"]
    pub mod lsqr;
    /// Предобусловливатели: Якоби, IC(0), блочный.
    /// Preconditioners: Jacobi, IC(0), block.
    #[path = "precond.rs"]
    pub mod precond;
}

pub use csc::Csc;
pub use csr::Csr;
pub use factor::{
    sparse_cholesky::{symbolic, NumericChol, SymbolicChol},
    sparse_lu::SparseLu,
    sparse_qr::SparseQr,
};
pub use iterative::{
    cg::{cg, IterOptions, IterStats, LinearOperator},
    lsmr::lsmr,
    lsqr::lsqr,
    precond::{BlockPrecond, ICholPrecond, JacobiPrecond, Precond},
};
pub use nullspace::nullspace_basis;
pub use ordering::{
    amd::amd, amd::Perm, colamd::colamd, nested_dissection::nested_dissection, rcm::rcm,
};
pub use pattern::Pattern;
pub use rank::{condition_estimate, numerical_rank};
pub use symbolic_cache::SymbolicCache;
pub use triplet::Coo;
