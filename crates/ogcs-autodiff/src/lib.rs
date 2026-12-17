// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-autodiff (уровень 1)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей и реэкспорты контракта.
// Purpose   : crate root — module declarations and contract re-exports.
//
// Математика: MATH.md §11 (дифференцирование), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-sparse.

//! Автодифференцирование OGCS: прямой режим на стеке, вторые производные,
//! обратный режим на ленте, сборка якобиана, раскраска и FD-сверка.
//! OGCS automatic differentiation: stack-based forward mode, second derivatives,
//! reverse mode on a tape, Jacobian assembly, coloring and FD verification.
//!
//! Встроенные ограничения используют ручные аналитические якобианы; этот крейт
//! нужен для пользовательских уравнений и перекрёстной проверки.
//! Built-in constraints use hand-written analytic Jacobians; this crate serves
//! user equations and cross-checking.
//!
//! # Математика / Math
//! `MATH.md` §11: дуальные `(v, d)`, hyperdual `(v, d₁, d₂, d₁₂)`, лента,
//! CPR-раскраска, конечные разности с `h = ∛ε·max(1,|xᵢ|)`.
//! `MATH.md` §11: duals `(v, d)`, hyperduals `(v, d₁, d₂, d₁₂)`, the tape, CPR
//! coloring, finite differences with `h = ∛ε·max(1,|xᵢ|)`.
//!
//! # Детерминизм / Determinism
//! Обход узлов и столбцов — по возрастанию индексов, раскраска жадная с
//! тай-брейком по индексу; результат не зависит от числа потоков.
//! Nodes and columns are traversed in ascending index order, coloring is greedy
//! with an index tie-break; the result is thread-count independent.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod coloring;
mod dual;
mod fd_check;
mod hyperdual;
mod jacobian;
mod tape;

pub use coloring::{compressed_jacobian, cpr_coloring, Coloring};
pub use dual::Dual;
pub use fd_check::{check_jacobian, JacobianReport, ResidualModel};
pub use hyperdual::HyperDual;
pub use jacobian::{assemble, JacobianBlock, JacobianBuilder, ResidualBlock, VarLayout};
pub use tape::{Tape, VarRef};
