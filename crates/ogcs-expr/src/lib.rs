// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей и реэкспорты контракта.
// Purpose   : crate root — module declarations and contract re-exports.
//
// Математика: MATH.md §1 (единицы), §11 (производные), §13 (графы), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

//! Выражения и параметры OGCS: пользовательские переменные, параметрические
//! размеры (`d1 = 2*d2 + 5`), размерностный анализ, символьное дифференцирование,
//! компиляция в плоский байткод и быстрое вычисление.
//! OGCS expressions and parameters: user variables, parametric dimensions
//! (`d1 = 2*d2 + 5`), dimensional analysis, symbolic differentiation, flat-bytecode
//! compilation and fast evaluation.
//!
//! Ключевое решение: ациклические зависимости параметров вычисляются топологически
//! ещё до геометрического решения; только циклы становятся уравнениями (их
//! оборачивает `ogcs-constraints`, D-009).
//! Key decision: acyclic parameter dependencies are evaluated topologically before
//! the geometric solve; only cycles become equations (wrapped by `ogcs-constraints`,
//! D-009).
//!
//! # Математика / Math
//! `MATH.md` §1 (конверсия единиц на границе), §11 (правила дифференцирования и
//! FD-сверка), §13 (итеративные обходы графов), §20 (константы).
//! `MATH.md` §1 (unit conversion at the boundary), §11 (differentiation rules and
//! FD verification), §13 (iterative graph traversals), §20 (constants).
//!
//! # Детерминизм / Determinism
//! Обход арены по возрастанию индексов, стабильные сортировки, `DetMap`; все
//! обходы AST и графа итеративные (без рекурсии), горячий цикл без аллокаций.
//! Arena traversal in ascending index order, stable sorts, `DetMap`; every AST and
//! graph traversal is iterative (no recursion), the hot loop allocates nothing.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod ast;
mod compile;
mod dependency;
mod eval;
mod functions;
mod lexer;
mod parser;
mod simplify;
mod symbolic_diff;
mod table;
mod units;

pub use ast::{BinOp, Expr, UnOp};
pub use compile::{compile, Op, Program};
pub use dependency::{split_acyclic, DepGraph};
pub use eval::eval;
pub use functions::Func;
pub use lexer::{lex, Token};
pub use parser::parse;
pub use simplify::simplify;
pub use symbolic_diff::diff;
pub use table::{Configuration, Param, ParamTable};
pub use units::{check_dimensions, Dim};
