// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/ast.rs
// Назначение: абстрактное синтаксическое дерево выражений.
// Purpose   : the expression abstract syntax tree.
//
// Математика: MATH.md §11 (производные над этими узлами)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::functions::Func;
use ogcs_core::ParamId;

/// Бинарная операция выражения. / A binary expression operation.
///
/// # Единицы / Units
/// Размерности проверяются в `units.rs`. / Dimensions are checked in `units.rs`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BinOp {
    /// Сложение. / Addition.
    Add,
    /// Вычитание. / Subtraction.
    Sub,
    /// Умножение. / Multiplication.
    Mul,
    /// Деление. / Division.
    Div,
    /// Возведение в степень. / Exponentiation.
    Pow,
}

/// Унарная операция выражения. / A unary expression operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum UnOp {
    /// Арифметическое отрицание. / Arithmetic negation.
    Neg,
}

/// Узел дерева выражения. / An expression tree node.
///
/// # Математика / Math
/// Значения безразмерные внутри (мм, рад); конверсия единиц — на границе
/// (`MATH.md` §1). / Values are dimensionless internally (mm, rad); unit conversion
/// happens at the boundary (`MATH.md` §1).
///
/// # Ошибки / Errors
/// Сам по себе узел ошибок не несёт; проверки — в `units.rs`/`compile.rs`.
/// The node itself carries no errors; checks live in `units.rs`/`compile.rs`.
#[derive(Debug, Clone, PartialEq)]
pub enum Expr {
    /// Числовая константа (внутренние единицы). / Numeric constant (internal units).
    Const(f64),
    /// Ссылка на параметр модели. / Reference to a model parameter.
    Param(ParamId),
    /// Унарная операция. / Unary operation.
    Unary(UnOp, Box<Expr>),
    /// Бинарная операция. / Binary operation.
    Binary(BinOp, Box<Expr>, Box<Expr>),
    /// Вызов встроенной функции. / Call of a built-in function.
    Call(Func, Vec<Expr>),
}

/// Обходит детей узла в обратном порядке вычисления, передавая каждого в `f`.
/// Visits a node's children in reverse evaluation order, passing each to `f`.
///
/// Используется итеративными обходами: вызывающий кладёт детей в стек задач,
/// поэтому прямой порядок вычисления получается слева направо.
/// Used by iterative traversals: the caller pushes children onto a task stack, so
/// the forward evaluation order comes out left-to-right.
///
/// # Сложность / Complexity
/// O(числа детей), без аллокаций и рекурсии. / O(number of children), no allocs/recursion.
pub(crate) fn for_each_child_rev<'a>(e: &'a Expr, mut f: impl FnMut(&'a Expr)) {
    match e {
        Expr::Unary(_, a) => f(a),
        Expr::Binary(_, a, b) => {
            f(b);
            f(a);
        }
        Expr::Call(_, args) => {
            for a in args.iter().rev() {
                f(a);
            }
        }
        Expr::Const(_) | Expr::Param(_) => {}
    }
}

#[cfg(test)]
mod tests {
    use super::{for_each_child_rev, BinOp, Expr, UnOp};
    use crate::functions::Func;
    use ogcs_core::{Arena, ParamId, ParamTag};

    fn param_id() -> ParamId {
        let mut a: Arena<ParamTag> = Arena::new();
        a.insert(ParamTag)
    }

    #[test]
    fn expr_const_clone_and_eq() {
        let e = Expr::Const(2.5);
        assert_eq!(e.clone(), Expr::Const(2.5));
        assert_ne!(e, Expr::Const(3.0));
    }

    #[test]
    fn expr_param_holds_id() {
        let id = param_id();
        let e = Expr::Param(id);
        assert_eq!(e, Expr::Param(id));
    }

    #[test]
    fn expr_binary_and_unary_build() {
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Const(1.0)),
            Box::new(Expr::Unary(UnOp::Neg, Box::new(Expr::Const(2.0)))),
        );
        assert!(matches!(e, Expr::Binary(BinOp::Add, _, _)));
    }

    #[test]
    fn expr_call_holds_func_and_args() {
        let e = Expr::Call(Func::Sin, vec![Expr::Const(0.5)]);
        assert!(matches!(e, Expr::Call(Func::Sin, _)));
    }

    #[test]
    fn binop_and_unop_are_copy_eq() {
        assert_eq!(BinOp::Mul, BinOp::Mul);
        assert_ne!(BinOp::Add, BinOp::Sub);
        assert_eq!(UnOp::Neg, UnOp::Neg);
        let op = BinOp::Pow;
        let copy = op;
        assert_eq!(op, copy);
    }

    #[test]
    fn for_each_child_rev_binary_order() {
        let a = Expr::Const(1.0);
        let b = Expr::Const(2.0);
        let e = Expr::Binary(BinOp::Add, Box::new(a.clone()), Box::new(b.clone()));
        let mut seen = Vec::new();
        for_each_child_rev(&e, |c| seen.push(c.clone()));
        // Обратный порядок: сначала b, затем a. / Reverse order: b first, then a.
        assert_eq!(seen, vec![b, a]);
    }

    #[test]
    fn for_each_child_rev_leaf_has_none() {
        let mut count = 0;
        for_each_child_rev(&Expr::Const(1.0), |_| count += 1);
        assert_eq!(count, 0);
    }
}
