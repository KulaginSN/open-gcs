// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/simplify.rs
// Назначение: свёртка констант и алгебраические упрощения (итеративно).
// Purpose   : constant folding and algebraic simplification (iterative).
//
// Математика: MATH.md §11 (арифметика), §20 (EPS_GUARD для деления)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::ast::{BinOp, Expr, UnOp};
use crate::functions::Func;
use ogcs_core::EPS_GUARD;

/// Сворачивает бинарную операцию над константами; `None`, если результат неконечен
/// или делитель — машинный ноль.
/// Folds a binary operation over constants; `None` if the result is non-finite or
/// the divisor is machine zero.
fn fold_bin(op: BinOp, a: f64, b: f64) -> Option<f64> {
    let r = match op {
        BinOp::Add => a + b,
        BinOp::Sub => a - b,
        BinOp::Mul => a * b,
        BinOp::Div => {
            if b.abs() > EPS_GUARD {
                a / b
            } else {
                return None;
            }
        }
        BinOp::Pow => a.powf(b),
    };
    if r.is_finite() {
        Some(r)
    } else {
        None
    }
}

/// Является ли узел константой `v`. / Whether a node is the constant `v`.
fn is_const(e: &Expr, v: f64) -> bool {
    matches!(e, Expr::Const(c) if *c == v)
}

/// Упрощает бинарный узел с уже упрощёнными детьми.
/// Simplifies a binary node with already-simplified children.
fn simplify_bin(op: BinOp, a: Expr, b: Expr) -> Expr {
    if let (Expr::Const(av), Expr::Const(bv)) = (&a, &b) {
        if let Some(r) = fold_bin(op, *av, *bv) {
            return Expr::Const(r);
        }
    }
    match op {
        BinOp::Add => {
            if is_const(&a, 0.0) {
                return b;
            }
            if is_const(&b, 0.0) {
                return a;
            }
        }
        BinOp::Sub => {
            if is_const(&b, 0.0) {
                return a;
            }
        }
        BinOp::Mul => {
            if is_const(&a, 0.0) || is_const(&b, 0.0) {
                return Expr::Const(0.0);
            }
            if is_const(&a, 1.0) {
                return b;
            }
            if is_const(&b, 1.0) {
                return a;
            }
        }
        BinOp::Div => {
            if is_const(&b, 1.0) {
                return a;
            }
            if is_const(&a, 0.0) && !is_const(&b, 0.0) {
                return Expr::Const(0.0);
            }
        }
        BinOp::Pow => {
            if is_const(&b, 1.0) {
                return a;
            }
            if is_const(&b, 0.0) {
                return Expr::Const(1.0);
            }
        }
    }
    Expr::Binary(op, Box::new(a), Box::new(b))
}

/// Упрощает вызов с уже упрощёнными аргументами.
/// Simplifies a call with already-simplified arguments.
fn simplify_call(f: Func, args: Vec<Expr>) -> Expr {
    // If с постоянным условием выбирает ветвь. / If with a constant condition selects a branch.
    if matches!(f, Func::If) {
        if let Some(Expr::Const(c)) = args.first() {
            let branch = if *c > 0.0 { args.get(1) } else { args.get(2) };
            if let Some(b) = branch {
                return b.clone();
            }
        }
    }
    // Полностью постоянные аргументы сворачиваются в значение.
    // Fully constant arguments fold to a value.
    let mut consts: Vec<f64> = Vec::new();
    let mut all_const = true;
    for a in &args {
        if let Expr::Const(v) = a {
            consts.push(*v);
        } else {
            all_const = false;
            break;
        }
    }
    if all_const && consts.len() == f.arity() {
        let r = f.eval::<f64>(&consts);
        if r.is_finite() {
            return Expr::Const(r);
        }
    }
    Expr::Call(f, args)
}

/// Упрощает выражение: свёртка констант и тождества (итеративно, без рекурсии).
/// Simplifies an expression: constant folding and identities (iterative, no recursion).
///
/// Применяются: свёртка постоянных подвыражений, `x+0`, `x−0`, `x·0`, `x·1`,
/// `x/1`, `x^1`, `x^0`, двойное отрицание, выбор ветви `If` с постоянным условием.
/// Applied: constant-subexpression folding, `x+0`, `x−0`, `x·0`, `x·1`, `x/1`,
/// `x^1`, `x^0`, double negation, `If` branch selection with a constant condition.
///
/// # Математика / Math
/// `MATH.md` §11: арифметика; деление защищено `EPS_GUARD` (`MATH.md` §20).
/// `MATH.md` §11: arithmetic; division guarded by `EPS_GUARD` (`MATH.md` §20).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; неконечные свёртки не применяются. / No panics; non-finite folds are skipped.
pub fn simplify(e: Expr) -> Expr {
    enum Task<'a> {
        Visit(&'a Expr),
        Combine(&'a Expr),
    }
    let mut tasks: Vec<Task> = vec![Task::Visit(&e)];
    let mut out: Vec<Expr> = Vec::new();
    while let Some(t) = tasks.pop() {
        match t {
            Task::Visit(n) => {
                tasks.push(Task::Combine(n));
                crate::ast::for_each_child_rev(n, |c| tasks.push(Task::Visit(c)));
            }
            Task::Combine(n) => {
                let simplified = match n {
                    Expr::Const(v) => Expr::Const(*v),
                    Expr::Param(id) => Expr::Param(*id),
                    Expr::Unary(UnOp::Neg, _) => {
                        let a = out.pop().unwrap_or(Expr::Const(0.0));
                        match a {
                            Expr::Const(v) => Expr::Const(-v),
                            Expr::Unary(UnOp::Neg, inner) => *inner,
                            other => Expr::Unary(UnOp::Neg, Box::new(other)),
                        }
                    }
                    Expr::Binary(op, _, _) => {
                        let b = out.pop().unwrap_or(Expr::Const(0.0));
                        let a = out.pop().unwrap_or(Expr::Const(0.0));
                        simplify_bin(*op, a, b)
                    }
                    Expr::Call(f, args) => {
                        let k = args.len();
                        let mut sa: Vec<Expr> = Vec::new();
                        for _ in 0..k {
                            sa.push(out.pop().unwrap_or(Expr::Const(0.0)));
                        }
                        sa.reverse();
                        simplify_call(*f, sa)
                    }
                };
                out.push(simplified);
            }
        }
    }
    out.pop().unwrap_or(e)
}

#[cfg(test)]
mod tests {
    use super::simplify;
    use crate::ast::{BinOp, Expr, UnOp};
    use crate::functions::Func;
    use ogcs_core::{Arena, ParamTag, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn fold_constant_binary() {
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Const(2.0)),
            Box::new(Expr::Const(3.0)),
        );
        assert_eq!(simplify(e), Expr::Const(5.0));
    }

    #[test]
    fn add_zero_identity() {
        let mut a: Arena<ParamTag> = Arena::new();
        let id = a.insert(ParamTag);
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Param(id)),
            Box::new(Expr::Const(0.0)),
        );
        assert_eq!(simplify(e), Expr::Param(id));
    }

    #[test]
    fn mul_zero_and_one() {
        let mut a: Arena<ParamTag> = Arena::new();
        let id = a.insert(ParamTag);
        let z = Expr::Binary(
            BinOp::Mul,
            Box::new(Expr::Param(id)),
            Box::new(Expr::Const(0.0)),
        );
        assert_eq!(simplify(z), Expr::Const(0.0));
        let o = Expr::Binary(
            BinOp::Mul,
            Box::new(Expr::Param(id)),
            Box::new(Expr::Const(1.0)),
        );
        assert_eq!(simplify(o), Expr::Param(id));
    }

    #[test]
    fn pow_zero_and_one() {
        let mut a: Arena<ParamTag> = Arena::new();
        let id = a.insert(ParamTag);
        let p0 = Expr::Binary(
            BinOp::Pow,
            Box::new(Expr::Param(id)),
            Box::new(Expr::Const(0.0)),
        );
        assert_eq!(simplify(p0), Expr::Const(1.0));
        let p1 = Expr::Binary(
            BinOp::Pow,
            Box::new(Expr::Param(id)),
            Box::new(Expr::Const(1.0)),
        );
        assert_eq!(simplify(p1), Expr::Param(id));
    }

    #[test]
    fn double_negation_cancels() {
        let e = Expr::Unary(
            UnOp::Neg,
            Box::new(Expr::Unary(UnOp::Neg, Box::new(Expr::Const(4.0)))),
        );
        assert_eq!(simplify(e), Expr::Const(4.0));
    }

    #[test]
    fn fold_constant_call() {
        let e = Expr::Call(Func::Sqrt, vec![Expr::Const(9.0)]);
        assert!(matches!(simplify(e), Expr::Const(v) if close(v, 3.0)));
    }

    #[test]
    fn if_constant_condition_selects_branch() {
        let e = Expr::Call(
            Func::If,
            vec![Expr::Const(1.0), Expr::Const(7.0), Expr::Const(9.0)],
        );
        assert_eq!(simplify(e), Expr::Const(7.0));
    }

    #[test]
    fn div_by_zero_not_folded() {
        let e = Expr::Binary(
            BinOp::Div,
            Box::new(Expr::Const(1.0)),
            Box::new(Expr::Const(0.0)),
        );
        assert!(matches!(simplify(e), Expr::Binary(BinOp::Div, _, _)));
    }

    #[test]
    fn simplify_long_chain_is_iterative() {
        let mut e = Expr::Const(1.0);
        for _ in 0..10_000 {
            e = Expr::Binary(BinOp::Add, Box::new(e), Box::new(Expr::Const(0.0)));
        }
        assert_eq!(simplify(e), Expr::Const(1.0));
    }
}
