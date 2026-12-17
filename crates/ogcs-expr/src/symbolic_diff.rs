// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/symbolic_diff.rs
// Назначение: символьное дифференцирование выражений по параметру (итеративно).
// Purpose   : symbolic differentiation of expressions by a parameter (iterative).
//
// Математика: MATH.md §11 ((ab)′, (a/b)′, sin′, sqrt′, atan2)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::ast::{BinOp, Expr, UnOp};
use crate::functions::Func;
use ogcs_core::{ParamId, EPS_GUARD};

/// Нулевая константа. / The zero constant.
fn zero() -> Expr {
    Expr::Const(0.0)
}

/// Берёт узел из среза или ноль при выходе за границы.
/// Fetches a node from a slice or zero when out of bounds.
fn at(v: &[Expr], i: usize) -> Expr {
    v.get(i).cloned().unwrap_or_else(zero)
}

/// Удобные конструкторы узлов. / Convenient node constructors.
fn add(a: Expr, b: Expr) -> Expr {
    Expr::Binary(BinOp::Add, Box::new(a), Box::new(b))
}
fn sub(a: Expr, b: Expr) -> Expr {
    Expr::Binary(BinOp::Sub, Box::new(a), Box::new(b))
}
fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Binary(BinOp::Mul, Box::new(a), Box::new(b))
}
fn div(a: Expr, b: Expr) -> Expr {
    Expr::Binary(BinOp::Div, Box::new(a), Box::new(b))
}
fn neg(a: Expr) -> Expr {
    Expr::Unary(UnOp::Neg, Box::new(a))
}
fn call(f: Func, args: Vec<Expr>) -> Expr {
    Expr::Call(f, args)
}

/// Производная вызова функции по её аргументам.
/// Derivative of a function call with respect to its arguments.
///
/// `args` — исходные аргументы, `das` — их производные. Негладкие `Min`/`Max`/`If`
/// используют селектор `If`; `Abs` даёт `sign(a)·a′ = (a/|a|)·a′`.
/// `args` are the original arguments, `das` their derivatives. Non-smooth
/// `Min`/`Max`/`If` use the `If` selector; `Abs` yields `sign(a)·a′ = (a/|a|)·a′`.
fn call_diff(f: &Func, args: &[Expr], das: &[Expr]) -> Expr {
    let a = at(args, 0);
    let b = at(args, 1);
    let da = at(das, 0);
    let db = at(das, 1);
    match f {
        Func::Sin => mul(call(Func::Cos, vec![a]), da),
        Func::Cos => mul(neg(call(Func::Sin, vec![a])), da),
        Func::Tan => mul(
            da,
            div(
                Expr::Const(1.0),
                mul(call(Func::Cos, vec![a.clone()]), call(Func::Cos, vec![a])),
            ),
        ),
        Func::Asin => div(
            da,
            call(Func::Sqrt, vec![sub(Expr::Const(1.0), mul(a.clone(), a))]),
        ),
        Func::Atan2 => {
            let y = a;
            let x = b;
            let dy = da;
            let dx = db;
            // d atan2(y,x) = (x·dy − y·dx)/(x² + y²). / d atan2(y,x) = (x·dy − y·dx)/(x²+y²).
            div(
                sub(mul(x.clone(), dy), mul(y.clone(), dx)),
                add(mul(x.clone(), x), mul(y.clone(), y)),
            )
        }
        Func::Sqrt => div(da, mul(Expr::Const(2.0), call(Func::Sqrt, vec![a]))),
        Func::Abs => mul(div(a.clone(), call(Func::Abs, vec![a])), da),
        Func::Min => call(Func::If, vec![sub(a, b), db, da]),
        Func::Max => call(Func::If, vec![sub(a, b), da, db]),
        Func::If => call(Func::If, vec![at(args, 0), at(das, 1), at(das, 2)]),
        Func::SmoothAbs { eps } => {
            // d√(a²+eps²) = a/√(a²+eps²) · a′. / d√(a²+eps²) = a/√(a²+eps²)·a′.
            mul(
                div(a.clone(), call(Func::SmoothAbs { eps: *eps }, vec![a])),
                da,
            )
        }
        Func::SmoothStep { eps } => {
            if *eps > EPS_GUARD {
                // t = clamp(a/eps, −1, 1); s′(a) = (0.75/eps)(1 − t²)·a′.
                // t = clamp(a/eps, −1, 1); s′(a) = (0.75/eps)(1 − t²)·a′.
                let t = call(
                    Func::Max,
                    vec![
                        Expr::Const(-1.0),
                        call(
                            Func::Min,
                            vec![Expr::Const(1.0), div(a.clone(), Expr::Const(*eps))],
                        ),
                    ],
                );
                let deriv = mul(
                    Expr::Const(0.75 / *eps),
                    sub(Expr::Const(1.0), mul(t.clone(), t)),
                );
                mul(deriv, da)
            } else {
                zero()
            }
        }
    }
}

/// Символьно дифференцирует выражение по параметру `by`.
/// Symbolically differentiates an expression with respect to parameter `by`.
///
/// Обход итеративный (пост-порядок, явный стек), без рекурсии. Результат не
/// упрощается — примените `simplify` при необходимости.
/// The walk is iterative (post-order, explicit stack), no recursion. The result is
/// not simplified — apply `simplify` if needed.
///
/// # Математика / Math
/// `MATH.md` §11: `(ab)′ = a′b + ab′`, `(a/b)′ = (a′b − ab′)/b²`, `sin′ = cos·a′`,
/// `sqrt′ = a′/(2√a)`. Степень с постоянным показателем: `(aⁿ)′ = n·aⁿ⁻¹·a′`.
/// `MATH.md` §11: product/quotient/sine/sqrt rules. Constant-exponent power:
/// `(aⁿ)′ = n·aⁿ⁻¹·a′`.
///
/// # Ограничения / Limitations
/// Степень с непостоянным показателем требует `ln`, которого нет в `Func`; вклад
/// считается нулевым (см. «Запросы» модуля). Негладкие функции дают производную
/// вне точек излома.
/// A non-constant exponent needs `ln`, absent from `Func`; its contribution is taken
/// as zero (see the module "Requests"). Non-smooth functions give the derivative
/// away from kinks.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
pub fn diff(e: &Expr, by: ParamId) -> Expr {
    enum Task<'a> {
        Visit(&'a Expr),
        Build(&'a Expr),
    }
    let mut tasks: Vec<Task> = vec![Task::Visit(e)];
    let mut out: Vec<Expr> = Vec::new();
    while let Some(t) = tasks.pop() {
        match t {
            Task::Visit(n) => {
                tasks.push(Task::Build(n));
                crate::ast::for_each_child_rev(n, |c| tasks.push(Task::Visit(c)));
            }
            Task::Build(n) => {
                let d = match n {
                    Expr::Const(_) => zero(),
                    Expr::Param(id) => Expr::Const(if *id == by { 1.0 } else { 0.0 }),
                    Expr::Unary(UnOp::Neg, _) => neg(out.pop().unwrap_or_else(zero)),
                    Expr::Binary(op, a, b) => {
                        let db = out.pop().unwrap_or_else(zero);
                        let da = out.pop().unwrap_or_else(zero);
                        match op {
                            BinOp::Add => add(da, db),
                            BinOp::Sub => sub(da, db),
                            BinOp::Mul => add(mul(da, (**b).clone()), mul((**a).clone(), db)),
                            BinOp::Div => {
                                let num = sub(mul(da, (**b).clone()), mul((**a).clone(), db));
                                let den = mul((**b).clone(), (**b).clone());
                                div(num, den)
                            }
                            BinOp::Pow => {
                                if let Expr::Const(nv) = **b {
                                    let pow = Expr::Binary(
                                        BinOp::Pow,
                                        Box::new((**a).clone()),
                                        Box::new(Expr::Const(nv - 1.0)),
                                    );
                                    mul(mul(Expr::Const(nv), pow), da)
                                } else {
                                    zero()
                                }
                            }
                        }
                    }
                    Expr::Call(f, args) => {
                        let k = args.len();
                        let mut das: Vec<Expr> = Vec::new();
                        for _ in 0..k {
                            das.push(out.pop().unwrap_or_else(zero));
                        }
                        das.reverse();
                        call_diff(f, args, &das)
                    }
                };
                out.push(d);
            }
        }
    }
    out.pop().unwrap_or_else(zero)
}

#[cfg(test)]
mod tests {
    use super::diff;
    use crate::ast::{BinOp, Expr};
    use crate::compile::compile;
    use crate::eval::eval;
    use crate::simplify::simplify;
    use crate::table::{Param, ParamTable};
    use crate::units::Dim;
    use ogcs_core::ParamId;

    /// Шаг центральной разности (MATH.md §11). / Central-difference step (MATH.md §11).
    const FD_H_REL: f64 = 6.06e-6;
    /// Допуск сверки (MATH.md §11). / Verification tolerance (MATH.md §11).
    const FD_TOL_REL: f64 = 1.0e-5;

    fn param(t: &mut ParamTable, name: &str, value: f64) -> ParamId {
        t.params.insert(Param {
            name: name.into(),
            value,
            expr: None,
            dim: Dim::default(),
        })
    }

    fn eval_at(e: &Expr, t: &ParamTable, id: ParamId, x: f64) -> f64 {
        let p = compile(e, t).unwrap();
        let mut values = vec![0.0; id.index() + 1];
        values[id.index()] = x;
        let mut stack = Vec::new();
        eval(&p, &values, &mut stack)
    }

    fn check_derivative(e: &Expr, t: &ParamTable, id: ParamId, x: f64) {
        let d = simplify(diff(e, id));
        let analytic = eval_at(&d, t, id, x);
        let h = FD_H_REL * (1.0 + x.abs());
        let fp = eval_at(e, t, id, x + h);
        let fm = eval_at(e, t, id, x - h);
        let fd = (fp - fm) / (2.0 * h);
        assert!(
            (fd - analytic).abs() <= FD_TOL_REL * (1.0 + analytic.abs()),
            "fd={fd} analytic={analytic}"
        );
    }

    #[test]
    fn diff_const_is_zero() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 1.0);
        assert_eq!(diff(&Expr::Const(5.0), x), Expr::Const(0.0));
    }

    #[test]
    fn diff_param_is_one_for_by_zero_otherwise() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 1.0);
        let y = param(&mut t, "y", 1.0);
        assert_eq!(diff(&Expr::Param(x), x), Expr::Const(1.0));
        assert_eq!(diff(&Expr::Param(y), x), Expr::Const(0.0));
    }

    #[test]
    fn diff_product_matches_fd() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 2.0);
        // x * x → 2x. / x*x → 2x.
        let e = Expr::Binary(
            BinOp::Mul,
            Box::new(Expr::Param(x)),
            Box::new(Expr::Param(x)),
        );
        check_derivative(&e, &t, x, 2.0);
    }

    #[test]
    fn diff_quotient_matches_fd() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 2.0);
        // (x + 1) / x. / (x+1)/x.
        let e = Expr::Binary(
            BinOp::Div,
            Box::new(Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(x)),
                Box::new(Expr::Const(1.0)),
            )),
            Box::new(Expr::Param(x)),
        );
        check_derivative(&e, &t, x, 2.0);
    }

    #[test]
    fn diff_sin_and_sqrt_match_fd() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 0.7);
        let s = Expr::Call(crate::functions::Func::Sin, vec![Expr::Param(x)]);
        check_derivative(&s, &t, x, 0.7);
        let q = Expr::Call(crate::functions::Func::Sqrt, vec![Expr::Param(x)]);
        check_derivative(&q, &t, x, 0.7);
    }

    #[test]
    fn diff_pow_constant_exponent_matches_fd() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 2.0);
        let e = Expr::Binary(
            BinOp::Pow,
            Box::new(Expr::Param(x)),
            Box::new(Expr::Const(3.0)),
        );
        check_derivative(&e, &t, x, 2.0);
    }

    #[test]
    fn diff_neg_and_chain_match_fd() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 1.5);
        // -(x^2) + 3x. / -(x^2)+3x.
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Unary(
                crate::ast::UnOp::Neg,
                Box::new(Expr::Binary(
                    BinOp::Pow,
                    Box::new(Expr::Param(x)),
                    Box::new(Expr::Const(2.0)),
                )),
            )),
            Box::new(Expr::Binary(
                BinOp::Mul,
                Box::new(Expr::Const(3.0)),
                Box::new(Expr::Param(x)),
            )),
        );
        check_derivative(&e, &t, x, 1.5);
    }

    #[test]
    fn diff_smooth_abs_matches_fd() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 1.0);
        let e = Expr::Call(
            crate::functions::Func::SmoothAbs { eps: 0.1 },
            vec![Expr::Param(x)],
        );
        check_derivative(&e, &t, x, 1.0);
    }

    #[test]
    fn diff_long_chain_is_iterative() {
        let mut t = ParamTable::default();
        let x = param(&mut t, "x", 1.0);
        // Плоская цепочка x+x+... (10k узлов). / Flat chain x+x+... (10k nodes).
        let mut e = Expr::Param(x);
        for _ in 0..10_000 {
            e = Expr::Binary(BinOp::Add, Box::new(e), Box::new(Expr::Param(x)));
        }
        let d = diff(&e, x);
        assert!(matches!(d, Expr::Binary(BinOp::Add, _, _)));
    }
}
