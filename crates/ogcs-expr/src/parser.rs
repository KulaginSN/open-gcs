// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/parser.rs
// Назначение: Pratt-парсер выражений в AST с разрешением имён параметров.
// Purpose   : Pratt expression parser into the AST with parameter-name resolution.
//
// Математика: MATH.md §1 (конверсия единиц literals), §11 (структура для diff)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::ast::{BinOp, Expr, UnOp};
use crate::functions::Func;
use crate::lexer::{lex, Token};
use crate::table::ParamTable;
use ogcs_core::{Angle, AngleUnit, Error, Length, ParamId, Result};

/// Приоритет бинарной операции (больше — связывает сильнее).
/// Binary-operator precedence (higher binds tighter).
fn precedence(op: BinOp) -> u8 {
    match op {
        BinOp::Add | BinOp::Sub => 1,
        BinOp::Mul | BinOp::Div => 2,
        BinOp::Pow => 3,
    }
}

/// Приоритет операнда унарного минуса: ниже `^`, выше `*`.
/// Unary-minus operand precedence: below `^`, above `*`.
const UNARY_PREC: u8 = 3;

/// Сопоставляет имя со встроенной функцией (кроме гладких с eps).
/// Maps a name to a built-in function (except smooth ones with eps).
fn func_from_name(name: &str) -> Option<Func> {
    match name {
        "sin" => Some(Func::Sin),
        "cos" => Some(Func::Cos),
        "tan" => Some(Func::Tan),
        "asin" => Some(Func::Asin),
        "atan2" => Some(Func::Atan2),
        "sqrt" => Some(Func::Sqrt),
        "abs" => Some(Func::Abs),
        "min" => Some(Func::Min),
        "max" => Some(Func::Max),
        "if" => Some(Func::If),
        _ => None,
    }
}

/// Состояние парсера. / Parser state.
struct Parser<'a> {
    /// Токены исходника. / Source tokens.
    tokens: Vec<Token>,
    /// Позиция следующего токена. / Position of the next token.
    pos: usize,
    /// Таблица для разрешения имён параметров. / Table for parameter-name resolution.
    table: &'a ParamTable,
}

impl<'a> Parser<'a> {
    /// Смотрит следующий токен без потребления. / Peeks the next token without consuming.
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    /// Потребляет следующий токен. / Consumes the next token.
    fn advance(&mut self) -> Option<Token> {
        let t = self.tokens.get(self.pos).cloned();
        if t.is_some() {
            self.pos = self.pos.saturating_add(1);
        }
        t
    }

    /// Разрешает имя параметра в `ParamId` (обход арены по возрастанию индексов).
    /// Resolves a parameter name to a `ParamId` (arena walk in ascending index order).
    fn resolve(&self, name: &str) -> Result<ParamId> {
        for (id, p) in self.table.params.iter() {
            if p.name == name {
                return Ok(id);
            }
        }
        Err(Error::InvalidModel("unknown parameter"))
    }

    /// Парсит выражение с минимальным приоритетом (Pratt).
    /// Parses an expression with a minimum precedence (Pratt).
    fn parse_expr(&mut self, min_prec: u8) -> Result<Expr> {
        let mut lhs = self.parse_atom()?;
        loop {
            let op = match self.peek() {
                Some(Token::Plus) => BinOp::Add,
                Some(Token::Minus) => BinOp::Sub,
                Some(Token::Star) => BinOp::Mul,
                Some(Token::Slash) => BinOp::Div,
                Some(Token::Caret) => BinOp::Pow,
                _ => break,
            };
            let prec = precedence(op);
            if prec < min_prec {
                break;
            }
            self.advance();
            // `^` правоассоциативна: rhs с тем же приоритетом.
            // `^` is right-associative: rhs at the same precedence.
            let next_min = if op == BinOp::Pow { prec } else { prec + 1 };
            let rhs = self.parse_expr(next_min)?;
            lhs = Expr::Binary(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    /// Парсит атом: число (с единицей), идентификатор/вызов, скобки, унарные знаки.
    /// Parses an atom: number (with unit), identifier/call, parentheses, unary signs.
    fn parse_atom(&mut self) -> Result<Expr> {
        match self.advance() {
            Some(Token::Number(v)) => match self.peek() {
                Some(Token::Unit(u)) => {
                    let u = *u;
                    self.advance();
                    Ok(Expr::Const(Length::new(v).to_internal(u)))
                }
                Some(Token::Ident(w)) if w == "deg" => {
                    self.advance();
                    Ok(Expr::Const(Angle::new(v).to_internal(AngleUnit::Deg)))
                }
                Some(Token::Ident(w)) if w == "rad" => {
                    self.advance();
                    Ok(Expr::Const(Angle::new(v).to_internal(AngleUnit::Rad)))
                }
                _ => Ok(Expr::Const(v)),
            },
            Some(Token::Ident(name)) => {
                if matches!(self.peek(), Some(Token::LParen)) {
                    self.advance();
                    let args = self.parse_args()?;
                    self.parse_call(&name, args)
                } else {
                    Ok(Expr::Param(self.resolve(&name)?))
                }
            }
            Some(Token::LParen) => {
                let e = self.parse_expr(0)?;
                match self.advance() {
                    Some(Token::RParen) => Ok(e),
                    _ => Err(Error::InvalidModel("expected ')'")),
                }
            }
            Some(Token::Minus) => Ok(Expr::Unary(
                UnOp::Neg,
                Box::new(self.parse_expr(UNARY_PREC)?),
            )),
            Some(Token::Plus) => self.parse_expr(UNARY_PREC),
            _ => Err(Error::InvalidModel("expected an expression")),
        }
    }

    /// Парсит список аргументов до `)`. / Parses an argument list up to `)`.
    fn parse_args(&mut self) -> Result<Vec<Expr>> {
        let mut args: Vec<Expr> = Vec::new();
        if matches!(self.peek(), Some(Token::RParen)) {
            self.advance();
            return Ok(args);
        }
        loop {
            args.push(self.parse_expr(0)?);
            match self.advance() {
                Some(Token::Comma) => continue,
                Some(Token::RParen) => break,
                _ => return Err(Error::InvalidModel("expected ',' or ')'")),
            }
        }
        Ok(args)
    }

    /// Строит вызов функции; гладкие принимают форму `(x, eps)`.
    /// Builds a function call; smooth ones take the form `(x, eps)`.
    fn parse_call(&self, name: &str, args: Vec<Expr>) -> Result<Expr> {
        if name == "smoothabs" || name == "smoothstep" {
            if args.len() != 2 {
                return Err(Error::InvalidModel("smooth function takes (x, eps)"));
            }
            let eps = match args.get(1) {
                Some(Expr::Const(v)) => *v,
                _ => return Err(Error::InvalidModel("smooth eps must be a constant")),
            };
            let x = args.first().cloned().unwrap_or(Expr::Const(0.0));
            let f = if name == "smoothabs" {
                Func::SmoothAbs { eps }
            } else {
                Func::SmoothStep { eps }
            };
            return Ok(Expr::Call(f, vec![x]));
        }
        match func_from_name(name) {
            Some(f) => Ok(Expr::Call(f, args)),
            None => Err(Error::InvalidModel("unknown function")),
        }
    }
}

/// Парсит выражение в AST. / Parses an expression into the AST.
///
/// Имена параметров разрешаются через таблицу; публичная версия использует пустую
/// таблицу, поэтому поддерживает выражения без свободных параметров (числа,
/// единицы, функции констант). Для именованных выражений требуется таблица
/// (см. «Запросы» модуля: `parse(src, &ParamTable)`).
/// Parameter names are resolved via a table; the public version uses an empty
/// table, so it supports expressions without free parameters (numbers, units,
/// functions of constants). Named expressions require a table (see the module
/// "Requests": `parse(src, &ParamTable)`).
///
/// # Математика / Math
/// `MATH.md` §1: литералы с единицами переводятся во внутренние (мм, рад).
/// `MATH.md` §1: unit literals are converted to internal units (mm, rad).
///
/// # Ошибки / Errors
/// `Error::InvalidModel` при синтаксической ошибке, неизвестном имени/функции или
/// знаке `=` (уравнения разбираются выше по стеку, не здесь).
/// `Error::InvalidModel` on a syntax error, unknown name/function, or an `=` sign
/// (equations are handled higher up the stack, not here).
pub fn parse(src: &str) -> Result<Expr> {
    parse_with(src, &ParamTable::default())
}

/// Парсит выражение с таблицей для разрешения имён (приватный адаптер).
/// Parses an expression with a table for name resolution (private adapter).
fn parse_with(src: &str, table: &ParamTable) -> Result<Expr> {
    let tokens = lex(src)?;
    let mut p = Parser {
        tokens,
        pos: 0,
        table,
    };
    let e = p.parse_expr(0)?;
    if p.pos < p.tokens.len() {
        if matches!(p.peek(), Some(Token::Eq)) {
            return Err(Error::InvalidModel("'=' is an equation, not an expression"));
        }
        return Err(Error::InvalidModel("unexpected trailing token"));
    }
    Ok(e)
}

#[cfg(test)]
mod tests {
    use super::{parse, parse_with};
    use crate::ast::{BinOp, Expr};
    use crate::table::{Param, ParamTable};
    use crate::units::Dim;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn table_with(names: &[&str]) -> ParamTable {
        let mut t = ParamTable::default();
        for name in names {
            t.params.insert(Param {
                name: (*name).into(),
                value: 0.0,
                expr: None,
                dim: Dim::default(),
            });
        }
        t
    }

    #[test]
    fn parse_number_and_unit_literal() {
        assert_eq!(parse("40mm").unwrap(), Expr::Const(40.0));
        assert!(matches!(parse("1in").unwrap(), Expr::Const(v) if close(v, 25.4)));
        assert!(
            matches!(parse("30deg").unwrap(), Expr::Const(v) if close(v, core::f64::consts::FRAC_PI_6))
        );
    }

    #[test]
    fn parse_precedence_mul_over_add() {
        let e = parse("2+3*4").unwrap();
        // 2 + (3*4). / 2 + (3*4).
        assert!(matches!(e, Expr::Binary(BinOp::Add, _, _)));
        if let Expr::Binary(_, _, rhs) = e {
            assert!(matches!(*rhs, Expr::Binary(BinOp::Mul, _, _)));
        }
    }

    #[test]
    fn parse_pow_right_associative() {
        let e = parse("2^3^2").unwrap();
        // 2 ^ (3^2). / 2 ^ (3^2).
        if let Expr::Binary(BinOp::Pow, _, rhs) = e {
            assert!(matches!(*rhs, Expr::Binary(BinOp::Pow, _, _)));
        } else {
            panic!("expected pow");
        }
    }

    #[test]
    fn parse_unary_minus_binds_looser_than_pow() {
        let e = parse("-2^2").unwrap();
        // -(2^2). / -(2^2).
        assert!(matches!(e, Expr::Unary(_, _)));
    }

    #[test]
    fn parse_named_param_with_table() {
        let t = table_with(&["d2"]);
        let e = parse_with("2*d2+5", &t).unwrap();
        assert!(matches!(e, Expr::Binary(BinOp::Add, _, _)));
    }

    #[test]
    fn parse_unknown_name_errors() {
        assert!(parse("d2+1").is_err());
    }

    #[test]
    fn parse_function_call() {
        let e = parse("sin(0.5)").unwrap();
        assert!(matches!(e, Expr::Call(crate::functions::Func::Sin, _)));
        let e = parse("smoothabs(1.0, 0.01)").unwrap();
        assert!(matches!(
            e,
            Expr::Call(crate::functions::Func::SmoothAbs { .. }, _)
        ));
    }

    #[test]
    fn parse_eq_is_rejected() {
        assert!(parse("a=b").is_err());
    }

    #[test]
    fn parse_syntax_error() {
        assert!(parse("2+").is_err());
        assert!(parse("(2+3").is_err());
        assert!(parse("foo(1)").is_err());
    }

    #[test]
    fn parse_long_left_assoc_chain_is_iterative() {
        // 10k узлов: плоская цепочка, Pratt-цикл итеративен.
        // 10k nodes: a flat chain, the Pratt loop is iterative.
        let mut src = String::from("1");
        for _ in 0..10_000 {
            src.push_str("+1");
        }
        let e = parse(&src).unwrap();
        assert!(matches!(e, Expr::Binary(BinOp::Add, _, _)));
    }
}
