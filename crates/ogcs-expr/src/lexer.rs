// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/lexer.rs
// Назначение: токенизация выражений, включая суффиксы единиц длины.
// Purpose   : expression tokenisation, including length-unit suffixes.
//
// Математика: MATH.md §1 (конверсия единиц на границе API)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::{Error, LengthUnit, Result};

/// Токен выражения. / An expression token.
///
/// # Единицы / Units
/// `Unit` несёт единицу длины; число перед ней трактуется в этих единицах.
/// `Unit` carries a length unit; the preceding number is interpreted in it.
#[derive(Debug, Clone, PartialEq)]
pub enum Token {
    /// Идентификатор (имя параметра или функции). / Identifier (parameter or function name).
    Ident(String),
    /// Числовой литерал. / Numeric literal.
    Number(f64),
    /// Суффикс единицы длины. / Length-unit suffix.
    Unit(LengthUnit),
    /// `+`. / `+`.
    Plus,
    /// `-`. / `-`.
    Minus,
    /// `*`. / `*`.
    Star,
    /// `/`. / `/`.
    Slash,
    /// `^`. / `^`.
    Caret,
    /// `(`. / `(`.
    LParen,
    /// `)`. / `)`.
    RParen,
    /// `,`. / `,`.
    Comma,
    /// `=` (знак уравнения; парсер выражений его не принимает).
    /// `=` (equation sign; the expression parser does not accept it).
    Eq,
}

/// Сопоставляет слово с единицей длины. / Maps a word to a length unit.
fn unit_from_word(w: &str) -> Option<LengthUnit> {
    match w {
        "mm" => Some(LengthUnit::Mm),
        "cm" => Some(LengthUnit::Cm),
        "m" => Some(LengthUnit::M),
        "in" | "inch" => Some(LengthUnit::Inch),
        "ft" | "foot" => Some(LengthUnit::Foot),
        _ => None,
    }
}

/// Разбирает исходник на токены. / Tokenises the source.
///
/// Числа: целые, десятичные, экспоненциальные (`1`, `.5`, `2.5e-2`). Суффикс
/// единицы длины распознаётся только непосредственно после числа (`40mm`);
/// `deg`/`rad` после числа передаются как идентификаторы и сворачиваются парсером.
/// Numbers: integer, decimal, exponential (`1`, `.5`, `2.5e-2`). A length-unit
/// suffix is recognised only immediately after a number (`40mm`); `deg`/`rad`
/// after a number are passed as identifiers and folded by the parser.
///
/// # Математика / Math
/// `MATH.md` §1: конверсия единиц выполняется на границе (здесь — только суффикс).
/// `MATH.md` §1: unit conversion happens at the boundary (here — suffix only).
///
/// # Ошибки / Errors
/// `Error::InvalidModel` при неизвестном символе или некорректном/неконечном числе.
/// `Error::InvalidModel` on an unknown character or a malformed/non-finite number.
pub fn lex(src: &str) -> Result<Vec<Token>> {
    let chars: Vec<char> = src.chars().collect();
    let n = chars.len();
    let mut i = 0usize;
    let mut out: Vec<Token> = Vec::new();
    while i < n {
        let c = chars[i];
        if c.is_whitespace() {
            i = i.saturating_add(1);
            continue;
        }
        let simple = match c {
            '+' => Some(Token::Plus),
            '-' => Some(Token::Minus),
            '*' => Some(Token::Star),
            '/' => Some(Token::Slash),
            '^' => Some(Token::Caret),
            '(' => Some(Token::LParen),
            ')' => Some(Token::RParen),
            ',' => Some(Token::Comma),
            '=' => Some(Token::Eq),
            _ => None,
        };
        if let Some(t) = simple {
            out.push(t);
            i = i.saturating_add(1);
            continue;
        }
        if c.is_ascii_digit() || c == '.' {
            let start = i;
            if c == '.' {
                i = i.saturating_add(1);
                while i < n && chars[i].is_ascii_digit() {
                    i = i.saturating_add(1);
                }
            } else {
                while i < n && chars[i].is_ascii_digit() {
                    i = i.saturating_add(1);
                }
                if i < n && chars[i] == '.' {
                    i = i.saturating_add(1);
                    while i < n && chars[i].is_ascii_digit() {
                        i = i.saturating_add(1);
                    }
                }
            }
            // Экспонента: e/E [+-] digits; при отсутствии цифр откатываемся.
            // Exponent: e/E [+-] digits; roll back when no digits follow.
            if i < n && (chars[i] == 'e' || chars[i] == 'E') {
                let save = i;
                i = i.saturating_add(1);
                if i < n && (chars[i] == '+' || chars[i] == '-') {
                    i = i.saturating_add(1);
                }
                if i < n && chars[i].is_ascii_digit() {
                    while i < n && chars[i].is_ascii_digit() {
                        i = i.saturating_add(1);
                    }
                } else {
                    i = save;
                }
            }
            let text: String = chars[start..i].iter().collect();
            let v: f64 = text
                .parse()
                .map_err(|_| Error::InvalidModel("malformed number"))?;
            if !v.is_finite() {
                return Err(Error::InvalidModel("non-finite number"));
            }
            out.push(Token::Number(v));
            // Суффикс единицы только вплотную к числу (без пробела).
            // Unit suffix only immediately adjacent to the number (no whitespace).
            if i < n && (chars[i].is_alphabetic() || chars[i] == '_') {
                let ws = i;
                while i < n && (chars[i].is_alphanumeric() || chars[i] == '_') {
                    i = i.saturating_add(1);
                }
                let word: String = chars[ws..i].iter().collect();
                match unit_from_word(&word) {
                    Some(u) => out.push(Token::Unit(u)),
                    None => out.push(Token::Ident(word)),
                }
            }
            continue;
        }
        if c.is_alphabetic() || c == '_' {
            let ws = i;
            while i < n && (chars[i].is_alphanumeric() || chars[i] == '_') {
                i = i.saturating_add(1);
            }
            let word: String = chars[ws..i].iter().collect();
            out.push(Token::Ident(word));
            continue;
        }
        return Err(Error::InvalidModel("unexpected character"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{lex, Token};
    use ogcs_core::LengthUnit;

    #[test]
    fn lex_operators_and_ident() {
        let t = lex("2*d2+5").unwrap();
        assert_eq!(
            t,
            vec![
                Token::Number(2.0),
                Token::Star,
                Token::Ident("d2".into()),
                Token::Plus,
                Token::Number(5.0),
            ]
        );
    }

    #[test]
    fn lex_length_unit_suffix() {
        let t = lex("40mm").unwrap();
        assert_eq!(t, vec![Token::Number(40.0), Token::Unit(LengthUnit::Mm)]);
        let t = lex("2.5in").unwrap();
        assert_eq!(t, vec![Token::Number(2.5), Token::Unit(LengthUnit::Inch)]);
    }

    #[test]
    fn lex_unit_with_space_is_ident() {
        let t = lex("40 mm").unwrap();
        assert_eq!(t, vec![Token::Number(40.0), Token::Ident("mm".into())]);
    }

    #[test]
    fn lex_angle_suffix_is_ident() {
        let t = lex("30deg").unwrap();
        assert_eq!(t, vec![Token::Number(30.0), Token::Ident("deg".into())]);
    }

    #[test]
    fn lex_call_and_eq() {
        let t = lex("sin(x)").unwrap();
        assert_eq!(
            t,
            vec![
                Token::Ident("sin".into()),
                Token::LParen,
                Token::Ident("x".into()),
                Token::RParen,
            ]
        );
        let t = lex("a=b").unwrap();
        assert_eq!(
            t,
            vec![
                Token::Ident("a".into()),
                Token::Eq,
                Token::Ident("b".into())
            ]
        );
    }

    #[test]
    fn lex_decimal_and_exponent() {
        assert_eq!(lex(".5").unwrap(), vec![Token::Number(0.5)]);
        assert_eq!(lex("2.5e2").unwrap(), vec![Token::Number(250.0)]);
        assert_eq!(lex("1e-2").unwrap(), vec![Token::Number(0.01)]);
    }

    #[test]
    fn lex_dangling_exponent_rolls_back() {
        let t = lex("1e").unwrap();
        assert_eq!(t, vec![Token::Number(1.0), Token::Ident("e".into())]);
    }

    #[test]
    fn lex_unknown_char_errors() {
        assert!(lex("2 @ 3").is_err());
    }

    #[test]
    fn lex_empty_is_empty() {
        assert!(lex("   ").unwrap().is_empty());
    }
}
