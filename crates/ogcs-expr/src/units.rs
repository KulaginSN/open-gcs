// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/units.rs
// Назначение: размерностный анализ выражений (длина и угол).
// Purpose   : dimensional analysis of expressions (length and angle).
//
// Математика: MATH.md §1 (внутри всё безразмерное; размерности — метаданные границы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::ast::{BinOp, Expr};
use crate::functions::Func;
use crate::table::ParamTable;
use ogcs_core::{Error, Result};

/// Размерность величины: показатели длины и угла.
/// A quantity's dimension: length and angle exponents.
///
/// # Единицы / Units
/// Безразмерные целые показатели (мм^length · рад^angle).
/// Dimensionless integer exponents (mm^length · rad^angle).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Dim {
    /// Показатель длины. / Length exponent.
    pub length: i8,
    /// Показатель угла. / Angle exponent.
    pub angle: i8,
}

impl Dim {
    /// Безразмерная ли величина. / Whether the quantity is dimensionless.
    fn is_dimensionless(self) -> bool {
        self.length == 0 && self.angle == 0
    }
}

/// Складывает показатели (проверка переполнения i8).
/// Adds exponents (checked i8 overflow).
fn add_dim(a: Dim, b: Dim) -> Result<Dim> {
    Ok(Dim {
        length: a
            .length
            .checked_add(b.length)
            .ok_or(Error::InvalidModel("dimension overflow"))?,
        angle: a
            .angle
            .checked_add(b.angle)
            .ok_or(Error::InvalidModel("dimension overflow"))?,
    })
}

/// Вычитает показатели (проверка переполнения i8).
/// Subtracts exponents (checked i8 overflow).
fn sub_dim(a: Dim, b: Dim) -> Result<Dim> {
    Ok(Dim {
        length: a
            .length
            .checked_sub(b.length)
            .ok_or(Error::InvalidModel("dimension overflow"))?,
        angle: a
            .angle
            .checked_sub(b.angle)
            .ok_or(Error::InvalidModel("dimension overflow"))?,
    })
}

/// Умножает показатели на целое (проверка переполнения i8).
/// Scales exponents by an integer (checked i8 overflow).
fn scale_dim(a: Dim, n: i8) -> Result<Dim> {
    Ok(Dim {
        length: a
            .length
            .checked_mul(n)
            .ok_or(Error::InvalidModel("dimension overflow"))?,
        angle: a
            .angle
            .checked_mul(n)
            .ok_or(Error::InvalidModel("dimension overflow"))?,
    })
}

/// Совпадение размерностей или безразмерный «джокер» (константа принимает размерность).
/// Dimension equality or a dimensionless wildcard (a constant adopts the dimension).
fn same_or_wild(a: Dim, b: Dim) -> Result<Dim> {
    if a == b {
        Ok(a)
    } else if a.is_dimensionless() {
        Ok(b)
    } else if b.is_dimensionless() {
        Ok(a)
    } else {
        Err(Error::UnitMismatch)
    }
}

/// Берёт размерность аргумента или безразмерную при выходе за границы.
/// Fetches an argument dimension or dimensionless when out of bounds.
fn d(ad: &[Dim], i: usize) -> Dim {
    ad.get(i).copied().unwrap_or_default()
}

/// Размерность результата вызова функции. / Result dimension of a function call.
fn call_dim(f: &Func, ad: &[Dim]) -> Result<Dim> {
    if ad.len() != f.arity() {
        return Err(Error::InvalidModel("arity mismatch in dimension check"));
    }
    match f {
        Func::Sin | Func::Cos | Func::Tan => {
            if d(ad, 0).length != 0 {
                Err(Error::UnitMismatch)
            } else {
                Ok(Dim::default())
            }
        }
        Func::Asin => {
            if d(ad, 0).is_dimensionless() {
                Ok(Dim {
                    length: 0,
                    angle: 1,
                })
            } else {
                Err(Error::UnitMismatch)
            }
        }
        Func::Atan2 => {
            if d(ad, 0) == d(ad, 1) {
                Ok(Dim {
                    length: 0,
                    angle: 1,
                })
            } else {
                Err(Error::UnitMismatch)
            }
        }
        Func::Sqrt => {
            let a = d(ad, 0);
            if a.length % 2 == 0 && a.angle % 2 == 0 {
                Ok(Dim {
                    length: a.length / 2,
                    angle: a.angle / 2,
                })
            } else {
                Err(Error::UnitMismatch)
            }
        }
        Func::Abs | Func::SmoothAbs { .. } => Ok(d(ad, 0)),
        Func::Min | Func::Max => same_or_wild(d(ad, 0), d(ad, 1)),
        Func::If => {
            if !d(ad, 0).is_dimensionless() {
                return Err(Error::UnitMismatch);
            }
            same_or_wild(d(ad, 1), d(ad, 2))
        }
        Func::SmoothStep { .. } => {
            if d(ad, 0).is_dimensionless() {
                Ok(Dim::default())
            } else {
                Err(Error::UnitMismatch)
            }
        }
    }
}

/// Размерность степени: база в целой постоянной степени.
/// Power dimension: base raised to a constant integer exponent.
fn pow_dim(base: Dim, exp_expr: &Expr) -> Result<Dim> {
    if base.is_dimensionless() {
        return Ok(Dim::default());
    }
    if let Expr::Const(n) = exp_expr {
        if n.is_finite() && n.fract() == 0.0 && *n >= f64::from(i8::MIN) && *n <= f64::from(i8::MAX)
        {
            return scale_dim(base, *n as i8);
        }
    }
    Err(Error::UnitMismatch)
}

/// Проверяет размерности выражения и возвращает его размерность.
/// Checks an expression's dimensions and returns its dimension.
///
/// Константы безразмерны и в `+`/`−` принимают размерность соседа; размерности
/// параметров берутся из `Param.dim`. Обход итеративный (пост-порядок, без рекурсии).
/// Constants are dimensionless and adopt a neighbour's dimension in `+`/`−`;
/// parameter dimensions come from `Param.dim`. The walk is iterative (post-order,
/// no recursion).
///
/// # Математика / Math
/// `MATH.md` §1: размерности — метаданные; внутри величины безразмерные.
/// `MATH.md` §1: dimensions are metadata; internally quantities are dimensionless.
///
/// # Ошибки / Errors
/// `Error::UnitMismatch` при несовместимых размерностях (например, мм + град);
/// `Error::InvalidModel` при неизвестном параметре, неверной арности или переполнении.
/// `Error::UnitMismatch` on incompatible dimensions (e.g. mm + deg);
/// `Error::InvalidModel` on an unknown parameter, wrong arity, or overflow.
pub fn check_dimensions(e: &Expr, env: &ParamTable) -> Result<Dim> {
    enum Task<'a> {
        Visit(&'a Expr),
        Combine(&'a Expr),
    }
    let mut tasks: Vec<Task> = vec![Task::Visit(e)];
    let mut dims: Vec<Dim> = Vec::new();
    while let Some(t) = tasks.pop() {
        match t {
            Task::Visit(n) => {
                tasks.push(Task::Combine(n));
                crate::ast::for_each_child_rev(n, |c| tasks.push(Task::Visit(c)));
            }
            Task::Combine(n) => {
                let dim = match n {
                    Expr::Const(_) => Dim::default(),
                    Expr::Param(id) => env
                        .params
                        .get(*id)
                        .map(|p| p.dim)
                        .ok_or(Error::InvalidModel("unknown parameter in dimension check"))?,
                    Expr::Unary(_, _) => *dims
                        .last()
                        .ok_or(Error::InvalidModel("dimension stack underflow"))?,
                    Expr::Binary(op, _, b_expr) => {
                        let b = dims
                            .pop()
                            .ok_or(Error::InvalidModel("dimension stack underflow"))?;
                        let a = dims
                            .pop()
                            .ok_or(Error::InvalidModel("dimension stack underflow"))?;
                        match op {
                            BinOp::Add | BinOp::Sub => same_or_wild(a, b)?,
                            BinOp::Mul => add_dim(a, b)?,
                            BinOp::Div => sub_dim(a, b)?,
                            BinOp::Pow => {
                                if !b.is_dimensionless() {
                                    return Err(Error::UnitMismatch);
                                }
                                pow_dim(a, b_expr)?
                            }
                        }
                    }
                    Expr::Call(f, args) => {
                        let k = args.len();
                        let mut ad: Vec<Dim> = Vec::new();
                        for _ in 0..k {
                            ad.push(
                                dims.pop()
                                    .ok_or(Error::InvalidModel("dimension stack underflow"))?,
                            );
                        }
                        ad.reverse();
                        call_dim(f, &ad)?
                    }
                };
                dims.push(dim);
            }
        }
    }
    dims.pop().ok_or(Error::InvalidModel("empty expression"))
}

#[cfg(test)]
mod tests {
    use super::{check_dimensions, Dim};
    use crate::ast::{BinOp, Expr};
    use crate::functions::Func;
    use crate::table::{Param, ParamTable};
    use ogcs_core::Error;

    const LEN: Dim = Dim {
        length: 1,
        angle: 0,
    };
    const ANG: Dim = Dim {
        length: 0,
        angle: 1,
    };

    fn table_with_dims() -> (ParamTable, ogcs_core::ParamId, ogcs_core::ParamId) {
        let mut t = ParamTable::default();
        let l = t.params.insert(Param {
            name: "L".into(),
            value: 1.0,
            expr: None,
            dim: LEN,
        });
        let a = t.params.insert(Param {
            name: "A".into(),
            value: 1.0,
            expr: None,
            dim: ANG,
        });
        (t, l, a)
    }

    #[test]
    fn const_is_dimensionless() {
        let t = ParamTable::default();
        assert_eq!(
            check_dimensions(&Expr::Const(5.0), &t).unwrap(),
            Dim::default()
        );
    }

    #[test]
    fn param_dim_from_table() {
        let (t, l, _) = table_with_dims();
        assert_eq!(check_dimensions(&Expr::Param(l), &t).unwrap(), LEN);
    }

    #[test]
    fn mm_plus_deg_is_unit_mismatch() {
        let (t, l, a) = table_with_dims();
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Param(l)),
            Box::new(Expr::Param(a)),
        );
        assert!(matches!(check_dimensions(&e, &t), Err(Error::UnitMismatch)));
    }

    #[test]
    fn const_adopts_length_in_add() {
        let (t, l, _) = table_with_dims();
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Param(l)),
            Box::new(Expr::Const(5.0)),
        );
        assert_eq!(check_dimensions(&e, &t).unwrap(), LEN);
    }

    #[test]
    fn mul_adds_and_div_subtracts_dims() {
        let (t, l, _) = table_with_dims();
        let sq = Expr::Binary(
            BinOp::Mul,
            Box::new(Expr::Param(l)),
            Box::new(Expr::Param(l)),
        );
        assert_eq!(
            check_dimensions(&sq, &t).unwrap(),
            Dim {
                length: 2,
                angle: 0
            }
        );
        let ratio = Expr::Binary(
            BinOp::Div,
            Box::new(Expr::Param(l)),
            Box::new(Expr::Param(l)),
        );
        assert_eq!(check_dimensions(&ratio, &t).unwrap(), Dim::default());
    }

    #[test]
    fn pow_scales_and_sqrt_halves() {
        let (t, l, _) = table_with_dims();
        let sq = Expr::Binary(
            BinOp::Pow,
            Box::new(Expr::Param(l)),
            Box::new(Expr::Const(2.0)),
        );
        assert_eq!(
            check_dimensions(&sq, &t).unwrap(),
            Dim {
                length: 2,
                angle: 0
            }
        );
        let root = Expr::Call(Func::Sqrt, vec![sq]);
        assert_eq!(check_dimensions(&root, &t).unwrap(), LEN);
    }

    #[test]
    fn trig_rejects_length_arg() {
        let (t, l, _) = table_with_dims();
        let e = Expr::Call(Func::Sin, vec![Expr::Param(l)]);
        assert!(matches!(check_dimensions(&e, &t), Err(Error::UnitMismatch)));
        let ok = Expr::Call(Func::Sin, vec![Expr::Const(0.5)]);
        assert_eq!(check_dimensions(&ok, &t).unwrap(), Dim::default());
    }

    #[test]
    fn atan2_of_two_lengths_is_angle() {
        let (t, l, _) = table_with_dims();
        let e = Expr::Call(Func::Atan2, vec![Expr::Param(l), Expr::Param(l)]);
        assert_eq!(check_dimensions(&e, &t).unwrap(), ANG);
    }

    #[test]
    fn unknown_param_errors() {
        let t = ParamTable::default();
        let mut arena: ogcs_core::Arena<ogcs_core::ParamTag> = ogcs_core::Arena::new();
        let id = arena.insert(ogcs_core::ParamTag);
        assert!(check_dimensions(&Expr::Param(id), &t).is_err());
    }
}
