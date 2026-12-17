// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/compile.rs
// Назначение: компиляция AST в плоский стековый байткод без рекурсии.
// Purpose   : compile the AST into flat stack bytecode without recursion.
//
// Математика: MATH.md §13 (итеративные обходы), §11 (порядок вычисления)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::ast::{BinOp, Expr, UnOp};
use crate::functions::Func;
use crate::table::ParamTable;
use ogcs_core::{DetMap, Error, Result};

/// Инструкция байткода. / A bytecode instruction.
///
/// # Единицы / Units
/// Операнды безразмерные (внутренние мм/рад). / Operands are dimensionless (internal mm/rad).
#[derive(Debug, Clone, PartialEq)]
pub enum Op {
    /// Положить константу `consts[i]`. / Push constant `consts[i]`.
    PushConst(u16),
    /// Загрузить параметр по индексу слота. / Load a parameter by slot index.
    LoadParam(u32),
    /// Загрузить значение слота. / Load a slot value.
    LoadSlot(u16),
    /// Сохранить вершину стека в слот. / Store the stack top into a slot.
    StoreSlot(u16),
    /// Сложение. / Addition.
    Add,
    /// Вычитание. / Subtraction.
    Sub,
    /// Умножение. / Multiplication.
    Mul,
    /// Деление. / Division.
    Div,
    /// Степень. / Exponentiation.
    Pow,
    /// Вызов функции. / Function call.
    Call(Func),
}

/// Скомпилированная программа: код, пул констант и число слотов.
/// A compiled program: code, constant pool and slot count.
///
/// # Детерминизм / Determinism
/// Порядок кода фиксирован обходом AST; пул констант дедуплицируется по битам.
/// Code order is fixed by the AST walk; the constant pool is deduplicated by bits.
#[derive(Debug, Clone, PartialEq)]
pub struct Program {
    /// Последовательность инструкций. / Instruction sequence.
    pub code: Vec<Op>,
    /// Пул констант. / Constant pool.
    pub consts: Vec<f64>,
    /// Число слотов временного хранения. / Number of temporary storage slots.
    pub slots: usize,
}

/// Интернирует константу, возвращая индекс `u16` (дедупликация по битам).
/// Interns a constant, returning a `u16` index (deduplication by bits).
fn intern_const(consts: &mut Vec<f64>, map: &mut DetMap<u64, u16>, v: f64) -> Result<u16> {
    let key = v.to_bits();
    if let Some(&i) = map.get(&key) {
        return Ok(i);
    }
    if consts.len() >= usize::from(u16::MAX) {
        return Err(Error::InvalidModel("too many constants"));
    }
    let i = consts.len() as u16;
    consts.push(v);
    map.insert(key, i);
    Ok(i)
}

/// Отображает бинарную операцию в инструкцию. / Maps a binary operation to an instruction.
fn binop_to_op(op: BinOp) -> Op {
    match op {
        BinOp::Add => Op::Add,
        BinOp::Sub => Op::Sub,
        BinOp::Mul => Op::Mul,
        BinOp::Div => Op::Div,
        BinOp::Pow => Op::Pow,
    }
}

/// Компилирует выражение в плоский байткод. / Compiles an expression into flat bytecode.
///
/// Обход итеративный (явный стек задач, пост-порядок), без рекурсии и без аллокаций
/// на узел сверх роста кода/констант. Отрицание кодируется как `a * (−1)`.
/// The walk is iterative (explicit task stack, post-order), no recursion and no
/// per-node allocations beyond code/constant growth. Negation is encoded as `a * (−1)`.
///
/// # Математика / Math
/// `MATH.md` §13: итеративный обход дерева. / `MATH.md` §13: iterative tree walk.
///
/// # Единицы / Units
/// Константы уже во внутренних единицах (парсер конвертирует литералы).
/// Constants are already in internal units (the parser converts literals).
///
/// # Ошибки / Errors
/// `Error::InvalidModel`, если параметр отсутствует в таблице или констант больше `u16::MAX`.
/// `Error::InvalidModel` if a parameter is absent from the table or constants exceed `u16::MAX`.
pub fn compile(e: &Expr, params: &ParamTable) -> Result<Program> {
    enum Task<'a> {
        Visit(&'a Expr),
        Emit(&'a Expr),
    }
    let mut code: Vec<Op> = Vec::new();
    let mut consts: Vec<f64> = Vec::new();
    let mut const_index: DetMap<u64, u16> = DetMap::new();
    let mut tasks: Vec<Task> = vec![Task::Visit(e)];
    while let Some(t) = tasks.pop() {
        match t {
            Task::Visit(n) => {
                tasks.push(Task::Emit(n));
                crate::ast::for_each_child_rev(n, |c| tasks.push(Task::Visit(c)));
            }
            Task::Emit(n) => match n {
                Expr::Const(v) => {
                    let i = intern_const(&mut consts, &mut const_index, *v)?;
                    code.push(Op::PushConst(i));
                }
                Expr::Param(id) => {
                    if params.params.get(*id).is_none() {
                        return Err(Error::InvalidModel("parameter not in table"));
                    }
                    let idx = u32::try_from(id.index())
                        .map_err(|_| Error::InvalidModel("parameter index overflow"))?;
                    code.push(Op::LoadParam(idx));
                }
                Expr::Unary(UnOp::Neg, _) => {
                    let i = intern_const(&mut consts, &mut const_index, -1.0)?;
                    code.push(Op::PushConst(i));
                    code.push(Op::Mul);
                }
                Expr::Binary(op, _, _) => code.push(binop_to_op(*op)),
                Expr::Call(f, _) => code.push(Op::Call(*f)),
            },
        }
    }
    Ok(Program {
        code,
        consts,
        slots: 0,
    })
}

#[cfg(test)]
mod tests {
    use super::{compile, Op, Program};
    use crate::ast::{BinOp, Expr, UnOp};
    use crate::eval::eval;
    use crate::table::{Param, ParamTable};
    use crate::units::Dim;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn compile_const_pushes_constant() {
        let t = ParamTable::default();
        let p = compile(&Expr::Const(3.5), &t).unwrap();
        assert_eq!(p.code, vec![Op::PushConst(0)]);
        assert_eq!(p.consts, vec![3.5]);
        assert_eq!(p.slots, 0);
    }

    #[test]
    fn compile_binary_postorder() {
        let t = ParamTable::default();
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Const(1.0)),
            Box::new(Expr::Const(2.0)),
        );
        let p = compile(&e, &t).unwrap();
        assert_eq!(p.code, vec![Op::PushConst(0), Op::PushConst(1), Op::Add]);
    }

    #[test]
    fn compile_neg_is_mul_minus_one() {
        let t = ParamTable::default();
        let e = Expr::Unary(UnOp::Neg, Box::new(Expr::Const(4.0)));
        let p = compile(&e, &t).unwrap();
        assert_eq!(p.code.last(), Some(&Op::Mul));
        let mut stack = Vec::new();
        assert!(close(eval(&p, &[], &mut stack), -4.0));
    }

    #[test]
    fn compile_param_loads_slot_index() {
        let mut t = ParamTable::default();
        let id = t.params.insert(Param {
            name: "x".into(),
            value: 9.0,
            expr: None,
            dim: Dim::default(),
        });
        let p = compile(&Expr::Param(id), &t).unwrap();
        assert_eq!(p.code, vec![Op::LoadParam(id.index() as u32)]);
    }

    #[test]
    fn compile_unknown_param_errors() {
        let t = ParamTable::default();
        let mut arena: ogcs_core::Arena<ogcs_core::ParamTag> = ogcs_core::Arena::new();
        let id = arena.insert(ogcs_core::ParamTag);
        assert!(compile(&Expr::Param(id), &t).is_err());
    }

    #[test]
    fn bytecode_matches_ast_value() {
        let mut t = ParamTable::default();
        let x = t.params.insert(Param {
            name: "x".into(),
            value: 2.0,
            expr: None,
            dim: Dim::default(),
        });
        // (x + 3) * x ^ 2 при x=2 → (5)*4 = 20. / (x+3)*x^2 at x=2 → 20.
        let e = Expr::Binary(
            BinOp::Mul,
            Box::new(Expr::Binary(
                BinOp::Add,
                Box::new(Expr::Param(x)),
                Box::new(Expr::Const(3.0)),
            )),
            Box::new(Expr::Binary(
                BinOp::Pow,
                Box::new(Expr::Param(x)),
                Box::new(Expr::Const(2.0)),
            )),
        );
        let p = compile(&e, &t).unwrap();
        let mut values = vec![0.0; x.index() + 1];
        values[x.index()] = 2.0;
        let mut stack = Vec::new();
        assert!(close(eval(&p, &values, &mut stack), 20.0));
    }

    #[test]
    fn program_clone_and_eq() {
        let p = Program {
            code: vec![Op::Add],
            consts: vec![1.0],
            slots: 0,
        };
        assert_eq!(p.clone(), p);
    }
}
