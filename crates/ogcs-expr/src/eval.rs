// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/eval.rs
// Назначение: быстрый стековый интерпретатор байткода, обобщённый над Scalar.
// Purpose   : fast stack bytecode interpreter, generic over Scalar.
//
// Математика: MATH.md §11 (арифметика), §20 (EPS_GUARD для деления)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::compile::{Op, Program};
use ogcs_core::{Scalar, SmallVec, EPS_GUARD};

/// Снимает операнд со стека, не затрагивая область слотов `[0, base)`.
/// Pops an operand without touching the slot region `[0, base)`.
fn pop_op<S: Scalar>(stack: &mut Vec<S>, base: usize) -> S {
    if stack.len() > base {
        stack.pop().unwrap_or_else(S::zero)
    } else {
        S::zero()
    }
}

/// Применяет бинарную инструкцию в `f64` (деление защищено `EPS_GUARD`).
/// Applies a binary instruction in `f64` (division guarded by `EPS_GUARD`).
fn apply_bin(op: &Op, a: f64, b: f64) -> f64 {
    match op {
        Op::Add => a + b,
        Op::Sub => a - b,
        Op::Mul => a * b,
        Op::Div => {
            if b.abs() > EPS_GUARD {
                a / b
            } else {
                f64::NAN
            }
        }
        Op::Pow => a.powf(b),
        _ => 0.0,
    }
}

/// Исполняет программу над скалярами. / Executes a program over scalars.
///
/// Первые `p.slots` элементов `stack` — область слотов; операнды кладутся поверх.
/// Буфер `stack` переиспользуется вызывающим: горячий цикл без аллокаций.
/// The first `p.slots` elements of `stack` are the slot region; operands go on top.
/// The `stack` buffer is reused by the caller: the hot loop allocates nothing.
///
/// # Математика / Math
/// Арифметика выполняется в `f64` через `to_f64`/`from_f64`: трейт `Scalar`
/// (`ARCHITECTURE.md` §4) не содержит операций `+ − × ÷`, поэтому дуальная точность
/// через байткод не распространяется (см. «Допущения» модуля). Вызовы функций
/// используют `Func::eval<S>`.
/// Arithmetic runs in `f64` via `to_f64`/`from_f64`: the `Scalar` trait
/// (`ARCHITECTURE.md` §4) has no `+ − × ÷` operations, so dual precision does not
/// propagate through the bytecode (see the module "Assumptions"). Function calls
/// use `Func::eval<S>`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины (мм, рад). / Dimensionless internal quantities (mm, rad).
///
/// # Ошибки / Errors
/// Паник нет: выход за границы даёт ноль, деление на машинный ноль даёт NaN.
/// No panics: out-of-bounds yields zero, division by machine zero yields NaN.
pub fn eval<S: Scalar>(p: &Program, params: &[S], stack: &mut Vec<S>) -> S {
    stack.clear();
    stack.resize(p.slots, S::zero());
    let base = p.slots;
    for op in &p.code {
        match op {
            Op::PushConst(i) => {
                let v = p.consts.get(usize::from(*i)).copied().unwrap_or(0.0);
                stack.push(S::from_f64(v));
            }
            Op::LoadParam(i) => {
                let v = params.get(*i as usize).copied().unwrap_or_else(S::zero);
                stack.push(v);
            }
            Op::LoadSlot(i) => {
                let v = stack.get(usize::from(*i)).copied().unwrap_or_else(S::zero);
                stack.push(v);
            }
            Op::StoreSlot(i) => {
                let v = pop_op(stack, base);
                let idx = usize::from(*i);
                if idx < base {
                    if let Some(slot) = stack.get_mut(idx) {
                        *slot = v;
                    }
                }
            }
            Op::Add | Op::Sub | Op::Mul | Op::Div | Op::Pow => {
                let b = pop_op(stack, base).to_f64();
                let a = pop_op(stack, base).to_f64();
                stack.push(S::from_f64(apply_bin(op, a, b)));
            }
            Op::Call(f) => {
                let k = f.arity();
                let mut args: SmallVec<S, 4> = SmallVec::new();
                for _ in 0..k {
                    args.push(pop_op(stack, base));
                }
                args.reverse();
                stack.push(f.eval(&args));
            }
        }
    }
    if stack.len() > base {
        stack.last().copied().unwrap_or_else(S::zero)
    } else {
        S::zero()
    }
}

#[cfg(test)]
mod tests {
    use super::eval;
    use crate::compile::{Op, Program};
    use crate::functions::Func;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn run(p: &Program, params: &[f64]) -> f64 {
        let mut stack = Vec::new();
        eval(p, params, &mut stack)
    }

    #[test]
    fn eval_const_and_arith() {
        let p = Program {
            code: vec![Op::PushConst(0), Op::PushConst(1), Op::Add],
            consts: vec![2.0, 3.0],
            slots: 0,
        };
        assert!(close(run(&p, &[]), 5.0));
    }

    #[test]
    fn eval_load_param() {
        let p = Program {
            code: vec![Op::LoadParam(1)],
            consts: vec![],
            slots: 0,
        };
        assert!(close(run(&p, &[10.0, 42.0]), 42.0));
    }

    #[test]
    fn eval_div_by_zero_is_nan() {
        let p = Program {
            code: vec![Op::PushConst(0), Op::PushConst(1), Op::Div],
            consts: vec![1.0, 0.0],
            slots: 0,
        };
        assert!(run(&p, &[]).is_nan());
    }

    #[test]
    fn eval_call_sin() {
        let p = Program {
            code: vec![Op::PushConst(0), Op::Call(Func::Sin)],
            consts: vec![0.5],
            slots: 0,
        };
        assert!(close(run(&p, &[]), 0.5f64.sin()));
    }

    #[test]
    fn eval_slots_store_load() {
        // slot0 = 7; затем slot0 + 1 → 8. / slot0 = 7; then slot0 + 1 → 8.
        let p = Program {
            code: vec![
                Op::PushConst(0),
                Op::StoreSlot(0),
                Op::LoadSlot(0),
                Op::PushConst(1),
                Op::Add,
            ],
            consts: vec![7.0, 1.0],
            slots: 1,
        };
        assert!(close(run(&p, &[]), 8.0));
    }

    #[test]
    fn eval_empty_program_is_zero() {
        let p = Program {
            code: vec![],
            consts: vec![],
            slots: 0,
        };
        assert!(close(run(&p, &[]), 0.0));
    }

    #[test]
    fn eval_out_of_bounds_is_zero() {
        let p = Program {
            code: vec![Op::LoadParam(99), Op::PushConst(5)],
            consts: vec![],
            slots: 0,
        };
        assert!(close(run(&p, &[]), 0.0));
    }

    #[test]
    fn eval_reuses_stack_buffer() {
        let p = Program {
            code: vec![Op::PushConst(0)],
            consts: vec![1.0],
            slots: 0,
        };
        let mut stack: Vec<f64> = Vec::with_capacity(16);
        let cap = stack.capacity();
        for _ in 0..100 {
            eval(&p, &[], &mut stack);
        }
        assert_eq!(stack.capacity(), cap);
    }
}
