// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : determinism/expr_autodiff_sparse.rs
// Назначение: тесты детерминизма выражений, автодифференцирования и разреженной алгебры.
// Purpose   : determinism tests for expressions, autodiff and sparse algebra.
//
// Математика: MATH.md §10, §11, §13, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3) — core, expr, autodiff, sparse.

use ogcs_autodiff::{Dual, Tape};
use ogcs_core::{Scalar, TAU_RELATIVE};
use ogcs_expr::{compile, eval, lex, parse, simplify, ParamTable, Program};
use ogcs_sparse::{cg, Coo, Csr, IterOptions, JacobiPrecond, Pattern};

/// Побитовое сравнение двух срезов f64 (только для тестов детерминизма).
/// Bitwise comparison of two f64 slices (determinism tests only).
fn bits_eq(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b.iter())
            .all(|(x, y)| x.to_bits() == y.to_bits())
}

fn spd_csr() -> Csr {
    let mut coo = Coo::default();
    for (i, j, v) in [
        (0usize, 0usize, 4.0),
        (0, 1, 1.0),
        (1, 0, 1.0),
        (1, 1, 3.0),
        (1, 2, 1.0),
        (2, 1, 1.0),
        (2, 2, 4.0),
    ] {
        coo.push(i, j, v);
    }
    coo.to_csr()
}

#[test]
fn compiled_program_is_repeatable() {
    let expr = parse("sin(0.5)+2^3*4").unwrap();
    let table = ParamTable::default();
    let p1: Program = compile(&expr, &table).unwrap();
    let p2: Program = compile(&expr, &table).unwrap();
    assert_eq!(p1, p2);
    let params: [f64; 0] = [];
    let mut stack1 = Vec::new();
    let mut stack2 = Vec::new();
    let v1 = eval(&p1, &params, &mut stack1);
    let v2 = eval(&p2, &params, &mut stack2);
    assert_eq!(v1.to_bits(), v2.to_bits());
    assert!((v1 - (0.5f64.sin() + 32.0)).abs() <= TAU_RELATIVE * (1.0 + v1.abs()));
}

#[test]
fn lexer_and_simplify_are_repeatable() {
    let src = "40mm + 2*sin(0.5) - 1in";
    let t1 = lex(src).unwrap();
    let t2 = lex(src).unwrap();
    assert_eq!(t1, t2);

    let expr = parse("2+3*4^2-sin(0.5)").unwrap();
    let s1 = simplify(expr.clone());
    let s2 = simplify(expr);
    assert_eq!(s1, s2);
}

#[test]
fn dual_arithmetic_is_bitwise_repeatable() {
    let x = Dual::<2>::var(1.5, 0);
    let y = Dual::<2>::var(2.5, 1);
    let c = Dual::<2>::constant(0.75);
    let f1 = (x * y + x.sin()) / (y + c);
    let f2 = (x * y + x.sin()) / (y + c);
    assert_eq!(f1.v.to_bits(), f2.v.to_bits());
    assert!(bits_eq(&f1.d, &f2.d));
}

#[test]
fn tape_forward_and_reverse_are_bitwise_repeatable() {
    let mut tape = Tape::new();
    let x = tape.var(1.25);
    let y = tape.var(2.5);
    let xy = tape.mul(x, y);
    let sx = tape.sin(x);
    let out = tape.add(xy, sx);
    assert_eq!(tape.var_count(), 2);
    let mut values1 = vec![0.0; tape.len()];
    let mut values2 = vec![0.0; tape.len()];
    tape.eval(&mut values1);
    tape.eval(&mut values2);
    assert!(bits_eq(&values1, &values2));
    let _ = out;

    let mut grad1 = [0.0f64; 2];
    let mut grad2 = [0.0f64; 2];
    tape.reverse(1.0, &mut grad1);
    tape.reverse(1.0, &mut grad2);
    assert!(bits_eq(&grad1, &grad2));
}

#[test]
fn sparse_cg_is_bitwise_repeatable() {
    let a = spd_csr();
    let x_true = [1.0, -2.0, 0.5];
    let mut b = [0.0; 3];
    a.spmv(&x_true, &mut b);
    let pre = JacobiPrecond {
        inv_diag: vec![0.25, 1.0 / 3.0, 0.25],
    };
    let opt = IterOptions {
        tol: 1.0e-12,
        max_iter: 100,
    };
    let mut x1 = [0.0f64; 3];
    let mut x2 = [0.0f64; 3];
    let s1 = cg(&a, &b, &mut x1, &pre, &opt);
    let s2 = cg(&a, &b, &mut x2, &pre, &opt);
    assert_eq!(s1, s2);
    assert!(bits_eq(&x1, &x2));
    assert!(s1.converged);
}

#[test]
fn sparse_pattern_hash_is_repeatable() {
    let a = spd_csr();
    let h1 = Pattern::of(&a).hash();
    let h2 = Pattern::of(&a).hash();
    assert_eq!(h1, h2);
}

#[test]
fn expr_program_constant_pool_deduplicates_deterministically() {
    let table = ParamTable::default();
    let expr = parse("2+2+2").unwrap();
    let p = compile(&expr, &table).unwrap();
    let mut stack = Vec::new();
    let v = eval(&p, &[0.0f64; 0], &mut stack);
    assert!((v - 6.0).abs() <= TAU_RELATIVE);
}
