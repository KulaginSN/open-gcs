// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : regression/known_cases.rs
// Назначение: регрессионные тесты известных граничных случаев ядра, математики и выражений.
// Purpose   : regression tests for known edge cases of core, math and expressions.
//
// Математика: MATH.md §1, §8, §16, §18, §19, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3) — core, math, expr.

use core::f64::consts::PI;
use ogcs_core::{
    Arena, Budget, CancellationToken, Clock, Error, Tolerances, EPS_GUARD, LOOSE_FACTOR,
    TAU_LINEAR, TAU_RELATIVE,
};
use ogcs_expr::{check_dimensions, compile, eval, parse, BinOp, Dim, Expr, Param, ParamTable};
use ogcs_math::{
    angle_diff, cubic, orient2d_sign, quadratic, wrap_pi, Cholesky, DenseMat, Interval, Lu, Sign,
    Vec2,
};

/// Относительное сравнение с проектным допуском. / Relative comparison with the project tolerance.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
}

struct FixedClock(u64);

impl Clock for FixedClock {
    fn now_micros(&self) -> u64 {
        self.0
    }
}

fn free_param(table: &mut ParamTable, name: &str, value: f64, dim: Dim) -> ogcs_core::ParamId {
    table.params.insert(Param {
        name: name.into(),
        value,
        expr: None,
        dim,
    })
}

#[test]
fn tolerances_invalid_scale_falls_back_to_unit() {
    let tol = Tolerances::for_scale(1.0);
    for bad in [0.0f64, -5.0, f64::NAN, f64::INFINITY] {
        assert!(close(tol.abs_linear(bad), TAU_LINEAR));
        assert_eq!(Tolerances::for_scale(bad), Tolerances::default());
    }
    assert!(tol.abs_linear(EPS_GUARD * 0.5) > 0.0);
}

#[test]
fn tolerances_loosened_never_tightens() {
    let tol = Tolerances::for_scale(1.0);
    for k in [0.5f64, 0.0, -3.0, f64::NAN, f64::INFINITY] {
        let loose = tol.loosened(k);
        assert_eq!(loose.linear, tol.linear);
        assert_eq!(loose.residual, tol.residual);
    }
    let loose = tol.loosened(LOOSE_FACTOR);
    assert!(close(loose.linear, tol.linear * LOOSE_FACTOR));
    assert!(close(loose.residual, tol.residual * LOOSE_FACTOR));
    assert_eq!(loose.angular, tol.angular);
    assert_eq!(loose.relative, tol.relative);
    assert_eq!(loose.rank, tol.rank);
}

#[test]
fn quadratic_linear_fallback_and_no_real_roots() {
    let linear = quadratic(0.0, 2.0, -4.0);
    assert_eq!(linear.real.len(), 1);
    assert!(close(linear.real[0], 2.0));

    let tiny_leading = quadratic(TAU_RELATIVE * 0.25, 1.0, -1.0);
    assert_eq!(tiny_leading.real.len(), 1);
    assert!(close(tiny_leading.real[0], 1.0));

    assert!(quadratic(1.0, 0.0, 1.0).real.is_empty());
    assert!(quadratic(f64::NAN, 1.0, 1.0).real.is_empty());
}

#[test]
fn cubic_degenerate_leading_coefficient_falls_back_to_quadratic() {
    let roots = cubic(0.0, 1.0, -3.0, 2.0);
    assert_eq!(roots.real.len(), 2);
    assert!(close(roots.real[0], 1.0));
    assert!(close(roots.real[1], 2.0));
}

#[test]
fn lu_factorization_errors_are_typed() {
    let mut singular = DenseMat::new(2, 2);
    singular.set(0, 0, 1.0);
    singular.set(0, 1, 2.0);
    singular.set(1, 0, 2.0);
    singular.set(1, 1, 4.0);
    assert!(matches!(
        Lu::factor(&singular),
        Err(Error::Numerical { .. })
    ));
    let rectangular = DenseMat::new(2, 3);
    assert!(matches!(
        Lu::factor(&rectangular),
        Err(Error::InvalidModel(_))
    ));
}

#[test]
fn cholesky_errors_are_typed() {
    let mut indefinite = DenseMat::new(2, 2);
    indefinite.set(0, 0, 1.0);
    indefinite.set(0, 1, 2.0);
    indefinite.set(1, 0, 2.0);
    indefinite.set(1, 1, 1.0);
    assert!(matches!(
        Cholesky::factor(&indefinite),
        Err(Error::Numerical { .. })
    ));
    let rectangular = DenseMat::new(2, 3);
    assert!(matches!(
        Cholesky::factor(&rectangular),
        Err(Error::InvalidModel(_))
    ));

    let mut identity = DenseMat::new(2, 2);
    identity.set(0, 0, 1.0);
    identity.set(1, 1, 1.0);
    let factor = Cholesky::factor(&identity).unwrap();
    let mut bad_rhs = [1.0];
    assert!(matches!(
        factor.solve(&mut bad_rhs),
        Err(Error::InvalidModel(_))
    ));
}

#[test]
fn orient2d_exact_predicate_handles_collinear_and_tiny_offsets() {
    let a = Vec2 { x: 0.0, y: 0.0 };
    let b = Vec2 { x: 1.0, y: 0.0 };
    assert_eq!(orient2d_sign(a, b, Vec2 { x: 0.5, y: 0.0 }), Sign::Zero);
    assert_eq!(orient2d_sign(a, b, Vec2 { x: 0.5, y: 1.0e-20 }), Sign::Pos);
    assert_eq!(
        orient2d_sign(
            a,
            b,
            Vec2 {
                x: 0.5,
                y: -1.0e-20
            }
        ),
        Sign::Neg
    );
    assert_eq!(
        orient2d_sign(
            Vec2 { x: 0.0, y: 0.0 },
            Vec2 { x: 1.0, y: 1.0 },
            Vec2 { x: 2.0, y: 2.0 }
        ),
        Sign::Zero
    );
}

#[test]
fn angle_helpers_handle_branch_cut_and_non_finite() {
    assert!(close(wrap_pi(-PI), PI));
    assert!(close(wrap_pi(3.0 * PI), PI));
    assert!(wrap_pi(f64::NAN).is_nan());
    assert!(close(angle_diff(0.01, 2.0 * PI - 0.01), 0.02));
}

#[test]
fn interval_sqrt_handles_negative_and_crossing_zero() {
    let bad = Interval { lo: -4.0, hi: -1.0 }.sqrt();
    assert!(bad.lo.is_nan());
    assert!(bad.hi.is_nan());

    let crossing = Interval { lo: -4.0, hi: 9.0 }.sqrt();
    assert!(close(crossing.lo, 0.0));
    assert!(crossing.hi >= 3.0);
    assert!(close(crossing.hi, 3.0));
}

#[test]
fn expr_division_by_zero_yields_nan() {
    let expr = parse("1/0").unwrap();
    let program = compile(&expr, &ParamTable::default()).unwrap();
    let mut stack = Vec::new();
    let value = eval(&program, &[0.0f64; 0], &mut stack);
    assert!(value.is_nan());
}

#[test]
fn expr_parse_errors_are_typed() {
    assert!(matches!(parse("x+1"), Err(Error::InvalidModel(_))));
    assert!(matches!(parse("x=1"), Err(Error::InvalidModel(_))));
    assert!(matches!(parse("1+"), Err(Error::InvalidModel(_))));
}

#[test]
fn expr_cycle_returns_typed_error() {
    let mut table = ParamTable::default();
    let a = free_param(&mut table, "a", 1.0, Dim::default());
    let b = free_param(&mut table, "b", 1.0, Dim::default());
    let expr_a = Expr::Binary(
        BinOp::Add,
        Box::new(Expr::Param(b)),
        Box::new(Expr::Const(1.0)),
    );
    let expr_b = Expr::Binary(
        BinOp::Add,
        Box::new(Expr::Param(a)),
        Box::new(Expr::Const(1.0)),
    );
    let prog_a = compile(&expr_a, &table).unwrap();
    let prog_b = compile(&expr_b, &table).unwrap();
    table.params.get_mut(a).unwrap().expr = Some(prog_a);
    table.params.get_mut(b).unwrap().expr = Some(prog_b);
    assert!(matches!(table.evaluate_all(), Err(Error::ExprCycle(_))));
}

#[test]
fn expr_dimension_mismatch_is_typed() {
    let mut table = ParamTable::default();
    let len = free_param(
        &mut table,
        "len",
        10.0,
        Dim {
            length: 1,
            angle: 0,
        },
    );
    let ang = free_param(
        &mut table,
        "ang",
        0.5,
        Dim {
            length: 0,
            angle: 1,
        },
    );
    let bad = Expr::Binary(
        BinOp::Add,
        Box::new(Expr::Param(len)),
        Box::new(Expr::Param(ang)),
    );
    assert!(matches!(
        check_dimensions(&bad, &table),
        Err(Error::UnitMismatch)
    ));
    let ok = Expr::Binary(
        BinOp::Add,
        Box::new(Expr::Param(len)),
        Box::new(Expr::Const(5.0)),
    );
    assert_eq!(
        check_dimensions(&ok, &table).unwrap(),
        Dim {
            length: 1,
            angle: 0
        }
    );
}

#[test]
fn budget_and_cancellation_return_typed_errors() {
    let budget = Budget {
        deadline_us: Some(10),
        max_iters: 5,
        max_memory: 0,
    };
    let early = FixedClock(0);
    let late = FixedClock(10);
    assert!(budget.check(&early, 0).is_ok());
    assert!(matches!(budget.check(&late, 0), Err(Error::BudgetExceeded)));
    assert!(matches!(
        budget.check(&early, 5),
        Err(Error::BudgetExceeded)
    ));

    let token = CancellationToken::new();
    let child = token.child();
    assert!(!token.is_cancelled());
    assert!(!child.is_cancelled());
    token.cancel();
    assert!(token.is_cancelled());
    assert!(child.is_cancelled());
}

#[test]
fn arena_stale_ids_are_rejected_after_remove_and_reuse() {
    let mut arena: Arena<u32> = Arena::new();
    let first = arena.insert(10);
    assert_eq!(arena.get(first), Some(&10));
    assert_eq!(arena.remove(first), Some(10));
    assert!(arena.get(first).is_none());
    assert!(!arena.contains(first));
    assert_eq!(arena.remove(first), None);

    let second = arena.insert(20);
    assert_eq!(second.index(), first.index());
    assert!(second.generation() > first.generation());
    assert!(arena.get(first).is_none());
    assert_eq!(arena.get(second), Some(&20));
}
