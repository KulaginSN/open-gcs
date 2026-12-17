// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : integration/pipeline.rs
// Назначение: сквозные интеграционные сценарии между крейтами workspace.
// Purpose   : end-to-end integration scenarios across workspace crates.
//
// Математика: MATH.md §7, §8, §11, §15, §19, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3).

use core::f64::consts::FRAC_PI_2;
use ogcs_autodiff::Tape;
use ogcs_core::{Arena, EntityTag, ParamId, SolveStatus, TAU_RELATIVE};
use ogcs_diagnostics::{build_report, BlockSummary, Metrics};
use ogcs_expr::{compile, diff, eval, parse, simplify, BinOp, Expr, Func, Param, ParamTable};
use ogcs_geometry::{circle_circle, line_circle, SketchTag, WorkPlane};
use ogcs_math::{Cholesky, DenseMat, Vec2};
use ogcs_sparse::{symbolic, Coo, Pattern};

/// Относительное сравнение с проектным допуском. / Relative comparison with the project tolerance.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
}

fn spd_dense() -> DenseMat {
    let mut a = DenseMat::new(3, 3);
    for (r, c, v) in [
        (0usize, 0usize, 4.0),
        (0, 1, 1.0),
        (1, 0, 1.0),
        (1, 1, 3.0),
        (1, 2, 1.0),
        (2, 1, 1.0),
        (2, 2, 4.0),
    ] {
        a.set(r, c, v);
    }
    a
}

fn spd_sparse() -> ogcs_sparse::Csr {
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

fn eval_at(expr: &Expr, table: &ParamTable, id: ParamId, x: f64) -> f64 {
    let program = compile(expr, table).unwrap();
    let mut values = vec![0.0; id.index() + 1];
    values[id.index()] = x;
    let mut stack = Vec::new();
    eval(&program, &values, &mut stack)
}

#[test]
fn dense_and_sparse_cholesky_agree_on_solution() {
    let x_true = [1.0, -2.0, 0.5];
    let a_dense = spd_dense();
    let mut b_dense = [0.0; 3];
    a_dense.mul_vec(&x_true, &mut b_dense);
    let chol = Cholesky::factor(&a_dense).unwrap();
    chol.solve(&mut b_dense).unwrap();

    let a_sparse = spd_sparse();
    let mut b_sparse = [0.0; 3];
    a_sparse.spmv(&x_true, &mut b_sparse);
    let sym = symbolic(&Pattern::of(&a_sparse)).unwrap();
    let factor = sym.factor(&a_sparse, 0.0).unwrap();
    factor.solve(&mut b_sparse);

    for k in 0..3 {
        assert!(close(b_dense[k], x_true[k]), "dense[{k}]={}", b_dense[k]);
        assert!(close(b_sparse[k], x_true[k]), "sparse[{k}]={}", b_sparse[k]);
    }
}

#[test]
fn expr_parse_compile_eval_matches_direct_math() {
    let expr = parse("2+3*4^2-sin(0.5)").unwrap();
    let program = compile(&expr, &ParamTable::default()).unwrap();
    let mut stack = Vec::new();
    let got = eval(&program, &[0.0f64; 0], &mut stack);
    let expected = 2.0 + 3.0 * 16.0 - 0.5f64.sin();
    assert!(close(got, expected), "got={got} expected={expected}");
}

#[test]
fn expr_symbolic_diff_matches_finite_difference() {
    let mut table = ParamTable::default();
    let x = table.params.insert(Param {
        name: "x".into(),
        value: 1.3,
        expr: None,
        dim: Default::default(),
    });
    let sin_x = Expr::Call(Func::Sin, vec![Expr::Param(x)]);
    let term1 = Expr::Binary(BinOp::Mul, Box::new(sin_x), Box::new(Expr::Param(x)));
    let term2 = Expr::Binary(
        BinOp::Pow,
        Box::new(Expr::Param(x)),
        Box::new(Expr::Const(2.0)),
    );
    let f = Expr::Binary(BinOp::Add, Box::new(term1), Box::new(term2));

    let xval = 1.3;
    let df = simplify(diff(&f, x));
    let analytic = eval_at(&df, &table, x, xval);
    let h = 6.06e-6 * (1.0 + xval.abs());
    let fp = eval_at(&f, &table, x, xval + h);
    let fm = eval_at(&f, &table, x, xval - h);
    let fd = (fp - fm) / (2.0 * h);
    assert!(
        (fd - analytic).abs() <= 1.0e-5 * (1.0 + analytic.abs()),
        "fd={fd} analytic={analytic}"
    );
}

#[test]
fn tape_gradient_matches_finite_difference() {
    let xval = 1.2;
    let yval = 2.5;
    let mut tape = Tape::new();
    let x = tape.var(xval);
    let y = tape.var(yval);
    let xy = tape.mul(x, y);
    let sx = tape.sin(x);
    let sum = tape.add(xy, sx);
    let two = tape.constant(2.0);
    let y_plus_2 = tape.add(y, two);
    let quotient = tape.div(x, y_plus_2);
    let _out = tape.add(sum, quotient);

    let mut grad = [0.0f64; 2];
    tape.reverse(1.0, &mut grad);
    let f = |xv: f64, yv: f64| xv * yv + xv.sin() + xv / (yv + 2.0);
    let hx = 6.06e-6 * (1.0 + xval.abs());
    let hy = 6.06e-6 * (1.0 + yval.abs());
    let gx = (f(xval + hx, yval) - f(xval - hx, yval)) / (2.0 * hx);
    let gy = (f(xval, yval + hy) - f(xval, yval - hy)) / (2.0 * hy);
    assert!((gx - grad[0]).abs() <= 1.0e-5 * (1.0 + gx.abs()));
    assert!((gy - grad[1]).abs() <= 1.0e-5 * (1.0 + gy.abs()));
}

#[test]
fn line_circle_intersections_satisfy_both_equations() {
    let line = [-10.0, 0.0, 10.0, 0.0];
    let circle = [0.0, 0.0, 5.0];
    let pts = line_circle(&line, &circle);
    assert_eq!(pts.len(), 2);
    for p in &pts {
        assert!(close(p.y, 0.0));
        assert!(close(p.x * p.x + p.y * p.y, 25.0));
    }
    assert!(close(pts[0].x, -5.0));
    assert!(close(pts[1].x, 5.0));
}

#[test]
fn circle_circle_intersections_satisfy_both_equations() {
    let a = [0.0, 0.0, 5.0];
    let b = [8.0, 0.0, 5.0];
    let pts = circle_circle(&a, &b);
    assert_eq!(pts.len(), 2);
    for p in &pts {
        assert!(close(p.x * p.x + p.y * p.y, 25.0));
        assert!(close((p.x - 8.0) * (p.x - 8.0) + p.y * p.y, 25.0));
    }
    assert!(close(pts[0].y, -3.0));
    assert!(close(pts[1].y, 3.0));
}

#[test]
fn workplane_roundtrip_is_consistent() {
    let mut entities: Arena<(), EntityTag> = Arena::new();
    let frame = entities.insert(());
    let mut sketches: Arena<(), SketchTag> = Arena::new();
    let sketch = sketches.insert(());
    let wp = WorkPlane { frame, sketch };
    let frame_p = [10.0, 20.0, 30.0, 0.0, 0.0, FRAC_PI_2];
    let p2 = Vec2 { x: 2.0, y: 3.0 };
    let p3 = wp.to_3d(p2, &frame_p);
    assert!(close(p3.x, 7.0));
    assert!(close(p3.y, 22.0));
    assert!(close(p3.z, 30.0));
    let back = wp.to_2d(p3, &frame_p);
    assert!(close(back.x, p2.x));
    assert!(close(back.y, p2.y));
}

#[test]
fn diagnostics_report_and_metrics_are_consistent() {
    let mut a = Metrics {
        iterations: 1,
        cache_hits: 2,
        ..Metrics::default()
    };
    assert!(a.stage_micros.insert("solve", 10).is_none());
    let mut b = Metrics {
        iterations: 3,
        cache_misses: 4,
        ..Metrics::default()
    };
    assert!(b.stage_micros.insert("solve", 20).is_none());
    assert!(b.stage_micros.insert("plan", 5).is_none());
    a.merge(&b);
    assert_eq!(a.iterations, 4);
    assert_eq!(a.cache_hits, 2);
    assert_eq!(a.cache_misses, 4);
    assert_eq!(a.stage_micros.get("solve"), Some(&30));
    assert_eq!(a.stage_micros.get("plan"), Some(&5));

    let blocks = vec![
        BlockSummary {
            id: 2,
            status: SolveStatus::Solved,
            iters: 4,
            residual: 1.0e-9,
        },
        BlockSummary {
            id: 1,
            status: SolveStatus::Diverged,
            iters: 2,
            residual: 0.5,
        },
    ];
    let warnings = vec!["w1".to_string()];
    let r1 = build_report(&blocks, warnings.clone(), &a);
    let r2 = build_report(&blocks, warnings, &a);
    assert_eq!(r1, r2);
    assert_eq!(r1.blocks.len(), 2);
    assert_eq!(r1.blocks[0].id, 1);
    assert_eq!(r1.blocks[1].id, 2);
    assert!(r1.summary.contains("blocks: 2"));
    assert!(r1.summary.contains("iterations: 6"));
    assert!(r1.summary.contains("max_residual: 0.5"));
    assert!(r1.summary.contains("cache_hits: 2"));
    assert!(r1.summary.contains("warnings: 1"));
    assert!(r1.metrics == a);
}
