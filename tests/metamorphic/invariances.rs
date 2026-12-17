// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : metamorphic/invariances.rs
// Назначение: метаморфические тесты инвариантности результатов при преобразованиях.
// Purpose   : metamorphic tests of result invariance under transformations.
//
// Математика: MATH.md §7, §8, §11, §15, §16, §18, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3).

use ogcs_autodiff::{Dual, Tape};
use ogcs_core::{Scalar, TAU_RELATIVE};
use ogcs_expr::{compile, eval, parse, simplify, ParamTable};
use ogcs_geometry::{line_circle, winding};
use ogcs_math::{
    cubic, orient2d_sign, quadratic, Cholesky, DenseMat, Interval, Lu, Quat, Rot2, Sign, Vec2, Vec3,
};
use ogcs_sparse::{Coo, Pattern};

/// Относительное сравнение с проектным допуском. / Relative comparison with the project tolerance.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
}

fn eval_expr(expr: &ogcs_expr::Expr) -> f64 {
    let program = compile(expr, &ParamTable::default()).unwrap();
    let mut stack = Vec::new();
    eval(&program, &[0.0f64; 0], &mut stack)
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

#[test]
fn simplify_preserves_expression_value() {
    let expr = parse("2+3*4^2-sin(0.5)+sqrt(9)").unwrap();
    let simplified = simplify(expr.clone());
    let v1 = eval_expr(&expr);
    let v2 = eval_expr(&simplified);
    assert!(close(v1, v2), "before={v1} after={v2}");
}

#[test]
fn quadratic_roots_invariant_under_coefficient_scaling() {
    let r1 = quadratic(1.0, -3.0, 2.0);
    let r2 = quadratic(7.0, -21.0, 14.0);
    assert_eq!(r1.real.len(), 2);
    assert_eq!(r2.real.len(), 2);
    for k in 0..2 {
        assert!(close(r1.real[k], r2.real[k]));
    }
}

#[test]
fn cubic_roots_invariant_under_coefficient_scaling() {
    let r1 = cubic(1.0, -6.0, 11.0, -6.0);
    let r2 = cubic(2.5, -15.0, 27.5, -15.0);
    assert_eq!(r1.real.len(), 3);
    assert_eq!(r2.real.len(), 3);
    for k in 0..3 {
        assert!(close(r1.real[k], r2.real[k]));
    }
}

#[test]
fn orient2d_sign_invariant_under_rigid_motion() {
    let a = Vec2 { x: 0.0, y: 0.0 };
    let b = Vec2 { x: 2.0, y: 1.0 };
    let c = Vec2 { x: 0.5, y: 1.5 };
    let base = orient2d_sign(a, b, c);
    assert_eq!(base, Sign::Pos);

    let rot = Rot2::from_angle(0.7);
    let t = Vec2 {
        x: 1000.0,
        y: -500.0,
    };
    let a2 = rot.apply(a) + t;
    let b2 = rot.apply(b) + t;
    let c2 = rot.apply(c) + t;
    assert_eq!(orient2d_sign(a2, b2, c2), base);
    assert_eq!(orient2d_sign(a2, c2, b2), Sign::Neg);
}

#[test]
fn line_circle_intersections_are_translation_equivariant() {
    let line = [-4.0, 0.0, 4.0, 0.0];
    let circle = [0.0, 0.0, 2.5];
    let base = line_circle(&line, &circle);
    assert_eq!(base.len(), 2);

    let d = Vec2 { x: 100.0, y: -50.0 };
    let line2 = [line[0] + d.x, line[1] + d.y, line[2] + d.x, line[3] + d.y];
    let circle2 = [circle[0] + d.x, circle[1] + d.y, circle[2]];
    let moved = line_circle(&line2, &circle2);
    assert_eq!(moved.len(), 2);
    for k in 0..2 {
        assert!(close(moved[k].x, base[k].x + d.x));
        assert!(close(moved[k].y, base[k].y + d.y));
    }
}

#[test]
fn cholesky_solve_is_equivariant_under_symmetric_permutation() {
    let a = spd_dense();
    let x_true = [1.0, -2.0, 0.5];
    let mut b = [0.0; 3];
    a.mul_vec(&x_true, &mut b);
    let f = Cholesky::factor(&a).unwrap();
    let mut x = b;
    f.solve(&mut x).unwrap();

    let perm = [2usize, 0, 1];
    let mut a_perm = DenseMat::new(3, 3);
    for i in 0..3 {
        for j in 0..3 {
            a_perm.set(i, j, a.get(perm[i], perm[j]));
        }
    }
    let mut b_perm = [0.0; 3];
    for i in 0..3 {
        b_perm[i] = b[perm[i]];
    }
    let f_perm = Cholesky::factor(&a_perm).unwrap();
    f_perm.solve(&mut b_perm).unwrap();
    for i in 0..3 {
        assert!(close(b_perm[i], x[perm[i]]));
    }
}

#[test]
fn lu_determinant_is_invariant_under_transpose() {
    let mut a = DenseMat::new(3, 3);
    for (r, c, v) in [
        (0usize, 0usize, 2.0),
        (0, 1, 1.0),
        (0, 2, 0.0),
        (1, 0, 1.0),
        (1, 1, 3.0),
        (1, 2, 1.0),
        (2, 0, 1.0),
        (2, 1, 0.0),
        (2, 2, 2.0),
    ] {
        a.set(r, c, v);
    }
    let mut at = DenseMat::new(3, 3);
    for r in 0..3 {
        for c in 0..3 {
            at.set(r, c, a.get(c, r));
        }
    }
    let det_a = Lu::factor(&a).unwrap().det();
    let det_at = Lu::factor(&at).unwrap().det();
    assert!(close(det_a, det_at), "det(A)={det_a} det(A^T)={det_at}");
}

#[test]
fn interval_sin_contains_sampled_values() {
    let iv = Interval { lo: 0.2, hi: 1.0 }.sin();
    assert!(iv.lo <= iv.hi);
    for k in 0..=8 {
        let x = 0.2 + 0.8 * (k as f64) / 8.0;
        let v = x.sin();
        assert!(v >= iv.lo - TAU_RELATIVE * (1.0 + iv.lo.abs()));
        assert!(v <= iv.hi + TAU_RELATIVE * (1.0 + iv.hi.abs()));
    }
}

#[test]
fn quaternion_rotation_preserves_vector_norm() {
    let q = Quat::from_axis_angle(
        Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        },
        0.9,
    )
    .normalize();
    let v = Vec3 {
        x: 1.0,
        y: -2.0,
        z: 0.5,
    };
    let r = q.rotate(v);
    assert!(close(r.norm(), v.norm()));
}

#[test]
fn sparse_pattern_hash_is_independent_of_values() {
    let mut coo1 = Coo::default();
    coo1.push(0, 0, 1.0);
    coo1.push(0, 1, 2.0);
    coo1.push(1, 0, 3.0);
    coo1.push(1, 1, 4.0);
    let h1 = Pattern::of(&coo1.to_csr()).hash();

    let mut coo2 = Coo::default();
    coo2.push(0, 0, -7.0);
    coo2.push(0, 1, 0.5);
    coo2.push(1, 0, 9.0);
    coo2.push(1, 1, 100.0);
    let h2 = Pattern::of(&coo2.to_csr()).hash();
    assert_eq!(h1, h2);

    coo2.push(2, 2, 1.0);
    let h3 = Pattern::of(&coo2.to_csr()).hash();
    assert_ne!(h1, h3);
}

#[test]
fn winding_is_invariant_under_rigid_motion_and_cyclic_shift() {
    let square = [
        Vec2 { x: 0.0, y: 0.0 },
        Vec2 { x: 1.0, y: 0.0 },
        Vec2 { x: 1.0, y: 1.0 },
        Vec2 { x: 0.0, y: 1.0 },
    ];
    assert_eq!(winding(&square), Sign::Pos);

    let rot = Rot2::from_angle(1.1);
    let t = Vec2 { x: 50.0, y: -25.0 };
    let moved: Vec<Vec2> = square.iter().map(|p| rot.apply(*p) + t).collect();
    assert_eq!(winding(&moved), Sign::Pos);

    let shifted = [square[1], square[2], square[3], square[0]];
    assert_eq!(winding(&shifted), Sign::Pos);
}

#[test]
fn dual_and_tape_derivatives_agree() {
    let xval = 1.4;
    let x = Dual::<1>::var(xval, 0);
    let f_dual = x.sin() * x * x;
    let analytic = f_dual.d[0];

    let mut tape = Tape::new();
    let tx = tape.var(xval);
    let s = tape.sin(tx);
    let sq = tape.mul(tx, tx);
    let _out = tape.mul(s, sq);
    let mut grad = [0.0f64; 1];
    tape.reverse(1.0, &mut grad);
    assert!(close(grad[0], analytic));

    let mut values = vec![0.0; tape.len()];
    tape.eval(&mut values);
    let value = *values.last().unwrap();
    assert!(close(value, f_dual.v));
}
