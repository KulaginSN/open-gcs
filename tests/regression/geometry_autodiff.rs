// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : regression/geometry_autodiff.rs
// Назначение: регрессионные тесты вырожденных случаев геометрии, автодифференцирования и разреженной алгебры.
// Purpose   : regression tests for degenerate geometry, autodiff and sparse algebra cases.
//
// Математика: MATH.md §8, §10, §11, §15, §18, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3) — core, math, geometry, autodiff, sparse.

use ogcs_autodiff::Dual;
use ogcs_core::{Error, Scalar, TAU_RELATIVE};
use ogcs_geometry::{circle_circle, line_circle, model_scale, BBox, Line2};
use ogcs_math::Vec2;
use ogcs_sparse::{symbolic, Coo, Pattern};

/// Относительное сравнение с проектным допуском. / Relative comparison with the project tolerance.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
}

fn spd_csr() -> ogcs_sparse::Csr {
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
fn geometry_degenerate_intersections_return_empty_or_tangent() {
    assert!(line_circle(&[0.0, 0.0, 0.0, 0.0], &[0.0, 0.0, 5.0]).is_empty());
    assert!(line_circle(&[-10.0, 10.0, 10.0, 10.0], &[0.0, 0.0, 5.0]).is_empty());
    assert!(circle_circle(&[0.0, 0.0, 5.0], &[0.0, 0.0, 5.0]).is_empty());
    assert!(circle_circle(&[0.0, 0.0, 5.0], &[100.0, 0.0, 5.0]).is_empty());

    let tangent = line_circle(&[-10.0, 5.0, 10.0, 5.0], &[0.0, 0.0, 5.0]);
    assert_eq!(tangent.len(), 1);
    assert!(close(tangent[0].x, 0.0));
    assert!(close(tangent[0].y, 5.0));

    let tangent_circles = circle_circle(&[0.0, 0.0, 5.0], &[10.0, 0.0, 5.0]);
    assert_eq!(tangent_circles.len(), 1);
    assert!(close(tangent_circles[0].x, 5.0));
    assert!(close(tangent_circles[0].y, 0.0));
}

#[test]
fn geometry_line_direction_degenerate_falls_back_to_x() {
    let dir = Line2::dir(&[1.0, 2.0, 1.0, 2.0]);
    assert_eq!(dir, Vec2 { x: 1.0, y: 0.0 });
    let dir = Line2::dir(&[0.0, 0.0, 3.0, 4.0]);
    assert!(close(dir.x, 0.6));
    assert!(close(dir.y, 0.8));
}

#[test]
fn geometry_empty_bbox_has_zero_diagonal_and_unit_scale() {
    let empty = BBox::default();
    assert_eq!(empty.diagonal(), 0.0);
    assert!(close(model_scale(&[]), 1.0));
    assert!(close(model_scale(&[empty]), 1.0));
}

#[test]
fn autodiff_dual_degenerate_operations_have_zero_derivative() {
    let sqrt_zero = Dual::<1>::var(0.0, 0).sqrt();
    assert!(close(sqrt_zero.v, 0.0));
    assert_eq!(sqrt_zero.d[0], 0.0);

    let sqrt_negative = Dual::<1>::var(-1.0, 0).sqrt();
    assert!(sqrt_negative.v.is_nan());
    assert_eq!(sqrt_negative.d[0], 0.0);

    let numerator = Dual::<1>::var(1.0, 0);
    let zero = Dual::<1>::constant(0.0);
    let quotient = numerator / zero;
    assert!(quotient.v.is_infinite());
    assert_eq!(quotient.d[0], 0.0);

    let atan2_zero = Dual::<1>::var(0.0, 0).atan2(Dual::constant(0.0));
    assert_eq!(atan2_zero.d[0], 0.0);
}

#[test]
fn autodiff_tape_reverse_with_wrong_grad_len_leaves_grad_unchanged() {
    let mut tape = ogcs_autodiff::Tape::new();
    let x = tape.var(1.0);
    let y = tape.var(2.0);
    let _out = tape.add(x, y);
    let mut grad = [42.0f64; 1];
    tape.reverse(1.0, &mut grad);
    assert_eq!(grad, [42.0]);
}

#[test]
fn sparse_cholesky_zero_matrix_without_damping_is_numerical_error() {
    let mut coo = Coo::default();
    coo.push(0, 0, 0.0);
    coo.push(1, 1, 0.0);
    let a = coo.to_csr();
    let s = symbolic(&Pattern::of(&a)).unwrap();
    assert!(matches!(s.factor(&a, 0.0), Err(Error::Numerical { .. })));

    let damped = s.factor(&a, 1.0).unwrap();
    let mut b = [2.0, 3.0];
    damped.solve(&mut b);
    assert!(close(b[0], 2.0));
    assert!(close(b[1], 3.0));
}

#[test]
fn sparse_cholesky_negative_damping_is_invalid_model() {
    let a = spd_csr();
    let s = symbolic(&Pattern::of(&a)).unwrap();
    assert!(matches!(s.factor(&a, -1.0), Err(Error::InvalidModel(_))));
}

#[test]
fn sparse_coo_duplicates_are_summed_and_sorted() {
    let mut coo = Coo::default();
    coo.push(1, 0, 2.0);
    coo.push(0, 1, 3.0);
    coo.push(1, 0, 5.0);
    let a = coo.to_csr();
    assert_eq!(a.rows(), 2);
    assert_eq!(a.cols(), 2);
    assert_eq!(a.nnz(), 2);
    let mut y = [0.0; 2];
    a.spmv(&[1.0, 1.0], &mut y);
    assert!(close(y[0], 3.0));
    assert!(close(y[1], 7.0));
}
