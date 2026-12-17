// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : metamorphic/symmetry.rs
// Назначение: метаморфические тесты симметрий: масштаб, порядок, линейность.
// Purpose   : metamorphic symmetry tests: scaling, ordering, linearity.
//
// Математика: MATH.md §1, §8, §9, §15, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3).

use ogcs_core::{Tolerances, TAU_RELATIVE};
use ogcs_geometry::{line_circle, model_scale, BBox};
use ogcs_math::{cubic, quadratic, Cholesky, DenseMat, Vec3};
use ogcs_sparse::{cg, Coo, IterOptions, JacobiPrecond};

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

#[test]
fn abs_linear_tolerance_is_homogeneous_in_scale() {
    let tol = Tolerances::for_scale(1.0);
    let s = 2.5;
    let k = 1000.0;
    assert!(close(tol.abs_linear(k * s), k * tol.abs_linear(s)));
}

#[test]
fn quadratic_roots_negate_when_variable_is_negated() {
    let r1 = quadratic(1.0, -3.0, 2.0);
    let r2 = quadratic(1.0, 3.0, 2.0);
    assert_eq!(r1.real.len(), 2);
    assert_eq!(r2.real.len(), 2);
    assert!(close(r2.real[0], -r1.real[1]));
    assert!(close(r2.real[1], -r1.real[0]));
}

#[test]
fn cubic_roots_negate_when_variable_is_negated() {
    let r1 = cubic(1.0, -6.0, 11.0, -6.0);
    let r2 = cubic(1.0, 6.0, 11.0, 6.0);
    assert_eq!(r1.real.len(), 3);
    assert_eq!(r2.real.len(), 3);
    assert!(close(r2.real[0], -r1.real[2]));
    assert!(close(r2.real[1], -r1.real[1]));
    assert!(close(r2.real[2], -r1.real[0]));
}

#[test]
fn line_circle_result_is_independent_of_line_direction() {
    let line_a = [-4.0, 0.0, 4.0, 0.0];
    let line_b = [4.0, 0.0, -4.0, 0.0];
    let circle = [0.0, 0.0, 2.5];
    let a = line_circle(&line_a, &circle);
    let b = line_circle(&line_b, &circle);
    assert_eq!(a.len(), 2);
    assert_eq!(b.len(), 2);
    for k in 0..2 {
        assert!(close(a[k].x, b[k].x));
        assert!(close(a[k].y, b[k].y));
    }
}

#[test]
fn cholesky_solution_is_linear_in_rhs() {
    let a = spd_dense();
    let b = [1.0, 2.0, 3.0];
    let f = Cholesky::factor(&a).unwrap();
    let mut x1 = b;
    f.solve(&mut x1).unwrap();
    let mut x2 = [2.0 * b[0], 2.0 * b[1], 2.0 * b[2]];
    f.solve(&mut x2).unwrap();
    for k in 0..3 {
        assert!(close(x2[k], 2.0 * x1[k]));
    }
}

#[test]
fn cholesky_solution_invariant_under_system_scaling() {
    let a = spd_dense();
    let b = [1.0, 2.0, 3.0];
    let f1 = Cholesky::factor(&a).unwrap();
    let mut x1 = b;
    f1.solve(&mut x1).unwrap();

    let k = 4.0;
    let mut a_scaled = DenseMat::new(3, 3);
    for r in 0..3 {
        for c in 0..3 {
            a_scaled.set(r, c, k * a.get(r, c));
        }
    }
    let f2 = Cholesky::factor(&a_scaled).unwrap();
    let mut x2 = [k * b[0], k * b[1], k * b[2]];
    f2.solve(&mut x2).unwrap();
    for i in 0..3 {
        assert!(close(x2[i], x1[i]));
    }
}

#[test]
fn bbox_union_is_associative() {
    let b1 = BBox {
        min: Vec3 {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        },
        max: Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        },
    };
    let b2 = BBox {
        min: Vec3 {
            x: -1.0,
            y: -2.0,
            z: -3.0,
        },
        max: Vec3 {
            x: 2.0,
            y: 1.0,
            z: 0.0,
        },
    };
    let b3 = BBox {
        min: Vec3 {
            x: 0.5,
            y: 0.5,
            z: 0.5,
        },
        max: Vec3 {
            x: 4.0,
            y: 4.0,
            z: 4.0,
        },
    };
    let mut left = b1;
    left.union(&b2);
    left.union(&b3);
    let mut right = b2;
    right.union(&b3);
    right.union(&b1);
    assert_eq!(left, right);
}

#[test]
fn model_scale_scales_linearly_with_geometry() {
    let b = BBox {
        min: Vec3 {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        },
        max: Vec3 {
            x: 3.0,
            y: 4.0,
            z: 0.0,
        },
    };
    let k = 7.5;
    let scaled = BBox {
        min: Vec3 {
            x: k * b.min.x,
            y: k * b.min.y,
            z: k * b.min.z,
        },
        max: Vec3 {
            x: k * b.max.x,
            y: k * b.max.y,
            z: k * b.max.z,
        },
    };
    assert!(close(model_scale(&[scaled]), k * model_scale(&[b])));
}

#[test]
fn sparse_cg_solution_invariant_under_positive_scaling() {
    let mut coo = Coo::default();
    let entries = [
        (0usize, 0usize, 4.0),
        (0, 1, 1.0),
        (1, 0, 1.0),
        (1, 1, 3.0),
        (1, 2, 1.0),
        (2, 1, 1.0),
        (2, 2, 4.0),
    ];
    for (i, j, v) in entries {
        coo.push(i, j, v);
    }
    let a = coo.to_csr();
    let x_true = [1.0, -2.0, 0.5];
    let mut b = [0.0; 3];
    a.spmv(&x_true, &mut b);

    let k = 5.0;
    let mut coo_scaled = Coo::default();
    for (i, j, v) in entries {
        coo_scaled.push(i, j, k * v);
    }
    let a_scaled = coo_scaled.to_csr();
    let mut b_scaled = [0.0; 3];
    a_scaled.spmv(&x_true, &mut b_scaled);

    let pre = JacobiPrecond {
        inv_diag: vec![1.0 / (k * 4.0), 1.0 / (k * 3.0), 1.0 / (k * 4.0)],
    };
    let opt = IterOptions {
        tol: 1.0e-12,
        max_iter: 100,
    };
    let mut x = [0.0f64; 3];
    let stats = cg(&a_scaled, &b_scaled, &mut x, &pre, &opt);
    assert!(stats.converged);
    for i in 0..3 {
        assert!(close(x[i], x_true[i]));
    }
}
