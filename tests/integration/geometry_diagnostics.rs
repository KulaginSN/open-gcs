// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : integration/geometry_diagnostics.rs
// Назначение: интеграционные проверки геометрии, ориентаций и диагностики.
// Purpose   : integration checks of geometry, orientations and diagnostics.
//
// Математика: MATH.md §1, §16, §19, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3) — core, math, geometry, diagnostics.

use ogcs_core::{Clock, Tolerances, TAU_LINEAR, TAU_RELATIVE};
use ogcs_diagnostics::{IterEntry, IterationLog, Profiler};
use ogcs_geometry::{model_scale, side_of_line, winding, BBox};
use ogcs_math::{orient2d_sign, Sign, Vec2, Vec3};
use std::cell::Cell;
use std::rc::Rc;

/// Относительное сравнение с проектным допуском. / Relative comparison with the project tolerance.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
}

struct TestClock(Rc<Cell<u64>>);

impl Clock for TestClock {
    fn now_micros(&self) -> u64 {
        self.0.get()
    }
}

#[test]
fn model_scale_and_tolerances_are_consistent() {
    let b1 = BBox {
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
    let b2 = BBox {
        min: Vec3 {
            x: -1.0,
            y: -1.0,
            z: 0.0,
        },
        max: Vec3 {
            x: 1.0,
            y: 1.0,
            z: 0.0,
        },
    };
    let mut all = b1;
    all.union(&b2);
    let expected = all.diagonal();
    let scale = model_scale(&[b1, b2]);
    assert!(close(scale, expected));
    let tol = Tolerances::for_scale(scale);
    assert!(close(tol.abs_linear(scale), TAU_LINEAR * scale));
    assert!(close(model_scale(&[]), 1.0));
}

#[test]
fn side_of_line_matches_orient2d_sign() {
    let a = Vec2 { x: 0.0, y: 0.0 };
    let b = Vec2 { x: 1.0, y: 0.0 };
    let above = Vec2 { x: 0.5, y: 1.0 };
    let below = Vec2 { x: 0.5, y: -1.0 };
    let on = Vec2 { x: 0.5, y: 0.0 };
    assert_eq!(side_of_line(above, a, b), Sign::Pos);
    assert_eq!(side_of_line(above, a, b), orient2d_sign(a, b, above));
    assert_eq!(side_of_line(below, a, b), Sign::Neg);
    assert_eq!(side_of_line(below, a, b), orient2d_sign(a, b, below));
    assert_eq!(side_of_line(on, a, b), Sign::Zero);
    assert_eq!(side_of_line(on, a, b), orient2d_sign(a, b, on));
}

#[test]
fn winding_detects_polygon_orientation() {
    let ccw = [
        Vec2 { x: 0.0, y: 0.0 },
        Vec2 { x: 1.0, y: 0.0 },
        Vec2 { x: 1.0, y: 1.0 },
        Vec2 { x: 0.0, y: 1.0 },
    ];
    assert_eq!(winding(&ccw), Sign::Pos);
    let mut cw = ccw;
    cw.reverse();
    assert_eq!(winding(&cw), Sign::Neg);
    assert_eq!(winding(&ccw[..2]), Sign::Zero);
}

#[test]
fn bbox_union_is_commutative() {
    let b1 = BBox {
        min: Vec3 {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        },
        max: Vec3 {
            x: 2.0,
            y: 3.0,
            z: 4.0,
        },
    };
    let b2 = BBox {
        min: Vec3 {
            x: -1.0,
            y: 5.0,
            z: -2.0,
        },
        max: Vec3 {
            x: 1.0,
            y: 6.0,
            z: 0.5,
        },
    };
    let mut a = b1;
    a.union(&b2);
    let mut b = b2;
    b.union(&b1);
    assert_eq!(a, b);
}

#[test]
fn iteration_log_filters_without_reordering() {
    let entry = |block: u32, iter: u32| IterEntry {
        block,
        iter,
        residual: 1.0,
        lambda: 0.01,
        step: 0.5,
        x_hash: u64::from(block) ^ u64::from(iter),
    };
    let mut log = IterationLog::default();
    log.push(entry(1, 0));
    log.push(entry(2, 0));
    log.push(entry(1, 1));
    let got = log.for_block(1);
    assert_eq!(got.len(), 2);
    assert_eq!(got[0].iter, 0);
    assert_eq!(got[1].iter, 1);
}

#[test]
fn profiler_flamegraph_is_deterministic() {
    let time = Rc::new(Cell::new(0u64));
    let mut profiler = Profiler::new(Box::new(TestClock(Rc::clone(&time))));
    profiler.start("solve");
    time.set(10);
    profiler.start("inner");
    time.set(15);
    profiler.stop("inner");
    time.set(30);
    profiler.stop("solve");
    let first = profiler.flamegraph();
    let second = profiler.flamegraph();
    assert_eq!(first, second);
    assert_eq!(first, "inner 5\nsolve 30\n");
}
