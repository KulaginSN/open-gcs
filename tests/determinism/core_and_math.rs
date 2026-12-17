// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-tests (уровень 8, тестовый)
// Файл   : determinism/core_and_math.rs
// Назначение: тесты детерминизма ядра и математики — побитовая повторяемость.
// Purpose   : determinism tests for core and math — bitwise repeatability.
//
// Математика: MATH.md §8, §10, §16, §20
// Зависимости: только нижележащие крейты (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use ogcs_core::{hash_bytes, stable_sort_by, DetMap, Tolerances, FIXED_SEED, TAU_LINEAR};
use ogcs_math::{
    compensated_sum, orient2d, orient2d_sign, quadratic, Cholesky, DenseMat, Lu, Vec2,
};

/// Побитовое сравнение двух срезов f64 (только для тестов детерминизма).
/// Bitwise comparison of two f64 slices (determinism tests only).
fn bits_eq(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b.iter())
            .all(|(x, y)| x.to_bits() == y.to_bits())
}

struct Item {
    key: u64,
    tag: u32,
}

#[test]
fn hash_bytes_contract_is_repeatable() {
    assert_eq!(hash_bytes(&[]), FIXED_SEED);
    let data = [1u8, 2, 3, 250];
    let first = hash_bytes(&data);
    let second = hash_bytes(&data);
    assert_eq!(first, second);
    assert_ne!(first, hash_bytes(&[1u8, 2, 4, 250]));
}

#[test]
fn det_map_iterates_in_ascending_key_order() {
    let mut map: DetMap<u32, u32> = DetMap::new();
    assert!(map.insert(7, 70).is_none());
    assert!(map.insert(2, 20).is_none());
    assert!(map.insert(5, 50).is_none());
    let keys: Vec<u32> = map.keys().copied().collect();
    assert_eq!(keys, vec![2u32, 5, 7]);
}

#[test]
fn stable_sort_preserves_tie_order() {
    let mut items = vec![
        Item { key: 4, tag: 0 },
        Item { key: 1, tag: 1 },
        Item { key: 4, tag: 2 },
        Item { key: 1, tag: 3 },
    ];
    stable_sort_by(&mut items, |item| item.key);
    let tags: Vec<u32> = items.iter().map(|item| item.tag).collect();
    assert_eq!(tags, vec![1u32, 3, 0, 2]);
}

#[test]
fn cholesky_factor_and_solve_are_bitwise_repeatable() {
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
    let f1 = Cholesky::factor(&a).unwrap();
    let f2 = Cholesky::factor(&a).unwrap();
    let mut b1 = [1.0f64, 2.0, 3.0];
    let mut b2 = b1;
    f1.solve(&mut b1).unwrap();
    f2.solve(&mut b2).unwrap();
    assert!(bits_eq(&b1, &b2));
}

#[test]
fn lu_factor_and_solve_are_bitwise_repeatable() {
    let mut a = DenseMat::new(3, 3);
    for (r, c, v) in [
        (0usize, 0usize, 2.0),
        (0, 1, 1.0),
        (0, 2, 0.0),
        (1, 0, 1.0),
        (1, 1, 3.0),
        (1, 2, 1.0),
        (2, 0, 0.0),
        (2, 1, 1.0),
        (2, 2, 2.0),
    ] {
        a.set(r, c, v);
    }
    let f1 = Lu::factor(&a).unwrap();
    let f2 = Lu::factor(&a).unwrap();
    let mut b1 = [1.0f64, -2.0, 3.0];
    let mut b2 = b1;
    f1.solve(&mut b1).unwrap();
    f2.solve(&mut b2).unwrap();
    assert!(bits_eq(&b1, &b2));
    assert_eq!(f1.det().to_bits(), f2.det().to_bits());
}

#[test]
fn quadratic_roots_are_bitwise_repeatable() {
    let r1 = quadratic(1.0, -3.0, 2.0);
    let r2 = quadratic(1.0, -3.0, 2.0);
    assert!(bits_eq(r1.real.as_slice(), r2.real.as_slice()));
}

#[test]
fn tolerances_and_abs_thresholds_are_repeatable() {
    let t1 = Tolerances::for_scale(12.5);
    let t2 = Tolerances::for_scale(12.5);
    assert_eq!(t1, t2);
    assert_eq!(t1.abs_linear(12.5).to_bits(), t2.abs_linear(12.5).to_bits());
    assert_eq!(t1.abs_linear(12.5).to_bits(), (TAU_LINEAR * 12.5).to_bits());
}

#[test]
fn orientation_predicates_are_repeatable() {
    let a = Vec2 { x: 0.0, y: 0.0 };
    let b = Vec2 { x: 1.0, y: 0.5 };
    let c = Vec2 { x: 0.25, y: 1.5 };
    let s1 = orient2d_sign(a, b, c);
    let s2 = orient2d_sign(a, b, c);
    assert_eq!(s1, s2);
    assert_eq!(orient2d(a, b, c).to_bits(), orient2d(a, b, c).to_bits());
}

#[test]
fn compensated_sum_is_exact_and_repeatable() {
    let xs = [1.0e16, 1.0, -1.0e16];
    let s1 = compensated_sum(&xs);
    let s2 = compensated_sum(&xs);
    assert_eq!(s1.to_bits(), s2.to_bits());
    assert!((s1 - 1.0).abs() <= ogcs_core::TAU_RELATIVE * (1.0 + s1.abs()));
}
