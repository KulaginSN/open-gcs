// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-testkit (уровень 8)
// Файл   : src/assert.rs
// Назначение: проверки с допусками: невязки, число степеней свободы (плотный
//             FD-якобиан + RRQR), сохранение ветви, побитовый детерминизм.
// Purpose   : tolerance-aware assertions: residuals, degrees of freedom (dense
//             FD Jacobian + RRQR), branch preservation, bitwise determinism.
//
// Математика: MATH.md §1 (допуски), §9 (RRQR, порог ранга), §11 (конечные
//             разности), §16 (подпись ветви), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Провал проверки — `assert!`: это тестовая инфраструктура уровня 8, контракт
//! функций возвращает `()`. В продуктивный код крейт не линкуется.
//! A failed check raises `assert!`: this is level-8 test infrastructure and the
//! contract functions return `()`. The crate is never linked into production.

use crate::fixtures::{param_slice, scale_of, scratch_len, FD_H_REL, TAU_RANK};
use crate::oracle::verify_solution;
use ogcs_branch::BranchSignature;
use ogcs_constraints::EvalCtx;
use ogcs_core::{ConstraintId, EntityId, Error, Result, Tolerances};
use ogcs_model::Model;
use ogcs_solver::SolveResult;

/// Предел числа переменных плотного оракула DOF: сложность `O(n³)` (`MATH.md` §19).
/// Variable cap of the dense DOF oracle: `O(n³)` complexity (`MATH.md` §19).
const DOF_DENSE_COLS: usize = 256;
/// Предел числа строк плотного оракула DOF. / Row cap of the dense DOF oracle.
const DOF_DENSE_ROWS: usize = 1024;

/// Проверяет, что все немасштабированные невязки не превосходят `tol`.
/// Checks that every unscaled residual is at most `tol`.
///
/// # Математика / Math
/// `MATH.md` §1: проверка в немасштабированных величинах; §4–§5: формы невязок.
/// Значение берётся из независимого оракула (`oracle::verify_solution`).
/// `MATH.md` §1: the check is in unscaled quantities; §4–§5: residual forms.
/// The value comes from the independent oracle (`oracle::verify_solution`).
///
/// # Единицы / Units
/// `tol` — абсолютный допуск невязки; вычисляйте как `Tolerances::abs_residual(s)`.
/// `tol` is an absolute residual tolerance; compute it as `Tolerances::abs_residual(s)`.
///
/// # Ошибки / Errors
/// Провал — `assert!` со списком первых нарушителей.
/// Failure raises `assert!` listing the first violators.
///
/// # Вырождения / Degeneracies
/// `NaN` считается нарушением. / `NaN` counts as a violation.
pub fn assert_residuals_below(m: &Model, x: &[f64], tol: f64) {
    let report = verify_solution(m, x, tol);
    assert!(
        report.max_residual <= tol,
        "невязка {:.3e} выше допуска {:.3e} / residual {:.3e} exceeds tolerance {:.3e}",
        report.max_residual,
        tol,
        report.max_residual,
        tol
    );
    assert!(
        report.per_constraint.is_empty(),
        "нарушители допуска (первые 8): {:?} / tolerance violators (first 8): {:?}",
        report.per_constraint.iter().take(8).collect::<Vec<_>>(),
        report.per_constraint.iter().take(8).collect::<Vec<_>>()
    );
}

/// Проверяет число степеней свободы модели по численному рангу якобиана.
/// Checks the model's degrees of freedom via the numerical Jacobian rank.
///
/// # Математика / Math
/// `MATH.md` §11: центральные разности, `h = FD_H_REL·max(1, |x_i|)`;
/// §9: RRQR (Хаусхолдер с выбором столбца), `rank = #{|R_kk| > τ_rank·|R₁₁|}`;
/// `DOF = n_var − rank`. Вектор невязок включает внутренние невязки сущностей.
/// `MATH.md` §11: central differences, `h = FD_H_REL·max(1, |x_i|)`;
/// §9: RRQR (Householder with column pivoting), `rank = #{|R_kk| > τ_rank·|R₁₁|}`;
/// `DOF = n_var − rank`. The residual vector includes entity internal residuals.
///
/// # Единицы / Units
/// `expected` — целое число DOF. / `expected` is an integer DOF count.
///
/// # Ошибки / Errors
/// Провал — `assert!`. Модель больше `DOF_DENSE_COLS` переменных или
/// `DOF_DENSE_ROWS` строк отвергается с сообщением (плотный оракул).
/// Failure raises `assert!`. A model larger than `DOF_DENSE_COLS` variables or
/// `DOF_DENSE_ROWS` rows is rejected with a message (dense oracle).
///
/// # Вырождения / Degeneracies
/// Калибровочные свободы избыточных представлений (`MATH.md` §2, D-014)
/// входят в численный DOF: для бесконечных прямых и плоскостей ожидаемое
/// значение включает их.
/// Gauge freedoms of redundant representations (`MATH.md` §2, D-014) are part
/// of the numerical DOF: for infinite lines and planes the expected value
/// includes them.
///
/// # Сложность / Complexity
/// `O(rows·n²)`; итеративно, буферы переиспользуются.
/// `O(rows·n²)`; iterative, buffers are reused.
pub fn assert_dof(m: &Model, expected: i32) {
    let got = numerical_dof(m);
    assert!(
        got.is_ok(),
        "оракул DOF отказал: {:?} / DOF oracle failed: {:?}",
        got.as_ref().err(),
        got.as_ref().err()
    );
    let Ok(got) = got else { return };
    assert_eq!(got, expected, "DOF модели / model DOF");
}

/// Проверяет, что подпись ветви решения сохранилась.
/// Checks that the solution's branch signature is preserved.
///
/// # Математика / Math
/// `MATH.md` §16: подпись конфигурации — знаки ориентаций, стороны касаний,
/// хиральность; несовпадение означает переворот ветви.
/// `MATH.md` §16: the configuration signature covers orientation signs, tangency
/// sides and chirality; a mismatch means a branch flip.
///
/// # Единицы / Units
/// неприменимо / not applicable.
///
/// # Ошибки / Errors
/// Провал — `assert!`. / Failure raises `assert!`.
///
/// # Вырождения / Degeneracies
/// Сравнение точное, допусков нет. / The comparison is exact, no tolerances.
pub fn assert_branch_preserved(a: &BranchSignature, b: &BranchSignature) {
    assert_eq!(
        a.hash, b.hash,
        "ветвь решения изменилась / the solution branch changed"
    );
}

/// Проверяет побитовое совпадение двух результатов решения.
/// Checks that two solve results are bitwise identical.
///
/// # Математика / Math
/// D-016: результат обязан совпадать побитово при любом числе потоков;
/// `ENGINEERING.md` B4: битовое сравнение допустимо только здесь.
/// D-016: the result must be bitwise identical for any thread count;
/// `ENGINEERING.md` B4: bit comparison is allowed only here.
///
/// # Единицы / Units
/// неприменимо / not applicable.
///
/// # Ошибки / Errors
/// Провал — `assert!` с индексом первого расхождения.
/// Failure raises `assert!` with the first diverging index.
///
/// # Вырождения / Degeneracies
/// `+0.0` и `−0.0` различаются; `NaN` сравнивается по битам.
/// `+0.0` and `−0.0` differ; `NaN` is compared by bits.
pub fn assert_bitwise_deterministic(r1: &SolveResult, r2: &SolveResult) {
    assert_eq!(
        r1.x.len(),
        r2.x.len(),
        "размеры решений различаются / solution sizes differ"
    );
    assert_eq!(
        r1.signature.hash, r2.signature.hash,
        "подписи ветвей различаются / branch signatures differ"
    );
    for (i, (a, b)) in r1.x.iter().zip(r2.x.iter()).enumerate() {
        assert_eq!(
            a.to_bits(),
            b.to_bits(),
            "x[{i}] различается побитово: {a} против {b} / x[{i}] differs bitwise: {a} vs {b}"
        );
    }
}

/// План строк якобиана: порядок строк фиксирован и детерминирован.
/// Jacobian row plan: the row order is fixed and deterministic.
struct RowPlan {
    entities: Vec<EntityId>,
    constraints: Vec<ConstraintId>,
    rows: usize,
}

/// Строит план строк, считая внутренние и внешние невязки.
/// Builds the row plan, counting internal and external residuals.
fn row_plan(m: &Model) -> Result<RowPlan> {
    let x = m.params();
    let mut entities: Vec<EntityId> = m.entity_ids().collect();
    entities.sort();
    let mut constraints: Vec<ConstraintId> = m.constraint_ids().collect();
    constraints.sort();
    let mut scratch = vec![0.0; scratch_len(m)];
    let mut rows = 0usize;
    for id in &entities {
        let e = m.entity(*id).ok_or(Error::DanglingRef { entity: *id })?;
        let p = param_slice(m, x, *id)?;
        let k = e.internal_residuals(p, &mut scratch);
        rows = rows
            .checked_add(k)
            .ok_or(Error::InvalidModel("testkit: row overflow"))?;
    }
    for id in &constraints {
        let c = m
            .constraint(*id)
            .ok_or(Error::InvalidModel("testkit: dangling constraint"))?;
        rows = rows
            .checked_add(c.residual_count())
            .ok_or(Error::InvalidModel("testkit: row overflow"))?;
    }
    Ok(RowPlan {
        entities,
        constraints,
        rows,
    })
}

/// Вычисляет все невязки в порядке плана; без аллокаций.
/// Evaluates all residuals in plan order; allocation-free.
fn eval_all(
    m: &Model,
    x: &[f64],
    plan: &RowPlan,
    tol: &Tolerances,
    scale: f64,
    out: &mut [f64],
) -> Result<()> {
    let layout = m.layout();
    let ctx = EvalCtx {
        x,
        layout: &layout,
        tol,
        scale,
    };
    let mut pos = 0usize;
    for id in &plan.entities {
        let e = m.entity(*id).ok_or(Error::DanglingRef { entity: *id })?;
        let p = param_slice(m, x, *id)?;
        let tail = out
            .get_mut(pos..)
            .ok_or(Error::InvalidModel("testkit: residual buffer"))?;
        let k = e.internal_residuals(p, tail);
        pos = pos
            .checked_add(k)
            .ok_or(Error::InvalidModel("testkit: row overflow"))?;
    }
    for id in &plan.constraints {
        let c = m
            .constraint(*id)
            .ok_or(Error::InvalidModel("testkit: dangling constraint"))?;
        let n = c.residual_count();
        let end = pos
            .checked_add(n)
            .ok_or(Error::InvalidModel("testkit: row overflow"))?;
        let slot = out
            .get_mut(pos..end)
            .ok_or(Error::InvalidModel("testkit: residual buffer"))?;
        c.residuals(&ctx, slot)?;
        pos = end;
    }
    Ok(())
}

/// Плотный якобиан центральных разностей (`MATH.md` §11), по столбцам.
/// Dense central-difference Jacobian (`MATH.md` §11), column by column.
fn dense_fd_jacobian(m: &Model) -> Result<(Vec<f64>, usize, usize)> {
    let x = m.params();
    let cols = x.len();
    if cols == 0 {
        return Ok((Vec::new(), 0, 0));
    }
    if cols > DOF_DENSE_COLS {
        return Err(Error::InvalidModel(
            "testkit: too many variables for the DOF oracle",
        ));
    }
    let plan = row_plan(m)?;
    let rows = plan.rows;
    if rows == 0 {
        return Ok((Vec::new(), 0, cols));
    }
    if rows > DOF_DENSE_ROWS {
        return Err(Error::InvalidModel(
            "testkit: too many rows for the DOF oracle",
        ));
    }
    let size = rows
        .checked_mul(cols)
        .ok_or(Error::InvalidModel("testkit: jacobian size overflow"))?;
    let mut j = vec![0.0; size];

    let scale = scale_of(m, x);
    let tol = Tolerances::for_scale(scale);
    // Буферы выделяются один раз, горячий цикл без аллокаций.
    // Buffers are allocated once; the hot loop is allocation-free.
    let mut xp = x.to_vec();
    let mut xm = x.to_vec();
    let mut rp = vec![0.0; rows];
    let mut rm = vec![0.0; rows];

    for c in 0..cols {
        let base = x.get(c).copied().unwrap_or(0.0);
        let h = FD_H_REL * base.abs().max(1.0);
        xp.copy_from_slice(x);
        xm.copy_from_slice(x);
        if let Some(slot) = xp.get_mut(c) {
            *slot += h;
        }
        if let Some(slot) = xm.get_mut(c) {
            *slot -= h;
        }
        eval_all(m, &xp, &plan, &tol, scale, &mut rp)?;
        eval_all(m, &xm, &plan, &tol, scale, &mut rm)?;
        let inv = 1.0 / (2.0 * h);
        for r in 0..rows {
            let (Some(&a), Some(&b)) = (rp.get(r), rm.get(r)) else {
                continue;
            };
            if let Some(slot) = j.get_mut(r.saturating_mul(cols).saturating_add(c)) {
                *slot = (a - b) * inv;
            }
        }
    }
    Ok((j, rows, cols))
}

/// Численный ранг: RRQR Хаусхолдера с выбором столбца (`MATH.md` §9).
/// Numerical rank: Householder RRQR with column pivoting (`MATH.md` §9`).
///
/// Индексы ограничены диапазонами циклов; матрица хранится по строкам.
/// Indices are bounded by the loop ranges; the matrix is row-major.
fn rank_rrqr(a: &mut [f64], rows: usize, cols: usize, tau_rank: f64) -> usize {
    if rows == 0 || cols == 0 {
        return 0;
    }
    let mut norms = vec![0.0; cols];
    for j in 0..cols {
        let mut s = 0.0;
        for i in 0..rows {
            let v = a[i * cols + j];
            s += v * v;
        }
        norms[j] = s;
    }
    let mut v = vec![0.0; rows];
    let mut rank = 0usize;
    let mut r00 = 0.0f64;
    let steps = rows.min(cols);

    for k in 0..steps {
        // Выбор столбца с максимальной остаточной нормой (Businger–Golub).
        // Pick the column with the largest residual norm (Businger–Golub).
        let mut p = k;
        let mut best = -1.0;
        for j in k..cols {
            if norms[j] > best {
                best = norms[j];
                p = j;
            }
        }
        if !(best > 0.0) {
            break;
        }
        if p != k {
            for i in 0..rows {
                a.swap(i * cols + k, i * cols + p);
            }
            norms.swap(k, p);
        }

        let mut alpha = 0.0f64;
        for i in k..rows {
            alpha = alpha.hypot(a[i * cols + k]);
        }
        if !(alpha > crate::fixtures::EPS_GUARD) {
            break;
        }
        let x0 = a[k * cols + k];
        let sign = if x0 >= 0.0 { 1.0 } else { -1.0 };
        let beta = -sign * alpha;

        for i in k..rows {
            v[i] = a[i * cols + k];
        }
        v[k] = x0 - beta;
        let mut vv = 0.0;
        for i in k..rows {
            vv += v[i] * v[i];
        }
        if !(vv > crate::fixtures::EPS_GUARD) {
            break;
        }
        for j in (k + 1)..cols {
            let mut s = 0.0;
            for i in k..rows {
                s += v[i] * a[i * cols + j];
            }
            let f = 2.0 * s / vv;
            for i in k..rows {
                a[i * cols + j] -= f * v[i];
            }
        }
        a[k * cols + k] = beta;
        for i in (k + 1)..rows {
            a[i * cols + k] = 0.0;
        }
        if k == 0 {
            r00 = beta.abs();
        }
        if beta.abs() > tau_rank * r00 {
            rank += 1;
        } else {
            break;
        }
        for j in (k + 1)..cols {
            let mut s = 0.0;
            for i in (k + 1)..rows {
                let t = a[i * cols + j];
                s += t * t;
            }
            norms[j] = s;
        }
    }
    rank
}

/// Численный DOF модели: `n_var − rank(J)`.
/// Numerical model DOF: `n_var − rank(J)`.
fn numerical_dof(m: &Model) -> Result<i32> {
    let (mut a, rows, cols) = dense_fd_jacobian(m)?;
    if cols == 0 {
        return Ok(0);
    }
    let rank = if rows == 0 {
        0
    } else {
        rank_rrqr(&mut a, rows, cols, TAU_RANK)
    };
    let dof = cols.saturating_sub(rank);
    i32::try_from(dof).map_err(|_| Error::InvalidModel("testkit: dof overflow"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixtures::{add_point, distance, redundant_parallel, triangle_345};
    use ogcs_math::Vec2;

    #[test]
    fn dof_of_empty_model_is_zero() {
        let m = Model::new();
        assert_dof(&m, 0);
    }

    #[test]
    fn dof_of_two_free_points_is_four() {
        let mut m = Model::new();
        add_point(&mut m, Vec2::new(0.0, 0.0));
        add_point(&mut m, Vec2::new(3.0, 4.0));
        assert_dof(&m, 4);
    }

    #[test]
    fn dof_of_distance_pair_is_three() {
        let mut m = Model::new();
        let a = add_point(&mut m, Vec2::new(0.0, 0.0));
        let b = add_point(&mut m, Vec2::new(3.0, 4.0));
        distance(&mut m, a, b, 5.0);
        assert_dof(&m, 3);
    }

    #[test]
    fn dof_detects_hidden_redundancy() {
        assert_dof(&redundant_parallel(), 7);
    }

    #[test]
    fn residuals_below_accepts_consistent_fixture() {
        let m = triangle_345();
        let x = m.params().to_vec();
        assert_residuals_below(&m, &x, 1e-9);
    }

    #[test]
    fn residuals_below_rejects_broken_solution() {
        let m = triangle_345();
        let mut x = m.params().to_vec();
        if let Some(v) = x.last_mut() {
            *v += 0.5;
        }
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            assert_residuals_below(&m, &x, 1e-9);
        }));
        assert!(caught.is_err());
    }

    #[test]
    fn rank_of_duplicate_rows_is_one() {
        // Две одинаковые строки и одна независимая. / Two equal rows and one independent.
        let mut a = vec![1.0, 2.0, 1.0, 2.0, 0.0, 5.0];
        let rank = rank_rrqr(&mut a, 3, 2, TAU_RANK);
        assert_eq!(rank, 2);

        let mut b = vec![1.0, 2.0, 2.0, 4.0];
        let rank_b = rank_rrqr(&mut b, 2, 2, TAU_RANK);
        assert_eq!(rank_b, 1);
    }

    #[test]
    fn rank_of_empty_matrix_is_zero() {
        let mut a: Vec<f64> = Vec::new();
        assert_eq!(rank_rrqr(&mut a, 0, 0, TAU_RANK), 0);
    }

    #[test]
    fn oversized_model_is_rejected_by_dof_oracle() {
        let mut m = Model::new();
        for i in 0..(DOF_DENSE_COLS + 1) {
            add_point(&mut m, Vec2::new(i as f64, 0.0));
        }
        assert!(numerical_dof(&m).is_err());
    }
}
