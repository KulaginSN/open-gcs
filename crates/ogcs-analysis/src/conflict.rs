// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/conflict.rs
// Назначение: минимальные конфликтные подмножества (MUS) итеративным QuickXplain.
// Purpose   : minimal unsatisfiable subsets (MUS) via iterative QuickXplain.
//
// Математика: MATH.md §9 (ранг RRQR), §12.2 (линеаризация J δ = −F), §20 (BUDGET_CHECK_EVERY)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения:
// 1) Ограничения доступны по идентификатору через `Model::constraint(id)`; `EvalCtx`
//    заморожен и модель не содержит (D-008), поэтому модель передаётся параметром.
// 2) Критерий несовместности локальный: `F ∉ range(J)`, то есть
//    `rank([J | F]) > rank(J)` (§9, §12.2). Полный нелинейный решатель — уровень 5,
//   依赖 запрещена; критерий консервативен и фиксируется как отступление.
// 3) `quickxplain` реализован итеративным deletion-filter (минимальность гарантирована:
//    каждый оставшийся элемент необходим), рекурсия запрещена (AGENTS.md §2).
// Assumptions:
// 1) Constraints are reachable by identifier through `Model::constraint(id)`; `EvalCtx`
//    is frozen and does not hold the model (D-008), so the model is passed explicitly.
// 2) The inconsistency criterion is local: `F ∉ range(J)`, i.e.
//    `rank([J | F]) > rank(J)` (§9, §12.2). A full nonlinear solver is level 5 and
//    the dependency is forbidden; the criterion is conservative and recorded.
// 3) `quickxplain` is an iterative deletion filter (minimality holds: every kept
//    element is necessary); recursion is forbidden (AGENTS.md §2).

use ogcs_autodiff::JacobianBlock;
use ogcs_constraints::EvalCtx;
use ogcs_core::{Budget, ConstraintId, DetMap, Error, Result};
use ogcs_decompose::Subsystem;
use ogcs_model::Model;

use crate::rank::{at_f64, rrqr, Dense, DENSE_LIMIT, EPS_GUARD};

/// Период проверки бюджета. / Budget check period.
/// `MATH.md` §20: `BUDGET_CHECK_EVERY = 16`.
const BUDGET_CHECK_EVERY: u32 = 16;

/// Отчёт о конфликтах. / Conflict report.
///
/// # Математика / Math
/// `MATH.md` §9: несовместность определяется рангом расширенной матрицы.
/// `MATH.md` §9: inconsistency is detected by the rank of the augmented matrix.
///
/// # Единицы / Units
/// `residual` — немасштабированная невязка в единицах длины модели.
/// `residual` is the unscaled residual in model length units.
#[derive(Clone, Debug)]
pub struct ConflictReport {
    /// Минимальные конфликтные подмножества. / Minimal unsatisfiable subsets.
    pub mus: Vec<Vec<ConstraintId>>,
    /// Максимальная немасштабированная невязка. / Maximum unscaled residual.
    pub residual: f64,
}

/// Минимальные конфликтные подмножества подсистемы.
/// Minimal unsatisfiable subsets of a subsystem.
///
/// # Математика / Math
/// `MATH.md` §9, §12.2: локальная несовместность `rank([J|F]) > rank(J)`;
/// минимизация — итеративный deletion-filter (эквивалент QuickXplain по результату).
/// `MATH.md` §9, §12.2: local inconsistency `rank([J|F]) > rank(J)`; minimization
/// is an iterative deletion filter (result-equivalent to QuickXplain).
///
/// # Единицы / Units
/// Невязки немасштабированные. / Residuals are unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — недоступно ограничение или некорректные данные;
/// `BudgetExceeded` — исчерпан лимит проверок или размер плотного блока.
/// `InvalidModel` — a constraint is unavailable or data is malformed;
/// `BudgetExceeded` — the check limit or the dense block size is exceeded.
///
/// # Сложность / Complexity
/// O(n) проверок на одно MUS, каждая — плотный RRQR O(k³), k ≤ DENSE_LIMIT.
/// O(n) tests per MUS, each a dense RRQR O(k³), k ≤ DENSE_LIMIT.
pub fn minimal_conflict_set(
    sub: &Subsystem,
    ctx: &EvalCtx,
    m: &Model,
    b: &Budget,
) -> Result<ConflictReport> {
    let mut report = ConflictReport {
        mus: Vec::new(),
        residual: 0.0,
    };
    if sub.eqs.is_empty() {
        return Ok(report);
    }
    let mut calls: u32 = 0;
    let (bad, res) = inconsistency(&sub.eqs, ctx, m, b, &mut calls)?;
    report.residual = res;
    if !bad {
        return Ok(report);
    }
    let mut remaining: Vec<ConstraintId> = sub.eqs.clone();
    loop {
        check_budget(b, calls)?;
        let mus = quickxplain(&remaining, ctx, m, b, &mut calls)?;
        if mus.is_empty() {
            break;
        }
        let before = remaining.len();
        remaining.retain(|c| !mus.contains(c));
        report.mus.push(mus);
        if remaining.is_empty() || remaining.len() == before {
            break;
        }
        let (still, res2) = inconsistency(&remaining, ctx, m, b, &mut calls)?;
        report.residual = report.residual.max(res2);
        if !still {
            break;
        }
    }
    Ok(report)
}

/// Итеративный QuickXplain: минимальное несводимое подмножество.
/// Iterative QuickXplain: a minimal irreducible subset.
///
/// # Математика / Math
/// Deletion-filter: элемент удаляется, если несовместность сохраняется.
/// Deletion filter: an element is dropped if inconsistency persists.
///
/// # Ошибки / Errors
/// `InvalidModel`, `BudgetExceeded` — как в `minimal_conflict_set`.
/// `InvalidModel`, `BudgetExceeded` — as in `minimal_conflict_set`.
fn quickxplain(
    cs: &[ConstraintId],
    ctx: &EvalCtx,
    m: &Model,
    b: &Budget,
    calls: &mut u32,
) -> Result<Vec<ConstraintId>> {
    quickxplain_impl(cs, ctx, m, b, calls)
}

/// Реализация с общим счётчиком проверок. / Implementation with a shared test counter.
fn quickxplain_impl(
    cs: &[ConstraintId],
    ctx: &EvalCtx,
    m: &Model,
    b: &Budget,
    calls: &mut u32,
) -> Result<Vec<ConstraintId>> {
    let mut kept: Vec<ConstraintId> = cs.to_vec();
    let (bad, _) = inconsistency(&kept, ctx, m, b, calls)?;
    if !bad {
        return Ok(Vec::new());
    }
    let mut i = 0usize;
    while i < kept.len() {
        check_budget(b, *calls)?;
        let removed = kept.remove(i);
        let (still, _) = inconsistency(&kept, ctx, m, b, calls)?;
        if !still {
            kept.insert(i, removed);
            i = i.saturating_add(1);
        }
    }
    Ok(kept)
}

/// Проверка лимита бюджета. / Budget limit check.
///
/// # Математика / Math
/// `MATH.md` §20: `BUDGET_CHECK_EVERY`; время недоступно (нет `Clock` в контракте),
/// соблюдается лимит проверок `Budget::max_iters`.
/// `MATH.md` §20: `BUDGET_CHECK_EVERY`; time is unavailable (no `Clock` in the
/// contract), the `Budget::max_iters` test limit is enforced.
fn check_budget(b: &Budget, calls: u32) -> Result<()> {
    if calls % BUDGET_CHECK_EVERY == 0 && u64::from(calls) >= b.max_iters as u64 {
        return Err(Error::BudgetExceeded);
    }
    Ok(())
}

/// Локальная несовместность подмножества и его невязка.
/// Local inconsistency of a subset and its residual.
fn inconsistency(
    cs: &[ConstraintId],
    ctx: &EvalCtx,
    m: &Model,
    b: &Budget,
    calls: &mut u32,
) -> Result<(bool, f64)> {
    *calls = calls.saturating_add(1);
    check_budget(b, *calls)?;
    if cs.is_empty() {
        return Ok((false, 0.0));
    }
    let (a, f, n_cols) = build_system(cs, ctx, m)?;
    if a.rows.max(n_cols.saturating_add(1)) > DENSE_LIMIT {
        return Err(Error::BudgetExceeded);
    }
    let mut left = a.dup_public();
    let (rank_a, _, _) = rrqr(&mut left, rank_tol(ctx))?;
    let mut aug = Dense::zeros(a.rows, n_cols.saturating_add(1));
    for r in 0..a.rows {
        for c in 0..n_cols {
            aug.set(r, c, a.get(r, c)?)?;
        }
        aug.set(r, n_cols, *at_f64(&f, r)?)?;
    }
    let (rank_aug, _, _) = rrqr(&mut aug, rank_tol(ctx))?;
    let mut max_r = 0.0f64;
    for &x in f.iter() {
        max_r = max_r.max(x.abs());
    }
    Ok((rank_aug > rank_a, max_r))
}

/// Порог ранга из допусков контекста. / Rank threshold from the context tolerances.
///
/// # Математика / Math
/// `MATH.md` §1, §20: `τ_rank` — относительный порог; берётся из `Tolerances`.
/// `MATH.md` §1, §20: `τ_rank` is relative and comes from `Tolerances`.
fn rank_tol(ctx: &EvalCtx) -> f64 {
    let t = ctx.tol.rank_threshold();
    if t.is_finite() && t > 0.0 {
        t
    } else {
        DEFAULT_TAU_RANK
    }
}

/// Значение по умолчанию. / Default value.
/// `MATH.md` §20: `TAU_RANK = 1e-12` — порог ранга относительно σ_max.
const DEFAULT_TAU_RANK: f64 = 1e-12;

/// Сборка линейной системы подмножества. / Assembling the linear system of a subset.
///
/// # Математика / Math
/// `MATH.md` §12.2: `J δ = −F`; строки — невязки ограничений в порядке `cs`.
/// `MATH.md` §12.2: `J δ = −F`; rows are constraint residuals in the order of `cs`.
fn build_system(cs: &[ConstraintId], ctx: &EvalCtx, m: &Model) -> Result<(Dense, Vec<f64>, usize)> {
    let mut col_of: DetMap<ogcs_core::VarId, usize> = DetMap::new();
    let mut rows: Vec<(Vec<usize>, Vec<f64>, Vec<f64>)> = Vec::new();
    let mut n_rows = 0usize;
    let mut jb = JacobianBlock::default();
    for &cid in cs {
        let c = match m.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("analysis: constraint is unavailable")),
        };
        let rc = c.residual_count();
        let mut r = vec![0.0; rc];
        c.residuals(ctx, &mut r)?;
        jb.row0 = n_rows;
        jb.vars.clear();
        jb.values.clear();
        c.jacobian(ctx, &mut jb)?;
        let mut cols: Vec<usize> = Vec::with_capacity(jb.vars.len());
        for &v in jb.vars.iter() {
            let next = col_of.len();
            let idx = match col_of.get(&v) {
                Some(&i) => i,
                None => {
                    col_of.insert(v, next);
                    next
                }
            };
            cols.push(idx);
        }
        let mut vals = Vec::with_capacity(jb.values.len());
        for k in 0..jb.values.len() {
            vals.push(*at_f64(jb.values.as_slice(), k)?);
        }
        rows.push((cols, vals, r));
        n_rows = n_rows.saturating_add(rc);
    }
    let n_cols = col_of.len();
    let mut a = Dense::zeros(n_rows, n_cols);
    let mut f = vec![0.0; n_rows];
    let mut base = 0usize;
    for (cols, vals, r) in rows.iter() {
        let width = cols.len();
        for (k, &res) in r.iter().enumerate() {
            let row = base.saturating_add(k);
            if let Some(slot) = f.get_mut(row) {
                *slot = res;
            }
            if width == 0 {
                continue;
            }
            for (j, &col) in cols.iter().enumerate() {
                let idx = k.saturating_mul(width).saturating_add(j);
                let v = *at_f64(vals, idx)?;
                a.add(row, col, v)?;
            }
        }
        base = base.saturating_add(r.len());
    }
    if !f.iter().all(|x| x.is_finite()) {
        return Err(Error::InvalidModel("analysis: non-finite residual"));
    }
    let _ = EPS_GUARD;
    Ok((a, f, n_cols))
}

/// Публичная копия для внутреннего использования. / Internal public copy helper.
trait DupPublic {
    fn dup_public(&self) -> Dense;
}

impl DupPublic for Dense {
    fn dup_public(&self) -> Dense {
        Dense {
            rows: self.rows,
            cols: self.cols,
            a: self.a.clone(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_guard_stops_at_limit() {
        let b = Budget {
            deadline_us: None,
            max_iters: 16,
            max_memory: usize::MAX,
        };
        assert!(check_budget(&b, 0).is_ok());
        assert!(check_budget(&b, 16).is_err());
    }

    #[test]
    fn empty_report_has_no_conflicts() {
        let r = ConflictReport {
            mus: Vec::new(),
            residual: 0.0,
        };
        assert!(r.mus.is_empty());
        assert_eq!(r.residual, 0.0);
    }
}
