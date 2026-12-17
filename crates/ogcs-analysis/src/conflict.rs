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
use ogcs_constraints::{Constraint, ConstraintKind, EvalCtx};
use ogcs_core::{Budget, ConstraintId, DetMap, EntityId, Error, Result};
use ogcs_decompose::Subsystem;
use ogcs_model::Model;

use crate::rank::{at_f64, rrqr, Dense, DENSE_LIMIT, EPS_GUARD};

/// Период проверки бюджета. / Budget check period.
/// `MATH.md` §20: `BUDGET_CHECK_EVERY = 16`.
const BUDGET_CHECK_EVERY: u32 = 16;

/// Прямой угол, рад (неявное значение `Perpendicular`). / Right angle, rad.
const HALF_PI: f64 = std::f64::consts::FRAC_PI_2;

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
    // Проверка несовместности — из детерминированно возмущённого состояния:
    // в стационарной точке нелинейной невязки (например, `cos θ` при `θ = 0`)
    // нулевой якобиан даёт ложную независимость столбца `F`.
    // The inconsistency test runs from a deterministically perturbed state: at a
    // stationary point of a nonlinear residual (e.g. `cos θ` at `θ = 0`) the zero
    // Jacobian yields a spurious independence of the `F` column.
    let xp = perturbed_state(ctx);
    let pctx = EvalCtx {
        x: &xp,
        layout: ctx.layout,
        tol: ctx.tol,
        scale: ctx.scale,
    };
    let mut calls: u32 = 0;
    let (bad, res) = inconsistency(&sub.eqs, &pctx, m, b, &mut calls)?;
    report.residual = res;
    if !bad {
        return Ok(report);
    }
    let mut remaining: Vec<ConstraintId> = sub.eqs.clone();
    // Структурные MUS «та же пара — другое значение» (без линейной алгебры).
    // Structural MUS "same pair, different value" (no linear algebra).
    for mus in structural_conflicts(&sub.eqs, ctx, m) {
        remaining.retain(|c| !mus.contains(c));
        report.mus.push(mus);
    }
    loop {
        check_budget(b, calls)?;
        let mus = quickxplain(&remaining, &pctx, m, b, &mut calls)?;
        if mus.is_empty() {
            break;
        }
        let before = remaining.len();
        remaining.retain(|c| !mus.contains(c));
        report.mus.push(mus);
        if remaining.is_empty() || remaining.len() == before {
            break;
        }
        let (still, res2) = inconsistency(&remaining, &pctx, m, b, &mut calls)?;
        report.residual = report.residual.max(res2);
        if !still {
            break;
        }
    }
    Ok(report)
}

/// Детерминированное возмущение состояния для проверки несовместности.
/// A deterministic state perturbation for the inconsistency test.
///
/// # Математика / Math
/// `MATH.md` §12.2: критерий `F ∉ range(J)` локален и в стационарной точке
/// нелинейной невязки (`Perpendicular`: `cos θ` при `θ = 0`) ложен. Сдвиг на
/// долю линейного допуска `ε_lin = τ_lin·s` уводит из вырожденной конфигурации,
/// не меняя геометрию существенно.
/// `MATH.md` §12.2: the criterion `F ∉ range(J)` is local and is false at a
/// stationary point of a nonlinear residual (`Perpendicular`: `cos θ` at `θ = 0`).
/// A shift by a fraction of the linear tolerance `ε_lin = τ_lin·s` leaves the
/// degenerate configuration without materially changing the geometry.
///
/// # Детерминизм / Determinism
/// Псевдослучайность не используется: амплитуда и знак зависят только от индекса.
/// No randomness: magnitude and sign depend on the index only.
fn perturbed_state(ctx: &EvalCtx) -> Vec<f64> {
    let h0 = ctx.tol.abs_linear(ctx.scale);
    let h = if h0.is_finite() && h0 > 0.0 {
        h0
    } else {
        1.0e-9
    };
    let mut out = Vec::with_capacity(ctx.x.len());
    for (i, &v) in ctx.x.iter().enumerate() {
        let k = (i % 7) as f64;
        let sign = if (i / 7) % 2 == 0 { 1.0 } else { -1.0 };
        out.push(v + sign * h * (0.5 + 0.125 * k));
    }
    out
}

/// Значение ограничения на паре сущностей: длина либо угол.
/// The value of a constraint on an entity pair: a length or an angle.
#[derive(Clone, Copy)]
enum PairValue {
    /// Целевая длина (`Distance`, `Coincident` = 0). / Target length (distance, coincidence = 0).
    Distance(f64),
    /// Целевой угол, рад, с точностью до π (`Angle`, `Parallel`, `Perpendicular`).
    /// Target angle, rad, up to π (`Angle`, `Parallel`, `Perpendicular`).
    Angle(f64),
}

/// Явное или неявное значение ограничения пары сущностей.
/// The explicit or implicit value of an entity-pair constraint.
fn pair_value(c: &dyn Constraint) -> Option<PairValue> {
    match c.kind() {
        ConstraintKind::Distance | ConstraintKind::Distance3 => {
            c.dimension().map(PairValue::Distance)
        }
        ConstraintKind::Coincident | ConstraintKind::Coincident3 => Some(PairValue::Distance(0.0)),
        ConstraintKind::Angle | ConstraintKind::Angle3 => c.dimension().map(PairValue::Angle),
        ConstraintKind::Parallel | ConstraintKind::Parallel3 => Some(PairValue::Angle(0.0)),
        ConstraintKind::Perpendicular | ConstraintKind::Perpendicular3 => {
            Some(PairValue::Angle(HALF_PI))
        }
        _ => None,
    }
}

/// Одна ли и та же пара сущностей (без учёта порядка).
/// Whether both constraints act on the same entity pair (order-insensitive).
fn same_pair(a: &dyn Constraint, b: &dyn Constraint) -> bool {
    let ea = a.entities();
    let eb = b.entities();
    if ea.is_empty() || ea.len() != eb.len() {
        return false;
    }
    let mut sa: Vec<EntityId> = ea.to_vec();
    let mut sb: Vec<EntityId> = eb.to_vec();
    sa.sort();
    sb.sort();
    sa == sb
}

/// Противоречат ли два значения на одной паре.
/// Whether two values on the same pair conflict.
fn values_conflict(a: PairValue, b: PairValue, eps_len: f64, eps_ang: f64) -> bool {
    match (a, b) {
        (PairValue::Distance(x), PairValue::Distance(y)) => (x - y).abs() > eps_len,
        (PairValue::Angle(x), PairValue::Angle(y)) => {
            // Углы сравниваются по модулю π: направления прямых не ориентированы
            // для `Parallel`/`Perpendicular` (переворот прямой на π допустим).
            // Angles compare modulo π: line directions are unoriented for
            // `Parallel`/`Perpendicular` (a line reversed by π is the same line).
            let pi = 2.0 * HALF_PI;
            let mut d = (x - y).abs().rem_euclid(pi);
            if d > HALF_PI {
                d = pi - d;
            }
            d > eps_ang
        }
        _ => false,
    }
}

/// Структурные MUS: ограничения одной пары сущностей с разными значениями.
/// Structural MUS: constraints of one entity pair with different values.
///
/// # Математика / Math
/// `MATH.md` §12.2: одна и та же величина не может одновременно равняться
/// двум различным значениям; несовместность видна без линеаризации.
/// `MATH.md` §12.2: the same quantity cannot equal two different values at once;
/// the inconsistency is visible without linearisation.
///
/// # Сложность / Complexity
/// O(n²) на подсистему (обычно n невелико); без рекурсии.
/// O(n²) per subsystem (n is usually small); no recursion.
fn structural_conflicts(cs: &[ConstraintId], ctx: &EvalCtx, m: &Model) -> Vec<Vec<ConstraintId>> {
    let mut out: Vec<Vec<ConstraintId>> = Vec::new();
    let mut used: Vec<bool> = vec![false; cs.len()];
    let eps_len = ctx.tol.abs_residual(ctx.scale).max(EPS_GUARD);
    let eps_ang = ctx.tol.angular.max(EPS_GUARD);
    for (i, &ci) in cs.iter().enumerate() {
        if used.get(i).copied().unwrap_or(true) {
            continue;
        }
        let c1 = match m.constraint(ci) {
            Some(c) => c,
            None => continue,
        };
        let v1 = match pair_value(c1) {
            Some(v) => v,
            None => continue,
        };
        for (j, &cj) in cs.iter().enumerate().skip(i.saturating_add(1)) {
            if used.get(j).copied().unwrap_or(true) {
                continue;
            }
            let c2 = match m.constraint(cj) {
                Some(c) => c,
                None => continue,
            };
            let v2 = match pair_value(c2) {
                Some(v) => v,
                None => continue,
            };
            if same_pair(c1, c2) && values_conflict(v1, v2, eps_len, eps_ang) {
                if let Some(slot) = used.get_mut(i) {
                    *slot = true;
                }
                if let Some(slot) = used.get_mut(j) {
                    *slot = true;
                }
                out.push(vec![ci, cj]);
                break;
            }
        }
    }
    out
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
#[allow(clippy::manual_is_multiple_of)]
fn check_budget(b: &Budget, calls: u32) -> Result<()> {
    // MSRV 1.80: `u32::is_multiple_of` стабилизирован только в 1.87.
    // MSRV 1.80: `u32::is_multiple_of` is only stable since 1.87.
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
    use ogcs_constraints::ConstraintKind;
    use ogcs_core::Tolerances;
    use ogcs_decompose::SubsystemKind;
    use ogcs_geometry::{EntityKind, ParamLayout};

    fn budget_of() -> Budget {
        Budget {
            deadline_us: None,
            max_iters: 1000,
            max_memory: usize::MAX,
        }
    }

    fn ctx_of(m: &Model) -> (ParamLayout, Vec<f64>, Tolerances) {
        let layout = ParamLayout::build(
            m.entity_ids()
                .filter_map(|e| m.entity(e).map(|ent| (e, ent))),
        );
        let x = m.values_in_layout(&layout);
        (layout, x, Tolerances::for_scale(1.0))
    }

    fn sub_of(eqs: Vec<ConstraintId>) -> Subsystem {
        Subsystem {
            id: 0,
            kind: SubsystemKind::Numeric,
            vars: Vec::new(),
            eqs,
            inputs: Vec::new(),
            outputs: Vec::new(),
        }
    }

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

    #[test]
    fn perpendicular_on_parallel_lines_is_not_a_conflict() {
        // Perpendicular на почти параллельных прямых — стационарная точка cos θ:
        // невязка велика, градиент ~ 0; ограничение совместно, MUS быть не должно.
        // Perpendicular on almost parallel lines is a stationary point of cos θ:
        // the residual is large while the gradient vanishes; the constraint is
        // satisfiable and must not yield a MUS.
        let mut m = Model::new();
        let l1 = m
            .add_entity(EntityKind::Line, &[0.0, 0.0, 1.0, 0.0])
            .unwrap();
        let l2 = m
            .add_entity(EntityKind::Line, &[0.0, 0.0, 1.0, 3.0e-9])
            .unwrap();
        let c = m
            .add_constraint(ConstraintKind::Perpendicular, &[l1, l2], &[])
            .unwrap();
        let (layout, x, tol) = ctx_of(&m);
        let ctx = EvalCtx {
            x: &x,
            layout: &layout,
            tol: &tol,
            scale: 1.0,
        };
        let rep = minimal_conflict_set(&sub_of(vec![c]), &ctx, &m, &budget_of()).unwrap();
        assert!(rep.mus.is_empty(), "false conflict: {:?}", rep.mus);
    }

    #[test]
    fn same_pair_different_value_is_structural_mus() {
        // Одна пара точек — два разных расстояния: структурный MUS из двух.
        // One point pair with two different distances: a two-constraint MUS.
        let mut m = Model::new();
        let p1 = m.add_entity(EntityKind::Point, &[0.0, 0.0]).unwrap();
        let p2 = m.add_entity(EntityKind::Point, &[3.0, 0.0]).unwrap();
        let c1 = m
            .add_constraint(ConstraintKind::Distance, &[p1, p2], &[3.0])
            .unwrap();
        let c2 = m
            .add_constraint(ConstraintKind::Distance, &[p1, p2], &[4.0])
            .unwrap();
        let (layout, x, tol) = ctx_of(&m);
        let ctx = EvalCtx {
            x: &x,
            layout: &layout,
            tol: &tol,
            scale: 1.0,
        };
        let rep = minimal_conflict_set(&sub_of(vec![c1, c2]), &ctx, &m, &budget_of()).unwrap();
        assert_eq!(rep.mus, vec![vec![c1, c2]]);
    }

    #[test]
    fn angle_and_perpendicular_on_one_pair_conflict() {
        // Угол 1e-9 рад и перпендикулярность на одной паре прямых.
        // A 1e-9 rad angle and perpendicularity on the same line pair.
        let mut m = Model::new();
        let l1 = m
            .add_entity(EntityKind::Line, &[0.0, 0.0, 1.0, 0.0])
            .unwrap();
        let l2 = m
            .add_entity(EntityKind::Line, &[0.0, 0.0, 1.0, 3.0e-9])
            .unwrap();
        let ca = m
            .add_constraint(ConstraintKind::Angle, &[l1, l2], &[1.0e-9])
            .unwrap();
        let cp = m
            .add_constraint(ConstraintKind::Perpendicular, &[l1, l2], &[])
            .unwrap();
        let (layout, x, tol) = ctx_of(&m);
        let ctx = EvalCtx {
            x: &x,
            layout: &layout,
            tol: &tol,
            scale: 1.0,
        };
        let rep = minimal_conflict_set(&sub_of(vec![ca, cp]), &ctx, &m, &budget_of()).unwrap();
        assert_eq!(rep.mus, vec![vec![ca, cp]]);
    }
}
