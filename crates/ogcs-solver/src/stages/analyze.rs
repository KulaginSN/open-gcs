// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/stages/analyze.rs
// Назначение: структурный анализ всегда, численный — на подозрительных блоках.
// Purpose   : structural analysis always, numerical analysis on suspicious blocks only.
//
// Математика: MATH.md §13 (структурный DOF), §9–§10 (ранг), §12.2 (MUS), §20 (бюджеты)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `entity_statuses` из `ogcs-analysis` требует `DmDecomposition`
// (`ogcs-graph`), который конвейер не получает; статусы строятся здесь же по
// структурному DOF и переопределённой части декомпозиции.
// Assumption: `entity_statuses` from `ogcs-analysis` requires `DmDecomposition`
// (`ogcs-graph`), which the pipeline does not obtain; statuses are built here from the
// structural DOF and the over-determined part of the decomposition.

use ogcs_analysis::{
    block_rank, find_redundant, minimal_conflict_set, scan_degeneracies, structural_dof, Analysis,
    ConflictReport, DofReport, RankInfo,
};
use ogcs_constraints::EvalCtx;
use ogcs_core::{
    Budget, CancellationToken, ConstraintId, DetMap, EntityId, EntityStatus, Error, Result,
    Tolerances,
};
use ogcs_decompose::Decomposition;
use ogcs_geometry::ParamLayout;
use ogcs_model::Model;

use crate::fallback::block_csr;
use crate::pipeline::{check_token, SolveCtx, Stage, StageOutcome};

/// Стадия анализа. / Analysis stage.
pub struct Analyze;

impl Stage for Analyze {
    fn name(&self) -> &'static str {
        "analyze"
    }

    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome> {
        if analysis_present(&ctx.result.analysis) {
            return Ok(StageOutcome::Continue);
        }
        let dec = match ctx.dec.as_ref() {
            Some(d) => d.clone(),
            None => {
                return Ok(StageOutcome::Abort(Error::InvalidModel(
                    "solver: decomposition is missing",
                )))
            }
        };
        let token = CancellationToken::default();
        ctx.result.analysis = analyze_model(
            &ctx.model,
            &ctx.layout,
            &dec,
            &ctx.tol,
            ctx.scale,
            ctx.budget,
            &token,
        )?;
        Ok(StageOutcome::Continue)
    }
}

/// Полный анализ модели. / Full model analysis.
///
/// # Математика / Math
/// `MATH.md` §13: структурный DOF выполняется всегда; `MATH.md` §9: численный ранг
/// только на подозрительных блоках; `MATH.md` §12.2: MUS по локальной несовместности.
/// `MATH.md` §13: structural DOF always; `MATH.md` §9: numerical rank on suspicious
/// blocks only; `MATH.md` §12.2: MUS by local inconsistency.
///
/// # Единицы / Units
/// Невязки немасштабированные; допуски из `Tolerances`.
/// Residuals are unscaled; tolerances come from `Tolerances`.
///
/// # Ошибки / Errors
/// `InvalidModel`, `BudgetExceeded`, `Cancelled`.
///
/// # Сложность / Complexity
/// O(V+E) структурно плюс O(k³) на подозрительных блоках; без рекурсии.
/// O(V+E) structurally plus O(k³) on suspicious blocks; no recursion.
pub(crate) fn analyze_model(
    model: &Model,
    layout: &ParamLayout,
    dec: &Decomposition,
    tol: &Tolerances,
    scale: f64,
    budget: &Budget,
    token: &CancellationToken,
) -> Result<Analysis> {
    let dof = structural_dof(model, layout);
    let mut rank = RankInfo {
        rank: 0,
        deficiency: 0,
        cond_estimate: 1.0,
        dependent_rows: Vec::new(),
    };
    let mut conflicts = ConflictReport {
        mus: Vec::new(),
        residual: 0.0,
    };
    let mut redundant: Vec<ConstraintId> = Vec::new();

    let mut over: DetMap<ConstraintId, ()> = DetMap::new();
    for &cid in dec.over.iter() {
        over.insert(cid, ());
    }

    // Лимит итераций не расходуется на подсистемы: счётчик блоков — не итерации.
    // The iteration limit is not charged per subsystem: a block count is not iterations.
    for sub in dec.subsystems.iter() {
        check_token(token)?;
        let suspicious = !sub.is_square() || sub.eqs.iter().any(|c| over.contains_key(c));
        if !suspicious {
            continue;
        }
        let csr = match block_csr(sub, model, layout, tol, scale) {
            Ok(csr) => csr,
            Err(_) => continue,
        };
        if let Ok(info) = block_rank(&csr, None, tau_rank()) {
            rank.deficiency = rank.deficiency.max(info.deficiency);
            rank.rank = rank.rank.saturating_add(info.rank);
            if info.cond_estimate.is_finite() {
                rank.cond_estimate = rank.cond_estimate.max(info.cond_estimate);
            }
            rank.dependent_rows.extend_from_slice(&info.dependent_rows);
        }
        if let Ok(mut red) = find_redundant(sub, &csr, tau_rank()) {
            redundant.append(&mut red);
        }
        let full = model.values_in_layout(layout);
        let ctx = EvalCtx {
            x: &full,
            layout,
            tol,
            scale,
        };
        if let Ok(mut rep) = minimal_conflict_set(sub, &ctx, model, budget) {
            conflicts.mus.append(&mut rep.mus);
            conflicts.residual = conflicts.residual.max(rep.residual);
        }
    }
    redundant.sort();
    redundant.dedup();

    let degeneracies = scan_degeneracies(model, layout, tol);
    let statuses = statuses_of(model, &dof, &over);

    Ok(Analysis {
        dof,
        rank,
        conflicts,
        redundant,
        degeneracies,
        statuses,
    })
}

/// Статусы сущностей по структурному DOF. / Entity statuses from the structural DOF.
fn statuses_of(
    model: &Model,
    dof: &DofReport,
    over: &DetMap<ConstraintId, ()>,
) -> DetMap<EntityId, EntityStatus> {
    let mut constrained_over: DetMap<EntityId, ()> = DetMap::new();
    for cid in model.constraint_ids() {
        if !over.contains_key(&cid) {
            continue;
        }
        if let Some(c) = model.constraint(cid) {
            for &e in c.entities() {
                constrained_over.insert(e, ());
            }
        }
    }
    let mut out: DetMap<EntityId, EntityStatus> = DetMap::new();
    for e in model.entity_ids() {
        let d = dof.per_entity.get(&e).copied().unwrap_or(0);
        let status = if constrained_over.contains_key(&e) {
            EntityStatus::OverDefined
        } else if d > 0 {
            EntityStatus::UnderDefined
        } else {
            EntityStatus::WellDefined
        };
        out.insert(e, status);
    }
    out
}

/// Порог численного ранга. / Numerical rank threshold.
/// `MATH.md` §20: `TAU_RANK = 1e-12`.
fn tau_rank() -> f64 {
    1e-12
}

/// Признак уже выполненного анализа. / Whether the analysis was already performed.
pub(crate) fn analysis_present(a: &Analysis) -> bool {
    a.dof.total > 0 || a.rank.rank > 0 || !a.statuses.is_empty() || !a.conflicts.mus.is_empty()
}

/// Пустой анализ (для инициализации результата).
/// Empty analysis (for result initialization).
pub(crate) fn empty_analysis() -> Analysis {
    Analysis {
        dof: DofReport {
            total: 0,
            remaining: 0,
            per_entity: DetMap::new(),
            per_sketch: DetMap::new(),
        },
        rank: RankInfo {
            rank: 0,
            deficiency: 0,
            cond_estimate: 1.0,
            dependent_rows: Vec::new(),
        },
        conflicts: ConflictReport {
            mus: Vec::new(),
            residual: 0.0,
        },
        redundant: Vec::new(),
        degeneracies: Vec::new(),
        statuses: DetMap::new(),
    }
}

/// Подсистема подозрительна, если не квадратна или содержит переопределение.
/// A subsystem is suspicious if it is not square or contains over-definition.
#[cfg(test)]
pub(crate) fn is_suspicious(
    sub: &ogcs_decompose::Subsystem,
    over: &DetMap<ConstraintId, ()>,
) -> bool {
    !sub.is_square() || sub.eqs.iter().any(|c| over.contains_key(c))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_analysis_is_not_present() {
        let a = empty_analysis();
        assert!(!analysis_present(&a));
        assert_eq!(a.dof.total, 0);
    }

    #[test]
    fn rank_threshold_matches_math_constant() {
        assert_eq!(tau_rank(), 1e-12);
    }

    #[test]
    fn suspicion_uses_squareness() {
        let sub = ogcs_decompose::Subsystem {
            id: 0,
            kind: ogcs_decompose::SubsystemKind::Numeric,
            vars: Vec::new(),
            eqs: Vec::new(),
            inputs: Vec::new(),
            outputs: Vec::new(),
        };
        let over: DetMap<ConstraintId, ()> = DetMap::new();
        assert!(!is_suspicious(&sub, &over));
    }
}
