// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/stages/verify.rs
// Назначение: независимая проверка немасштабированных невязок и подписи ветви.
// Purpose   : independent verification of unscaled residuals and the branch signature.
//
// Математика: MATH.md §1 (проверка в немасштабированных величинах), §16 (переворот)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_branch::{compute_signature, detect_flip, BranchSignature, Flip};
use ogcs_constraints::EvalCtx;
use ogcs_core::{BitSet, EntityId, Error, Result};
use ogcs_geometry::{Entity, ParamLayout};
use ogcs_model::Model;

use crate::pipeline::SolveCtx;

/// Отчёт независимой проверки. / Independent verification report.
///
/// # Математика / Math
/// `MATH.md` §1: сходимость проверяется в немасштабированных величинах;
/// `MATH.md` §16: переворот — несовпадение подписи «до» и «после».
/// `MATH.md` §1: convergence is checked in unscaled quantities; `MATH.md` §16: a flip
/// is a mismatch of the "before" and "after" signatures.
///
/// # Единицы / Units
/// `max_residual` — немасштабированная невязка в единицах длины модели.
/// `max_residual` is an unscaled residual in model length units.
pub struct VerifyReport {
    /// Максимальная немасштабированная невязка. / Maximum unscaled residual.
    pub max_residual: f64,
    /// Обнаруженные перевороты. / Detected flips.
    pub flips: Vec<Flip>,
    /// Проверка пройдена. / The verification passed.
    pub ok: bool,
}

/// Независимая проверка результата. / Independent verification of the result.
///
/// # Математика / Math
/// `MATH.md` §1: `‖F‖_∞ ≤ ε_res`; `MATH.md` §16: сравнение подписей ветви.
/// `MATH.md` §1: `‖F‖_∞ ≤ ε_res`; `MATH.md` §16: branch signature comparison.
///
/// # Единицы / Units
/// Невязки немасштабированные. / Residuals are unscaled.
///
/// # Ошибки / Errors
/// `InvalidModel` — недоступное ограничение или рассогласование раскладки.
/// `InvalidModel` — an unavailable constraint or a layout mismatch.
///
/// # Сложность / Complexity
/// O(числа ограничений + числа сущностей), без рекурсии.
/// O(number of constraints + entities), no recursion.
pub fn verify(ctx: &SolveCtx) -> Result<VerifyReport> {
    verify_with(ctx, true)
}

/// Проверка с управлением сравнением подписей.
/// Verification with control over signature comparison.
pub(crate) fn verify_with(ctx: &SolveCtx, verify_branches: bool) -> Result<VerifyReport> {
    let model = &ctx.model;
    let eval = EvalCtx {
        x: &ctx.x,
        layout: &ctx.layout,
        tol: &ctx.tol,
        scale: ctx.scale,
    };
    let mut max_residual = 0.0f64;
    let mut buf: Vec<f64> = Vec::new();
    for cid in model.constraint_ids() {
        let c = match model.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("solver: constraint is missing")),
        };
        if c.is_driven() {
            continue;
        }
        let rc = c.residual_count();
        buf.clear();
        buf.resize(rc, 0.0);
        c.residuals(&eval, &mut buf)?;
        for &r in buf.iter() {
            if !r.is_finite() {
                return Err(Error::InvalidModel("solver: non-finite residual"));
            }
            max_residual = max_residual.max(r.abs());
        }
    }

    let after = signature_of(model, &ctx.layout, &ctx.x)?;
    let mut flips = Vec::new();
    if verify_branches {
        if let Some(f) = detect_flip(&ctx.result.signature, &after) {
            flips.push(f);
        }
    }
    let eps = ctx.tol.abs_residual(ctx.scale);
    let ok = max_residual <= eps && flips.is_empty();
    Ok(VerifyReport {
        max_residual,
        flips,
        ok,
    })
}

/// Подпись конфигурации по текущему состоянию.
/// Configuration signature for the current state.
///
/// # Математика / Math
/// `MATH.md` §16: знаки ориентаций и хиральность, инвариантные к жёстким движениям.
/// `MATH.md` §16: orientation signs and chirality, invariant under rigid motions.
///
/// # Ошибки / Errors
/// `InvalidModel` — недоступная сущность или выход диапазона за границы состояния.
/// `InvalidModel` — an unavailable entity or a range outside the state vector.
pub(crate) fn signature_of(
    model: &Model,
    layout: &ParamLayout,
    x: &[f64],
) -> Result<BranchSignature> {
    let mut items: Vec<(EntityId, &dyn Entity, &[f64])> = Vec::new();
    for e in model.entity_ids() {
        let ent = match model.entity(e) {
            Some(ent) => ent,
            None => return Err(Error::InvalidModel("solver: entity is missing")),
        };
        let range = layout.entity_range(e);
        if range.start > range.end || range.end > x.len() {
            return Err(Error::InvalidModel("solver: entity range out of state"));
        }
        let p = match x.get(range.start..range.end) {
            Some(p) => p,
            None => return Err(Error::InvalidModel("solver: entity range out of state")),
        };
        items.push((e, ent, p));
    }
    Ok(compute_signature(items, layout))
}

/// Пустая подпись (для инициализации результата).
/// Empty signature (for result initialization).
pub(crate) fn empty_signature() -> BranchSignature {
    BranchSignature {
        bits: BitSet::with_len(0),
        degenerate: BitSet::with_len(0),
        hash: 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_signature_has_no_bits() {
        let s = empty_signature();
        assert_eq!(s.bits.len(), 0);
        assert_eq!(s.hash, 0);
    }

    #[test]
    fn report_accepts_zero_residual() {
        let r = VerifyReport {
            max_residual: 0.0,
            flips: Vec::new(),
            ok: true,
        };
        assert!(r.ok);
        assert_eq!(r.max_residual, 0.0);
    }
}
