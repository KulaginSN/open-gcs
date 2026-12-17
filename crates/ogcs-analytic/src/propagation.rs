// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/propagation.rs
// Назначение: распространение известных значений без итераций решателя.
// Purpose   : propagation of known values without solver iterations.
//
// Математика: MATH.md §12.1 (J δ = −F, точный шаг для аффинной невязки),
//             §1 (проверка в немасштабированных величинах), §6 (справочные не входят)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения:
// 1) Ограничения доступны по идентификатору через `Model::constraint(id)`; `EvalCtx`
//    заморожен и модель не содержит (D-008), поэтому модель передаётся параметром.
// 2) Шаг предлагается один раз на ограничение за проход и принимается только если
//    немасштабированная невязка после шага укладывается в допуск — это делает
//    распространение точным для аффинных невязок и безопасным для остальных.
//    Итераций решателя нет; число проходов ограничено числом ограничений.
// 2) One proposal per constraint per pass, accepted only if the unscaled residual
//    afterwards is within tolerance — exact for affine residuals, safe otherwise.
//    There are no solver iterations; the pass count is bounded by the constraint count.

use ogcs_autodiff::JacobianBlock;
use ogcs_constraints::EvalCtx;
use ogcs_core::{ConstraintId, DetMap, Error, Result, SmallVec, VarId};
use ogcs_decompose::Subsystem;
use ogcs_model::Model;

use crate::point_two_distances::EPS_GUARD;

/// Максимальный размер линейного шага распространения.
/// Maximum size of a linear propagation step.
/// Аналитический шаг 1×1 или 2×2 — плотный предел не нужен.
/// The analytic step is 1×1 or 2×2 — no dense limit is required.
const MAX_STEP_VARS: usize = 2;

/// Результат распространения. / Propagation result.
///
/// # Единицы / Units
/// Идентификаторы безразмерны. / Identifiers are dimensionless.
#[derive(Clone, Debug)]
pub struct PropagateResult {
    /// Переменные, получившие значения. / Variables that received values.
    pub assigned: Vec<VarId>,
    /// Ограничения, не удовлетворённые после распространения.
    /// Constraints not satisfied after propagation.
    pub remaining: Vec<ConstraintId>,
}

/// Распространить известные значения по блоку.
/// Propagate known values through a block.
///
/// # Математика / Math
/// `MATH.md` §12.1: `J δ = −F` — для аффинной по неизвестным невязки шаг точен;
/// приём по немасштабированной невязке (`MATH.md` §1, стадия Verify).
/// `MATH.md` §12.1: `J δ = −F` is exact for residuals affine in the unknowns;
/// acceptance uses the unscaled residual (`MATH.md` §1, Verify stage).
///
/// # Единицы / Units
/// Допуск невязки из `Tolerances` и масштаба контекста.
/// Residual tolerance from `Tolerances` and the context scale.
///
/// # Ошибки / Errors
/// `InvalidModel` — недоступное ограничение или рассогласованные размеры;
/// ошибки вычисления невязок/якобиана пробрасываются.
/// `InvalidModel` — an unavailable constraint or size mismatch; residual/Jacobian
/// errors are propagated.
///
/// # Сложность / Complexity
/// O(n_eq²) в худшем случае, без рекурсии и без итераций решателя.
/// O(n_eq²) worst case, no recursion and no solver iterations.
pub fn propagate(
    m: &Model,
    sub: &Subsystem,
    x: &mut [f64],
    ctx: &EvalCtx,
) -> Result<PropagateResult> {
    let mut assigned: Vec<VarId> = Vec::new();
    let mut known: DetMap<VarId, ()> = DetMap::new();
    for &v in &sub.inputs {
        known.insert(v, ());
    }
    for &v in &sub.vars {
        if !sub.outputs.contains(&v) {
            known.insert(v, ());
        }
    }
    let eps_res = ctx.tol.abs_residual(ctx.scale);
    let mut probe: Vec<f64> = x.to_vec();
    let mut jb = JacobianBlock::default();
    let mut r: SmallVec<f64, 4> = SmallVec::new();
    let mut check: SmallVec<f64, 4> = SmallVec::new();
    let mut unknown: SmallVec<(VarId, usize, usize), 2> = SmallVec::new();

    let passes = sub.eqs.len().saturating_add(1);
    for _ in 0..passes {
        let mut progress = false;
        for &cid in &sub.eqs {
            let c = match m.constraint(cid) {
                Some(c) => c,
                None => return Err(Error::InvalidModel("analytic: constraint is unavailable")),
            };
            if c.is_driven() {
                continue;
            }
            let rc = c.residual_count();
            if rc == 0 || rc > MAX_STEP_VARS {
                continue;
            }
            if probe.len() != x.len() {
                return Err(Error::InvalidModel("analytic: state size mismatch"));
            }
            probe.copy_from_slice(x);
            let pctx = EvalCtx {
                x: &probe,
                layout: ctx.layout,
                tol: ctx.tol,
                scale: ctx.scale,
            };
            jb.vars.clear();
            jb.values.clear();
            jb.row0 = 0;
            c.jacobian(&pctx, &mut jb)?;
            let width = jb.vars.len();
            if width == 0 {
                continue;
            }
            unknown.clear();
            for (k, &v) in jb.vars.iter().enumerate() {
                if known.contains_key(&v) || !sub.outputs.contains(&v) {
                    continue;
                }
                let idx = ctx.layout.index_of(v);
                if idx >= x.len() {
                    return Err(Error::InvalidModel("analytic: variable index out of range"));
                }
                unknown.push((v, idx, k));
            }
            if unknown.is_empty() || unknown.len() != rc {
                continue;
            }
            r.clear();
            r.resize(rc, 0.0);
            c.residuals(&pctx, &mut r)?;
            if !r.iter().all(|v| v.is_finite()) {
                continue;
            }
            let mut delta: SmallVec<f64, 2> = SmallVec::new();
            if rc == 1 {
                let pos = match unknown.first() {
                    Some(&(_, _, k)) => k,
                    None => continue,
                };
                let jv = match jb.values.get(pos) {
                    Some(&v) => v,
                    None => continue,
                };
                let r0 = match r.first() {
                    Some(&v) => v,
                    None => continue,
                };
                if !jv.is_finite() || jv.abs() <= EPS_GUARD {
                    continue;
                }
                delta.push(-r0 / jv);
            } else {
                let (_, i0, k0) = match unknown.first() {
                    Some(&t) => t,
                    None => continue,
                };
                let (_, _i1, k1) = match unknown.get(1) {
                    Some(&t) => t,
                    None => continue,
                };
                let a00 = jb_value(&jb, width, 0, k0);
                let a01 = jb_value(&jb, width, 0, k1);
                let a10 = jb_value(&jb, width, 1, k0);
                let a11 = jb_value(&jb, width, 1, k1);
                let det = a00 * a11 - a01 * a10;
                if !det.is_finite() || det.abs() <= EPS_GUARD {
                    continue;
                }
                let r0 = match r.first() {
                    Some(&v) => v,
                    None => continue,
                };
                let r1 = match r.get(1) {
                    Some(&v) => v,
                    None => continue,
                };
                delta.push((-r0 * a11 + r1 * a01) / det);
                delta.push((-r1 * a00 + r0 * a10) / det);
                let _ = i0;
            }
            if !delta.iter().all(|v| v.is_finite()) {
                continue;
            }
            let mut backup: SmallVec<f64, 2> = SmallVec::new();
            for (u, &d) in unknown.iter().zip(delta.iter()) {
                let (_, idx, _) = *u;
                let old = match probe.get(idx) {
                    Some(&v) => v,
                    None => continue,
                };
                backup.push(old);
                if let Some(slot) = probe.get_mut(idx) {
                    *slot = old + d;
                }
            }
            check.clear();
            check.resize(rc, 0.0);
            let vctx = EvalCtx {
                x: &probe,
                layout: ctx.layout,
                tol: ctx.tol,
                scale: ctx.scale,
            };
            c.residuals(&vctx, &mut check)?;
            let mut ok = true;
            for &v in check.iter() {
                if !v.is_finite() || v.abs() > eps_res {
                    ok = false;
                    break;
                }
            }
            if ok {
                for u in unknown.iter() {
                    let (var, idx, _) = *u;
                    let value = match probe.get(idx) {
                        Some(&v) => v,
                        None => continue,
                    };
                    if let Some(slot) = x.get_mut(idx) {
                        *slot = value;
                    }
                    known.insert(var, ());
                    assigned.push(var);
                }
                progress = true;
            } else {
                for (u, &old) in unknown.iter().zip(backup.iter()) {
                    let (_, idx, _) = *u;
                    if let Some(slot) = probe.get_mut(idx) {
                        *slot = old;
                    }
                }
            }
        }
        if !progress {
            break;
        }
    }

    let mut remaining = Vec::new();
    probe.copy_from_slice(x);
    let fctx = EvalCtx {
        x: &probe,
        layout: ctx.layout,
        tol: ctx.tol,
        scale: ctx.scale,
    };
    for &cid in &sub.eqs {
        let c = match m.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("analytic: constraint is unavailable")),
        };
        if c.is_driven() {
            continue;
        }
        let rc = c.residual_count();
        check.clear();
        check.resize(rc, 0.0);
        c.residuals(&fctx, &mut check)?;
        let mut satisfied = true;
        for &v in check.iter() {
            if !v.is_finite() || v.abs() > eps_res {
                satisfied = false;
                break;
            }
        }
        if !satisfied {
            remaining.push(cid);
        }
    }
    Ok(PropagateResult {
        assigned,
        remaining,
    })
}

/// Элемент якобиана (строка `row`, столбец `col`).
/// Jacobian entry (row `row`, column `col`).
fn jb_value(jb: &JacobianBlock, width: usize, row: usize, col: usize) -> f64 {
    if width == 0 {
        return 0.0;
    }
    let idx = row.saturating_mul(width).saturating_add(col);
    match jb.values.get(idx) {
        Some(&v) => v,
        None => 0.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_result_has_no_assignments() {
        let r = PropagateResult {
            assigned: Vec::new(),
            remaining: Vec::new(),
        };
        assert!(r.assigned.is_empty());
        assert!(r.remaining.is_empty());
    }

    #[test]
    fn jacobian_accessor_is_bounds_safe() {
        let jb = JacobianBlock::default();
        assert_eq!(jb_value(&jb, 0, 0, 0), 0.0);
        assert_eq!(jb_value(&jb, 4, 1, 2), 0.0);
    }
}
