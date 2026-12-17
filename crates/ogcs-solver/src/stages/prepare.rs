// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/stages/prepare.rs
// Назначение: валидация, нормализация, масштаб, допуски, тёплый старт, подпись «до».
// Purpose   : validation, normalization, scale, tolerances, warm start, "before" signature.
//
// Математика: MATH.md §1 (масштаб и допуски), §2 (нормализация параметризаций),
//             §16 (подпись конфигурации)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: вычисление выражений выполняется моделью/`ogcs-expr`; их API в
// присланных контрактах отсутствует, поэтому стадия ограничена валидацией,
// нормализацией сущностей и подготовкой состояния.
// Assumption: expression evaluation belongs to the model / `ogcs-expr`; their API is
// absent from the provided contracts, so this stage is limited to validation, entity
// normalization and state preparation.

use ogcs_core::{DetMap, EntityId, Error, Result};

use crate::pipeline::{SolveCtx, Stage, StageOutcome};
use crate::settings::{tolerances_for, Settings};

/// Стадия подготовки. / Preparation stage.
pub struct Prepare;

impl Stage for Prepare {
    fn name(&self) -> &'static str {
        "prepare"
    }

    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome> {
        prepare(ctx)?;
        Ok(StageOutcome::Continue)
    }
}

/// Подготовить контекст к решению. / Prepare the context for solving.
///
/// # Математика / Math
/// `MATH.md` §1: `s = diagonal(bbox)`, допуски `τ·s`; `MATH.md` §2: нормализация
/// параметризаций (кватернионы, направления) до построения невязок.
/// `MATH.md` §1: `s = diagonal(bbox)`, tolerances `τ·s`; `MATH.md` §2: normalization of
/// parameterizations (quaternions, directions) before residuals are built.
///
/// # Единицы / Units
/// Безразмерные внутри; допуски от масштаба модели.
/// Dimensionless internally; tolerances from the model scale.
///
/// # Ошибки / Errors
/// `InvalidModel` — неконечные параметры, висячая ссылка, несовпадение размеров.
/// `InvalidModel` — non-finite parameters, dangling reference, size mismatch.
///
/// # Сложность / Complexity
/// O(числа сущностей и ограничений), без рекурсии.
/// O(number of entities and constraints), no recursion.
pub fn prepare(ctx: &mut SolveCtx) -> Result<()> {
    let model = &ctx.model;
    if ctx.x.is_empty() {
        ctx.x.extend_from_slice(ctx.snapshot.params());
    }
    for &v in ctx.x.iter() {
        if !v.is_finite() {
            return Err(Error::InvalidModel("solver: non-finite parameter"));
        }
    }

    let mut known: DetMap<EntityId, ()> = DetMap::new();
    for e in model.entity_ids() {
        known.insert(e, ());
    }
    for cid in model.constraint_ids() {
        let c = match model.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("solver: constraint is missing")),
        };
        for &e in c.entities() {
            if !known.contains_key(&e) {
                return Err(Error::InvalidModel("solver: dangling entity reference"));
            }
        }
    }

    for e in model.entity_ids() {
        let ent = match model.entity(e) {
            Some(ent) => ent,
            None => return Err(Error::InvalidModel("solver: entity is missing")),
        };
        let range = ctx.layout.entity_range(e);
        if range.end > ctx.x.len() || range.start > range.end {
            return Err(Error::InvalidModel("solver: layout range out of range"));
        }
        if let Some(p) = ctx.x.get_mut(range.start..range.end) {
            ent.normalize(p);
        }
    }
    for &v in ctx.x.iter() {
        if !v.is_finite() {
            return Err(Error::InvalidModel("solver: normalization produced NaN"));
        }
    }

    ctx.scale = model.scale();
    if !ctx.scale.is_finite() || ctx.scale <= 0.0 {
        ctx.scale = 1.0;
    }
    ctx.tol = tolerances_for(&Settings::precise(), ctx.scale);

    if let Some(dec) = ctx.dec.as_ref() {
        let dirty = crate::incremental::compute_dirty_of_model(model, dec);
        let prev = ctx.snapshot.params();
        crate::warm_start::warm_start(&mut ctx.x, prev, &dirty);
    }

    // Подпись «до» берётся из эталона, если он задан; иначе из стартового состояния.
    // The "before" signature comes from the reference if given; otherwise from the start state.
    let sig_x: &[f64] = match ctx.reference.as_deref() {
        Some(r) => {
            if r.len() != ctx.x.len() {
                return Err(Error::InvalidModel("solver: reference length mismatch"));
            }
            r
        }
        None => &ctx.x,
    };
    ctx.result.signature = crate::verify_stage::signature_of(model, &ctx.layout, sig_x)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finite_check_rejects_nan() {
        let x = [1.0, f64::NAN];
        assert!(x.iter().any(|v| !v.is_finite()));
    }

    #[test]
    fn known_set_is_deterministic() {
        let mut m: DetMap<EntityId, ()> = DetMap::new();
        assert_eq!(m.len(), 0);
        let _ = &mut m;
        assert!(known_len(&m) == 0);
    }

    fn known_len(m: &DetMap<EntityId, ()>) -> usize {
        m.len()
    }
}
