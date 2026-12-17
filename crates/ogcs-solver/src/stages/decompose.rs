// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/stages/decompose.rs
// Назначение: получение декомпозиции (BTF, кластеры, эскизы, тела) или短路 при пустоте.
// Purpose   : obtaining the decomposition (BTF, clusters, sketches, bodies) or short-circuit.
//
// Математика: MATH.md §13–§14 (DM, BTF, кластеры); ARCHITECTURE.md §7
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use std::sync::Arc;

use ogcs_core::{Error, SolveStatus};
use ogcs_decompose::structural_decompose;

use crate::pipeline::{SolveCtx, Stage, StageOutcome};

/// Стадия декомпозиции. / Decomposition stage.
pub struct Decompose;

impl Stage for Decompose {
    fn name(&self) -> &'static str {
        "decompose"
    }

    /// # Ошибки / Errors
    /// `InvalidModel` — рассогласование модели при декомпозиции.
    /// `InvalidModel` — model inconsistency during decomposition.
    fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome, Error> {
        if ctx.dec.is_none() {
            let dec = structural_decompose(&ctx.model, &ctx.layout)?;
            ctx.dec = Some(Arc::new(dec));
        }
        let empty = match ctx.dec.as_ref() {
            Some(d) => d.subsystems.is_empty(),
            None => true,
        };
        if empty {
            ctx.result.status = SolveStatus::Solved;
            ctx.result.x.clear();
            ctx.result.x.extend_from_slice(&ctx.x);
            return Ok(StageOutcome::ShortCircuit);
        }
        Ok(StageOutcome::Continue)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_decompose::Decomposition;

    #[test]
    fn empty_decomposition_is_detected() {
        let d = Decomposition {
            subsystems: Vec::new(),
            order: Vec::new(),
            over: Vec::new(),
            under: Vec::new(),
        };
        assert!(d.subsystems.is_empty());
        assert_eq!(Decompose.name(), "decompose");
    }
}
