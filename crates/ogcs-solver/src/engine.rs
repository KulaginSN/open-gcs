// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/engine.rs
// Назначение: точка входа решателя, кэши и запуск конвейера.
// Purpose   : solver entry point, caches and pipeline launch.
//
// Математика: MATH.md §1 (масштаб и допуски), §19 (бюджеты); ARCHITECTURE.md §7, §9
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// ДОПУЩЕНИЯ О ВНЕШНЕМ API (запрос владельцам; контракты нижних уровней не присланы):
// ASSUMPTIONS ON THE EXTERNAL API (request to owners; lower contracts not provided):
//   Snapshot::{model() -> &Model, params() -> &[f64], layout() -> &ParamLayout}
//   ParamLayout: Clone; VarLayout::{index_of, entity_range}
//   Model::{entity_ids, constraint_ids, constraint, entity, vars_of, params, params_mut, scale}
//   ChangeSet::{is_empty, entities, constraints, structure_changed}
//   CancellationToken: Clone + Default + {is_cancelled, cancel}
//   Tolerances: Clone + {for_scale, abs_residual, abs_linear}
//   SolveStatus::{Solved, PartiallySolved, Timeout}
//   BitSet::{new, len, set, contains}; DetMap::{new, insert, get, contains_key, iter, len}
//   VarId::index(); ID-типы Copy + Ord
//   Coo::{new, push, clear, to_csr}; Pattern::from_coo; SymbolicCache: Default
//   Plan::{waves() -> &[Vec<u32>], blocks() -> &[BlockInfo]}; BlockInfo{id, method}
//   Method: Clone; PlanCache: Default + update(cs, m, dec, a) -> Result<Arc<Plan>>
//   ogcs_planner::build_plan(m, dec, a) -> Result<Plan>
//   SolveStats: Default + {status, residual_norm}; Workspace: Default; LmOptions: Default
//   ogcs_numeric::levenberg_marquardt(&P, &mut [f64], &mut Workspace, &LmOptions, &Budget)
//   Metrics: Default + merge(&mut self, &Metrics)
//   Model, Tolerances, Budget, CancellationToken, Settings, Subsystem, BlockInfo: Sync
//   (необходимо для волн под feature `parallel`).
//   (required for waves under the `parallel` feature).

use std::sync::Arc;

use ogcs_analysis::{Analysis, ConflictReport, DofReport, Explanation, FreeMotion, Suggestion};
use ogcs_core::{Budget, CancellationToken, ConstraintId, Result, SolveStatus, Tolerances};
use ogcs_decompose::{structural_decompose, Decomposition, DecompositionCache};
use ogcs_diagnostics::Metrics;
use ogcs_geometry::ParamLayout;
use ogcs_model::{ChangeSet, Model, ModelEvent, Snapshot};
use ogcs_planner::PlanCache;
use ogcs_sparse::{Coo, Csr, SymbolicCache};

use crate::pipeline::{check_token, Pipeline, SolveCtx};
use crate::result::SolveResult;
use crate::settings::{tolerances_for, Settings};

/// Кэши решателя. / Solver caches.
///
/// # Математика / Math
/// ARCHITECTURE.md §9: ключи — хеши структуры, не значений.
/// ARCHITECTURE.md §9: keys are structure hashes, not values.
pub struct Caches {
    /// Кэш декомпозиции. / Decomposition cache.
    pub decomposition: DecompositionCache,
    /// Кэш плана. / Plan cache.
    pub plan: PlanCache,
    /// Кэш символьной факторизации. / Symbolic factorization cache.
    pub symbolic: SymbolicCache,
}

impl Default for Caches {
    /// Пустые кэши. / Empty caches.
    fn default() -> Self {
        Self {
            decomposition: DecompositionCache::default(),
            plan: PlanCache::default(),
            symbolic: SymbolicCache::default(),
        }
    }
}

/// Движок решения. / Solution engine.
///
/// # Сложность / Complexity
/// Определяется конвейером; кэши делают повторный проход инкрементальным.
/// Determined by the pipeline; caches make repeated passes incremental.
pub struct Engine {
    caches: Caches,
    settings: Settings,
    token: CancellationToken,
    last_status: SolveStatus,
    /// Эталонное состояние для подписи ветви (`None` — стартовое состояние).
    /// Reference state for the branch signature (`None` — the start state).
    reference: Option<Vec<f64>>,
}

impl Engine {
    /// Новый движок с настройками. / New engine with settings.
    pub fn new(settings: Settings) -> Self {
        Self {
            caches: Caches::default(),
            settings,
            token: CancellationToken::default(),
            last_status: SolveStatus::Solved,
            reference: None,
        }
    }

    /// Задать эталонное состояние для подписи ветви (`None` — сбросить).
    /// Sets the reference state for the branch signature (`None` — clear it).
    pub fn set_reference(&mut self, reference: Option<Vec<f64>>) {
        self.reference = reference;
    }

    /// Решает модель с записью результата обратно в неё.
    /// Solves the model and writes the result back into it.
    ///
    /// # Математика / Math
    /// ARCHITECTURE.md §7: девять стадий; атомарная запись результата (стадия Commit).
    /// ARCHITECTURE.md §7: nine stages; atomic commit of the result (the Commit stage).
    ///
    /// # Единицы / Units
    /// Внутри всё безразмерное; конверсия — на границе API.
    /// Dimensionless internally; conversion happens at the API boundary.
    ///
    /// # Ошибки / Errors
    /// Ошибки снимка, стадий и записи результата.
    /// Snapshot, stage and commit errors.
    pub fn solve(&mut self, model: &mut Model, b: &Budget) -> Result<SolveResult> {
        let snap = model.snapshot();
        let cs = ChangeSet::default();
        let res = self.solve_snapshot(snap, &cs, b)?;
        crate::commit_stage::commit(model, &res)?;
        model.set_statuses(res.analysis.statuses.clone());
        model.push_event(ModelEvent::Solved(res.status));
        Ok(res)
    }

    /// Решить снимок модели. / Solve a model snapshot.
    ///
    /// # Математика / Math
    /// ARCHITECTURE.md §7: девять стадий; `MATH.md` §1: допуски от масштаба модели.
    /// ARCHITECTURE.md §7: nine stages; `MATH.md` §1: tolerances from the model scale.
    ///
    /// # Единицы / Units
    /// Внутри всё безразмерное; конверсия — на границе API.
    /// Dimensionless internally; conversion happens at the API boundary.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — рассогласование снимка; `BudgetExceeded` — исчерпан бюджет;
    /// `Cancelled` — отмена; ошибки стадий пробрасываются.
    /// `InvalidModel` — snapshot mismatch; `BudgetExceeded` — budget exhausted;
    /// `Cancelled` — cancellation; stage errors are propagated.
    pub fn solve_snapshot(
        &mut self,
        snap: Snapshot,
        cs: &ChangeSet,
        b: &Budget,
    ) -> Result<SolveResult> {
        check_token(&self.token)?;
        let model = snap.to_model();
        let layout = snap.layout();
        let scale = model.scale();
        let tol = tolerances_for(&self.settings, scale);
        let mut x = snap.params().to_vec();
        if x.is_empty() {
            self.last_status = SolveStatus::Solved;
            return Ok(SolveResult::empty(SolveStatus::Solved, Vec::new()));
        }

        let dec = self.caches.decomposition.update(cs, &model, &layout)?;
        let analysis = crate::analyze_stage::analyze_model(
            &model,
            &layout,
            &dec,
            &tol,
            scale,
            b,
            &self.token,
        )?;
        let plan = self.caches.plan.update(cs, &model, &dec, &analysis)?;

        let signature = crate::verify_stage::signature_of(&model, &layout, &x)?;
        let dof = analysis.dof.clone();
        let conflicts = conflict_list(&analysis.conflicts);
        let explanation = ogcs_analysis::explain(SolveStatus::Solved, &analysis, "ru");
        let result = SolveResult {
            status: SolveStatus::Solved,
            x: x.clone(),
            blocks: Vec::new(),
            analysis,
            signature,
            metrics: Metrics::default(),
            dof,
            conflicts,
            explanation,
        };

        let mut ctx = SolveCtx {
            snapshot: &snap,
            model,
            layout,
            scale,
            tol,
            x: {
                x.clear();
                x.extend_from_slice(snap.params());
                x
            },
            reference: self.reference.clone(),
            dec: Some(Arc::clone(&dec)),
            plan: Some(plan),
            result,
            budget: b,
        };

        let pipeline = Pipeline::configured(self.settings.clone(), self.token.clone());
        pipeline.run(&mut ctx)?;
        check_token(&self.token)?;
        let mut result = ctx.result;
        result.dof = result.analysis.dof.clone();
        result.conflicts = conflict_list(&result.analysis.conflicts);
        result.explanation = ogcs_analysis::explain(result.status, &result.analysis, "ru");
        self.last_status = result.status;
        Ok(result)
    }

    /// Отмена текущей операции. / Cancels the current operation.
    pub fn cancel(&self) {
        self.token.cancel();
    }

    /// Токен отмены текущего движка. / Cancellation token of this engine.
    pub fn cancel_token(&self) -> CancellationToken {
        self.token.clone()
    }

    /// Доступ к кэшам. / Access to the caches.
    pub fn caches_mut(&mut self) -> &mut Caches {
        &mut self.caches
    }

    /// Структурный DOF модели. / The structural DOF of the model.
    pub fn dof(&self, model: &Model) -> DofReport {
        ogcs_analysis::structural_dof(model, &model.layout())
    }

    /// Конфликты модели (пустой список при отсутствии MUS).
    /// The model conflicts (an empty list when there is no MUS).
    pub fn conflicts(&self, model: &Model) -> Vec<ConflictReport> {
        let a = self.analyze_now(model);
        if a.conflicts.mus.is_empty() {
            Vec::new()
        } else {
            vec![a.conflicts]
        }
    }

    /// Избыточные ограничения модели. / The model's redundant constraints.
    pub fn redundant(&self, model: &Model) -> Vec<ConstraintId> {
        self.analyze_now(model).redundant
    }

    /// Свободные движения недоопределённой части.
    /// Free motions of the under-constrained part.
    pub fn free_motions(&self, model: &Model) -> Vec<FreeMotion> {
        if model.params().is_empty() {
            return Vec::new();
        }
        let layout = model.layout();
        let scale = model.scale();
        let tol = tolerances_for(&self.settings, scale);
        let dec = match structural_decompose(model, &layout) {
            Ok(d) => d,
            Err(_) => return Vec::new(),
        };
        let csr = match full_jacobian(model, &layout, &dec, &tol, scale) {
            Ok(c) => c,
            Err(_) => return Vec::new(),
        };
        ogcs_analysis::free_motions(&csr, &layout, TAU_RANK).unwrap_or_default()
    }

    /// Объяснение результата последнего решения.
    /// The explanation of the last solve outcome.
    pub fn explain(&self, model: &Model) -> Explanation {
        let a = self.analyze_now(model);
        ogcs_analysis::explain(self.last_status, &a, "ru")
    }

    /// Подсказки по доопределению модели.
    /// Suggestions for constraining the model further.
    pub fn suggestions(&self, model: &Model) -> Vec<Suggestion> {
        let a = self.analyze_now(model);
        ogcs_analysis::suggest(model, &a)
    }

    /// Полный анализ модели без записи в кэши (для запросов `&self`).
    /// Full model analysis without cache writes (for `&self` queries).
    fn analyze_now(&self, model: &Model) -> Analysis {
        let layout = model.layout();
        let scale = model.scale();
        let tol = tolerances_for(&self.settings, scale);
        let dec = match structural_decompose(model, &layout) {
            Ok(d) => d,
            Err(_) => return crate::analyze_stage::empty_analysis(),
        };
        let budget = Budget::precise();
        crate::analyze_stage::analyze_model(model, &layout, &dec, &tol, scale, &budget, &self.token)
            .unwrap_or_else(|_| crate::analyze_stage::empty_analysis())
    }
}

/// Порог численного ранга для запросов свободных движений.
/// Numerical rank threshold for free-motion queries.
const TAU_RANK: f64 = 1e-12;

/// Список конфликтов результата (пусто при отсутствии MUS).
/// The conflict list of a result (empty when there is no MUS).
fn conflict_list(c: &ConflictReport) -> Vec<ConflictReport> {
    if c.mus.is_empty() {
        Vec::new()
    } else {
        vec![c.clone()]
    }
}

/// Полный якобиан модели в глобальных колонках раскладки.
/// The full model Jacobian in the layout's global columns.
fn full_jacobian(
    model: &Model,
    layout: &ParamLayout,
    dec: &Decomposition,
    tol: &Tolerances,
    scale: f64,
) -> Result<Csr> {
    let mut coo = Coo::default();
    let mut row0 = 0usize;
    let ncols = layout.total_vars();
    for sub in dec.subsystems.iter() {
        let block = crate::fallback::block_csr(sub, model, layout, tol, scale)?;
        let rows = block.rows();
        for r in 0..rows {
            let start = block.row_ptr.get(r).copied().unwrap_or(0) as usize;
            let end = block.row_ptr.get(r + 1).copied().unwrap_or(0) as usize;
            for k in start..end {
                let local = block.col_idx.get(k).copied().unwrap_or(0) as usize;
                let value = block.vals.get(k).copied().unwrap_or(0.0);
                let Some(&var) = sub.vars.get(local) else {
                    continue;
                };
                let col = layout.index_of(var);
                if col < ncols {
                    coo.push(row0.saturating_add(r), col, value);
                }
            }
        }
        row0 = row0.saturating_add(rows);
    }
    Ok(coo.to_csr())
}

/// Пустая карта статусов (для сборки пустого анализа).
/// Empty status map (for assembling an empty analysis).
#[cfg(test)]
pub(crate) fn empty_statuses() -> ogcs_core::DetMap<ogcs_core::EntityId, ogcs_core::EntityStatus> {
    ogcs_core::DetMap::new()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn engine_exposes_cancel_token() {
        let e = Engine::new(Settings::precise());
        let t = e.cancel_token();
        assert!(!t.is_cancelled());
        t.cancel();
        assert!(e.token.is_cancelled());
    }

    #[test]
    fn caches_start_empty() {
        let mut e = Engine::new(Settings::interactive());
        let c = e.caches_mut();
        assert!(c.plan.get(0).is_none());
        assert!(empty_statuses().is_empty());
    }
}
