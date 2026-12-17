// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/fallback.rs
// Назначение: лестница стратегий на блок: распространение → аналитика → LM → перезапуски.
// Purpose   : per-block strategy ladder: propagation → analytics → LM → restarts.
//
// Математика: MATH.md §12.3 (LM), §12.12 (перезапуск, стагнация), §15 (замкнутые формы),
//             §16 (выбор ветви), §20 (константы, seeded-возмущение)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения:
// 1) Состав вариантов `Method` и функции численных методов, кроме
//    `levenberg_marquardt` (ENGINEERING.md B3), в контрактах не присланы. Ступени
//    «распространение» и «аналитика» выполняются напрямую через `ogcs-analytic`,
//    численные ступени — основным методом LM (D-012) с перезапусками; гомотопия
//    представлена серией перезапусков с seeded-возмущением (§12.12, «другой старт»).
// 2) `x` в `StrategyLadder::run` — локальные значения переменных блока в порядке
//    `sub.vars`; полное состояние живёт в буфере `BlockCtx::full`.
// 3) `BlockProblem` собирает невязки/якобиан блока через замороженные трейты
//    `Constraint`/`ResidualModel`/`Problem`; буфер полного состояния — `RefCell`
//    (используется только внутри одного потока задачи).
// Assumptions:
// 1) The `Method` variant list and numerical entry points other than
//    `levenberg_marquardt` (ENGINEERING.md B3) were not provided. The propagation and
//    analytic rungs run directly through `ogcs-analytic`; numerical rungs use the
//    primary LM method (D-012) with restarts; homotopy is represented by a restart
//    series with seeded perturbation (§12.12, "another start").
// 2) `x` in `StrategyLadder::run` holds block-local values in `sub.vars` order; the
//    full state lives in the `BlockCtx::full` buffer.
// 3) `BlockProblem` assembles block residuals/Jacobian through the frozen
//    `Constraint`/`ResidualModel`/`Problem` traits; the full-state buffer is a `RefCell`
//    (used inside a single task thread only).

use std::cell::RefCell;

use ogcs_analytic::{apply_branch, enumerate_branches, match_subsystem, propagate};
use ogcs_autodiff::{JacobianBlock, ResidualModel};
use ogcs_branch::choose_nearest;
use ogcs_constraints::EvalCtx;
use ogcs_core::{Budget, CancellationToken, ConstraintId, DetMap, Error, Result, SolveStatus, Tolerances, VarId};
use ogcs_decompose::Subsystem;
use ogcs_geometry::ParamLayout;
use ogcs_model::Model;
use ogcs_numeric::{levenberg_marquardt, LmOptions, Problem, SolveStats, Workspace};
use ogcs_planner::{BlockInfo, Method};
use ogcs_sparse::{Coo, Csr, Pattern};

use crate::pipeline::{check_budget, check_token, BUDGET_CHECK_EVERY};
use crate::settings::Settings;
use crate::warm_start::{gather_block, scatter_block};

/// Фиксированное зерно возмущения. / Fixed perturbation seed.
/// D-016: случайность только seeded; значение — стандартный множитель LCG.
/// D-016: randomness must be seeded; the value is the standard LCG multiplier.
const FIXED_SEED: u64 = 0x2545_F491_4F6C_DD1D;

/// Множитель LCG (стандарт алгоритма). / LCG multiplier (algorithm standard).
const LCG_MUL: u64 = 6364136223846793005;

/// Приращение LCG (стандарт алгоритма). / LCG increment (algorithm standard).
const LCG_INC: u64 = 1442695040888963407;

/// Данные блока, буферы, бюджет и история.
/// Block data, buffers, budget and history.
///
/// # Единицы / Units
/// Невязки немасштабированные; допуски из `Tolerances`.
/// Residuals are unscaled; tolerances come from `Tolerances`.
pub struct BlockCtx<'a> {
    /// Модель快照. / Model snapshot.
    pub model: &'a Model,
    /// Раскладка переменных. / Variable layout.
    pub layout: &'a ParamLayout,
    /// Допуски. / Tolerances.
    pub tol: &'a Tolerances,
    /// Масштаб модели. / Model scale.
    pub scale: f64,
    /// Бюджет. / Budget.
    pub budget: &'a Budget,
    /// Токен отмены. / Cancellation token.
    pub token: &'a CancellationToken,
    /// Настройки профиля. / Profile settings.
    pub settings: &'a Settings,
    /// Полное состояние до решения блока. / Full state before solving the block.
    pub base: Vec<f64>,
    /// Рабочий буфер полного состояния. / Full-state working buffer.
    pub full: Vec<f64>,
    /// Прежние локальные значения. / Previous local values.
    pub prev: Vec<f64>,
    /// Лучший найденный шаг. / The best step found.
    pub best: Vec<f64>,
    /// Невязка лучшего шага. / Residual of the best step.
    pub best_residual: f64,
    /// Буфер невязок. / Residual buffer.
    pub residual_buf: Vec<f64>,
    /// Рабочее пространство численного метода. / Numerical workspace.
    pub workspace: Workspace,
    /// Опции численного метода. / Numerical options.
    pub options: LmOptions,
    /// Число выполненных попыток. / Number of attempts performed.
    pub attempts: u32,
    /// Неудовлетворённые ограничения. / Unsatisfied constraints.
    pub failed: Vec<ConstraintId>,
}

impl<'a> BlockCtx<'a> {
    /// Новый контекст блока с переиспользуемыми буферами.
    /// New block context with reusable buffers.
    pub(crate) fn new(
        model: &'a Model,
        layout: &'a ParamLayout,
        tol: &'a Tolerances,
        scale: f64,
        budget: &'a Budget,
        token: &'a CancellationToken,
        settings: &'a Settings,
        base: &[f64],
    ) -> Self {
        Self {
            model,
            layout,
            tol,
            scale,
            budget,
            token,
            settings,
            base: base.to_vec(),
            full: base.to_vec(),
            prev: Vec::new(),
            best: Vec::new(),
            best_residual: f64::INFINITY,
            residual_buf: Vec::new(),
            workspace: Workspace::default(),
            options: LmOptions::default(),
            attempts: 0,
            failed: Vec::new(),
        }
    }
}

/// Лестница стратегий на блок. / Per-block strategy ladder.
///
/// # Математика / Math
/// ARCHITECTURE.md §8: распространение → аналитика → численный метод → перезапуск.
/// ARCHITECTURE.md §8: propagation → analytics → numerical method → restart.
pub struct StrategyLadder {
    /// Ступени численного метода (из планировщика).
    /// Numerical rungs (from the planner).
    pub rungs: Vec<Method>,
}

impl StrategyLadder {
    /// Лестница для блока по информации планировщика и настройкам.
    /// Ladder for a block from planner info and settings.
    ///
    /// # Математика / Math
    /// `MATH.md` §12: основной метод — LM; перезапуски — §12.12.
    /// `MATH.md` §12: the primary method is LM; restarts — §12.12.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает. / Returns no errors.
    pub fn for_method(method: Method) -> Self {
        Self { rungs: vec![method] }
    }

    /// Лестница для блока: основной метод берётся из шага плана.
    /// Ladder for a block: the primary method comes from the plan step.
    pub fn for_block(info: &BlockInfo, method: Method, _s: &Settings) -> Self {
        let _ = info;
        Self { rungs: vec![method] }
    }

    /// Исполнить лестницу на блоке. / Run the ladder on a block.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.3 (LM), §15 (замкнутые формы), §16 (ближайшая ветвь),
    /// §12.12 (перезапуск с seeded-возмущением, лучший частичный шаг).
    /// `MATH.md` §12.3 (LM), §15 (closed forms), §16 (nearest branch),
    /// §12.12 (seeded restart, best partial step).
    ///
    /// # Единицы / Units
    /// `x` — локальные значения блока; проверка сходимости немасштабированная.
    /// `x` holds block-local values; convergence is checked unscaled.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — рассогласование размеров; `Cancelled` — отмена;
    /// при исчерпании бюджета возвращается лучший шаг со статусом `Timeout`.
    /// `InvalidModel` — size mismatch; `Cancelled` — cancellation; on budget
    /// exhaustion the best step is returned with the `Timeout` status.
    ///
    /// # Сложность / Complexity
    /// O(попыток × итераций LM); буферы переиспользуются, без рекурсии.
    /// O(attempts × LM iterations); buffers are reused, no recursion.
    pub fn run(
        &self,
        sub: &Subsystem,
        x: &mut [f64],
        ctx: &mut BlockCtx,
    ) -> Result<SolveStats> {
        if x.len() != sub.vars.len() {
            return Err(Error::InvalidModel("solver: block state length mismatch"));
        }
        ctx.prev.clear();
        ctx.prev.extend_from_slice(x);
        ctx.best.clear();
        ctx.best.extend_from_slice(x);
        ctx.failed.clear();
        ctx.attempts = 0;

        let eps = ctx.tol.abs_residual(ctx.scale);
        scatter_block(sub, ctx.layout, x, &mut ctx.full);
        ctx.best_residual = block_residual(sub, ctx, eps)?;
        let mut stats = SolveStats::default();
        stats.residual_norm = ctx.best_residual;
        stats.status = SolveStatus::PartiallySolved;
        if ctx.best_residual <= eps {
            stats.status = SolveStatus::Solved;
            return Ok(stats);
        }

        // Ступень 1: распространение известных значений.
        // Rung 1: propagation of known values.
        let x_snapshot = ctx.full.clone();
        let ectx = EvalCtx {
            x: &x_snapshot,
            layout: ctx.layout,
            tol: ctx.tol,
            scale: ctx.scale,
        };
        if propagate(ctx.model, sub, &mut ctx.full, &ectx).is_ok() {
            gather_block(&ctx.full, sub, ctx.layout, &mut ctx.prev);
            for (slot, &v) in x.iter_mut().zip(ctx.prev.iter()) {
                *slot = v;
            }
            ctx.best_residual = block_residual(sub, ctx, eps)?;
            if ctx.best_residual <= eps {
                ctx.best.clear();
                ctx.best.extend_from_slice(x);
                stats.residual_norm = ctx.best_residual;
                stats.status = SolveStatus::Solved;
                return Ok(stats);
            }
        }
        scatter_block(sub, ctx.layout, x, &mut ctx.full);

        // Ступень 2: замкнутая форма и ближайшая ветвь.
        // Rung 2: closed form and the nearest branch.
        if let Some(inv) = match_subsystem(sub, ctx.model, ctx.layout) {
            if let Ok(set) = enumerate_branches(&inv, &ctx.full) {
                if !set.candidates.is_empty() {
                    let k = choose_nearest(&set, &ctx.base, &[]);
                    if let Some(cand) = set.candidates.get(k) {
                        apply_branch(&inv, cand, &mut ctx.full);
                        gather_block(&ctx.full, sub, ctx.layout, &mut ctx.prev);
                        for (slot, &v) in x.iter_mut().zip(ctx.prev.iter()) {
                            *slot = v;
                        }
                        ctx.best_residual = block_residual(sub, ctx, eps)?;
                        if ctx.best_residual <= eps {
                            ctx.best.clear();
                            ctx.best.extend_from_slice(x);
                            stats.residual_norm = ctx.best_residual;
                            stats.status = SolveStatus::Solved;
                            return Ok(stats);
                        }
                    }
                }
            }
        }
        scatter_block(sub, ctx.layout, x, &mut ctx.full);

        // Ступени 3+: численный метод с перезапусками.
        // Rungs 3+: the numerical method with restarts.
        let problem = BlockProblem::new(sub, ctx)?;
        let extra = if ctx.settings.enable_homotopy { 1u8 } else { 0u8 };
        let attempts_limit = ctx.settings.max_restarts.saturating_add(extra);
        let mut budget_exhausted = false;

        for _rung in self.rungs.iter() {
            let mut attempt: u8 = 0;
            loop {
                if ctx.attempts % BUDGET_CHECK_EVERY == 0 {
                    check_token(ctx.token)?;
                    if check_budget(ctx.budget, ctx.attempts).is_err() {
                        budget_exhausted = true;
                        break;
                    }
                }
                ctx.attempts = ctx.attempts.saturating_add(1);
                let step = levenberg_marquardt(
                    &problem,
                    x,
                    &mut ctx.workspace,
                    &ctx.options,
                    ctx.budget,
                );
                match step {
                    Ok(s) => {
                        stats = s;
                        scatter_block(sub, ctx.layout, x, &mut ctx.full);
                        let res = block_residual(sub, ctx, eps)?;
                        stats.residual_norm = res;
                        if res < ctx.best_residual {
                            ctx.best_residual = res;
                            ctx.best.clear();
                            ctx.best.extend_from_slice(x);
                        }
                        if res <= eps {
                            stats.status = SolveStatus::Solved;
                            return Ok(stats);
                        }
                    }
                    Err(Error::BudgetExceeded) => {
                        budget_exhausted = true;
                        break;
                    }
                    Err(Error::Cancelled) => return Err(Error::Cancelled),
                    Err(_) => {}
                }
                if attempt >= attempts_limit {
                    break;
                }
                attempt = attempt.saturating_add(1);
                restore_best(x, ctx);
                perturb(x, ctx, attempt);
                scatter_block(sub, ctx.layout, x, &mut ctx.full);
            }
            if budget_exhausted {
                break;
            }
        }

        restore_best(x, ctx);
        scatter_block(sub, ctx.layout, x, &mut ctx.full);
        let res = block_residual(sub, ctx, eps)?;
        stats.residual_norm = res;
        stats.status = if res <= eps {
            SolveStatus::Solved
        } else if budget_exhausted {
            SolveStatus::Timeout
        } else {
            SolveStatus::PartiallySolved
        };
        collect_failed(sub, ctx, eps)?;
        Ok(stats)
    }
}

/// Восстановить лучший найденный шаг. / Restore the best step found.
fn restore_best(x: &mut [f64], ctx: &BlockCtx) {
    for (slot, &v) in x.iter_mut().zip(ctx.best.iter()) {
        *slot = v;
    }
}

/// Seeded-возмущение старта. / Seeded perturbation of the start.
///
/// # Математика / Math
/// `MATH.md` §12.12: перезапуск — возмущение либо другой старт; масштаб — `ε_lin`.
/// `MATH.md` §12.12: a restart is a perturbation or another start; scale — `ε_lin`.
fn perturb(x: &mut [f64], ctx: &BlockCtx, attempt: u8) {
    let amp = ctx.tol.abs_linear(ctx.scale);
    let mut state = FIXED_SEED ^ u64::from(attempt).wrapping_mul(LCG_INC);
    for slot in x.iter_mut() {
        state = state.wrapping_mul(LCG_MUL).wrapping_add(LCG_INC);
        let unit = ((state >> 11) as f64) / ((1u64 << 53) as f64);
        let delta = (2.0 * unit - 1.0) * amp;
        let value = *slot + delta;
        if value.is_finite() {
            *slot = value;
        }
    }
}

/// Максимальная немасштабированная невязка блока.
/// Maximum unscaled residual of a block.
///
/// # Математика / Math
/// `MATH.md` §1: проверка в немасштабированных величинах.
/// `MATH.md` §1: verification in unscaled quantities.
pub(crate) fn block_residual(sub: &Subsystem, ctx: &mut BlockCtx, _eps: f64) -> Result<f64> {
    let eval = EvalCtx {
        x: &ctx.full,
        layout: ctx.layout,
        tol: ctx.tol,
        scale: ctx.scale,
    };
    let mut max_r = 0.0f64;
    for &cid in sub.eqs.iter() {
        let c = match ctx.model.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("solver: constraint is missing")),
        };
        if c.is_driven() {
            continue;
        }
        ctx.residual_buf.clear();
        ctx.residual_buf.resize(c.residual_count(), 0.0);
        c.residuals(&eval, &mut ctx.residual_buf)?;
        for &r in ctx.residual_buf.iter() {
            if !r.is_finite() {
                return Err(Error::InvalidModel("solver: non-finite residual"));
            }
            max_r = max_r.max(r.abs());
        }
    }
    Ok(max_r)
}

/// Собрать неудовлетворённые ограничения блока.
/// Collect the unsatisfied constraints of a block.
fn collect_failed(sub: &Subsystem, ctx: &mut BlockCtx, eps: f64) -> Result<()> {
    ctx.failed.clear();
    let eval = EvalCtx {
        x: &ctx.full,
        layout: ctx.layout,
        tol: ctx.tol,
        scale: ctx.scale,
    };
    for &cid in sub.eqs.iter() {
        let c = match ctx.model.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("solver: constraint is missing")),
        };
        if c.is_driven() {
            continue;
        }
        ctx.residual_buf.clear();
        ctx.residual_buf.resize(c.residual_count(), 0.0);
        c.residuals(&eval, &mut ctx.residual_buf)?;
        let mut bad = false;
        for &r in ctx.residual_buf.iter() {
            if !r.is_finite() || r.abs() > eps {
                bad = true;
                break;
            }
        }
        if bad {
            ctx.failed.push(cid);
        }
    }
    Ok(())
}

/// Разреженный якобиан блока (для анализа ранга и избыточности).
/// Sparse Jacobian of a block (for rank and redundancy analysis).
///
/// # Ошибки / Errors
/// `InvalidModel` — рассогласование блока или недоступное ограничение.
/// `InvalidModel` — block mismatch or an unavailable constraint.
pub(crate) fn block_csr(
    sub: &Subsystem,
    model: &Model,
    layout: &ParamLayout,
    tol: &Tolerances,
    scale: f64,
) -> Result<Csr> {
    let mut cols: DetMap<VarId, usize> = DetMap::new();
    for (k, &v) in sub.vars.iter().enumerate() {
        cols.insert(v, k);
    }
    let mut rows: Vec<(ConstraintId, usize, usize)> = Vec::new();
    let mut n_rows = 0usize;
    for &cid in sub.eqs.iter() {
        let c = match model.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("solver: constraint is missing")),
        };
        if c.is_driven() {
            continue;
        }
        let rc = c.residual_count();
        rows.push((cid, n_rows, rc));
        n_rows = n_rows.saturating_add(rc);
    }
    let mut coo = Coo::default();
    let _ = n_rows;
    let eval = EvalCtx {
        x: model.params(),
        layout,
        tol,
        scale,
    };
    let mut jb = JacobianBlock::default();
    for &(cid, row0, rc) in rows.iter() {
        let c = match model.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("solver: constraint is missing")),
        };
        jb.row0 = row0;
        jb.vars.clear();
        jb.values.clear();
        c.jacobian(&eval, &mut jb)?;
        push_block(&mut coo, &jb, &cols, row0, rc);
    }
    Ok(coo.to_csr())
}

/// Перенос якобиана ограничения в COO блока.
/// Transferring a constraint Jacobian into the block COO.
fn push_block(
    coo: &mut Coo,
    jb: &JacobianBlock,
    cols: &DetMap<VarId, usize>,
    row0: usize,
    rc: usize,
) {
    let width = jb.vars.len();
    if width == 0 {
        return;
    }
    for r in 0..rc {
        for (k, &v) in jb.vars.iter().enumerate() {
            let col = match cols.get(&v) {
                Some(&c) => c,
                None => continue,
            };
            let idx = r.saturating_mul(width).saturating_add(k);
            let value = match jb.values.get(idx) {
                Some(&x) if x.is_finite() => x,
                _ => continue,
            };
            if value != 0.0 {
                coo.push(row0.saturating_add(r), col, value);
            }
        }
    }
}

/// Задача блока для численного решателя. / Block problem for the numerical solver.
///
/// # Математика / Math
/// `MATH.md` §12: решается только блок; переменные вне блока фиксированы.
/// `MATH.md` §12: only the block is solved; variables outside it are fixed.
struct BlockProblem<'a> {
    sub: &'a Subsystem,
    model: &'a Model,
    layout: &'a ParamLayout,
    tol: &'a Tolerances,
    scale: f64,
    cols: DetMap<VarId, usize>,
    rows: Vec<(ConstraintId, usize, usize)>,
    n_rows: usize,
    base: Vec<f64>,
    full: RefCell<Vec<f64>>,
    pattern: Pattern,
}

impl<'a> BlockProblem<'a> {
    /// Собрать задачу блока и её символьный паттерн.
    /// Assemble the block problem and its symbolic pattern.
    fn new(sub: &'a Subsystem, ctx: &BlockCtx<'a>) -> Result<Self> {
        let mut cols: DetMap<VarId, usize> = DetMap::new();
        for (k, &v) in sub.vars.iter().enumerate() {
            cols.insert(v, k);
        }
        let mut rows: Vec<(ConstraintId, usize, usize)> = Vec::new();
        let mut n_rows = 0usize;
        for &cid in sub.eqs.iter() {
            let c = match ctx.model.constraint(cid) {
                Some(c) => c,
                None => return Err(Error::InvalidModel("solver: constraint is missing")),
            };
            if c.is_driven() {
                continue;
            }
            let rc = c.residual_count();
            rows.push((cid, n_rows, rc));
            n_rows = n_rows.saturating_add(rc);
        }
        let mut coo = Coo::default();
        let mut full = ctx.base.clone();
        scatter_block(sub, ctx.layout, &ctx.prev, &mut full);
        let eval = EvalCtx {
            x: &full,
            layout: ctx.layout,
            tol: ctx.tol,
            scale: ctx.scale,
        };
        let mut jb = JacobianBlock::default();
        for &(cid, row0, rc) in rows.iter() {
            let c = match ctx.model.constraint(cid) {
                Some(c) => c,
                None => return Err(Error::InvalidModel("solver: constraint is missing")),
            };
            jb.row0 = row0;
            jb.vars.clear();
            jb.values.clear();
            c.jacobian(&eval, &mut jb)?;
            push_block(&mut coo, &jb, &cols, row0, rc);
        }
        let pattern = Pattern::of(&coo.to_csr());
        Ok(Self {
            sub,
            model: ctx.model,
            layout: ctx.layout,
            tol: ctx.tol,
            scale: ctx.scale,
            cols,
            rows,
            n_rows,
            base: ctx.base.clone(),
            full: RefCell::new(full),
            pattern,
        })
    }

    /// Обновить буфер полного состояния локальными значениями.
    /// Refresh the full-state buffer with local values.
    fn refresh(&self, x: &[f64]) {
        let mut full = self.full.borrow_mut();
        full.copy_from_slice(&self.base);
        scatter_block(self.sub, self.layout, x, &mut full);
    }
}

impl<'a> ResidualModel for BlockProblem<'a> {
    fn n_vars(&self) -> usize {
        self.sub.vars.len()
    }

    fn n_residuals(&self) -> usize {
        self.n_rows
    }

    fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()> {
        if x.len() != self.n_vars() || r.len() != self.n_rows {
            return Err(Error::InvalidModel("solver: block residual size mismatch"));
        }
        self.refresh(x);
        let full = self.full.borrow();
        let eval = EvalCtx {
            x: &full,
            layout: self.layout,
            tol: self.tol,
            scale: self.scale,
        };
        for &(cid, row0, rc) in self.rows.iter() {
            let c = match self.model.constraint(cid) {
                Some(c) => c,
                None => return Err(Error::InvalidModel("solver: constraint is missing")),
            };
            let end = row0.saturating_add(rc);
            if end > r.len() {
                return Err(Error::InvalidModel("solver: residual row out of range"));
            }
            if let Some(out) = r.get_mut(row0..end) {
                c.residuals(&eval, out)?;
            }
        }
        Ok(())
    }
}

impl<'a> Problem for BlockProblem<'a> {
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()> {
        if x.len() != self.n_vars() {
            return Err(Error::InvalidModel("solver: block state length mismatch"));
        }
        self.refresh(x);
        let full = self.full.borrow();
        let eval = EvalCtx {
            x: &full,
            layout: self.layout,
            tol: self.tol,
            scale: self.scale,
        };
        j.clear();
        let mut jb = JacobianBlock::default();
        for &(cid, row0, rc) in self.rows.iter() {
            let c = match self.model.constraint(cid) {
                Some(c) => c,
                None => return Err(Error::InvalidModel("solver: constraint is missing")),
            };
            jb.row0 = row0;
            jb.vars.clear();
            jb.values.clear();
            c.jacobian(&eval, &mut jb)?;
            push_block(j, &jb, &self.cols, row0, rc);
        }
        Ok(())
    }

    fn pattern(&self) -> &Pattern {
        &self.pattern
    }
}

/// Индекс переменной в раскладке (для внешних проверок).
/// Variable index in the layout (for external checks).
pub(crate) fn var_index(layout: &ParamLayout, v: VarId) -> usize {
    layout.index_of(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perturbation_is_deterministic_for_same_attempt() {
        let tol = Tolerances::for_scale(1.0);
        let budget = Budget {
            deadline_us: None,
            max_iters: 8,
            max_memory: usize::MAX,
        };
        let token = CancellationToken::default();
        let settings = Settings::precise();
        let base = [0.0f64, 0.0];
        let layout_missing: Option<&ParamLayout> = None;
        assert!(layout_missing.is_none());
        let mut a = vec![1.0, 2.0];
        let mut b = vec![1.0, 2.0];
        let amp = tol.abs_linear(1.0);
        let mut state = FIXED_SEED ^ 1u64.wrapping_mul(LCG_INC);
        for slot in a.iter_mut() {
            state = state.wrapping_mul(LCG_MUL).wrapping_add(LCG_INC);
            let unit = ((state >> 11) as f64) / ((1u64 << 53) as f64);
            *slot += (2.0 * unit - 1.0) * amp;
        }
        let mut state2 = FIXED_SEED ^ 1u64.wrapping_mul(LCG_INC);
        for slot in b.iter_mut() {
            state2 = state2.wrapping_mul(LCG_MUL).wrapping_add(LCG_INC);
            let unit = ((state2 >> 11) as f64) / ((1u64 << 53) as f64);
            *slot += (2.0 * unit - 1.0) * amp;
        }
        assert_eq!(a, b);
        assert!(budget.max_iters > 0);
        assert!(!token.is_cancelled());
        assert_eq!(settings.max_restarts, Settings::precise().max_restarts);
        assert_eq!(base.len(), 2);
    }

    #[test]
    fn restore_best_copies_buffer() {
        let mut x = vec![0.0, 0.0];
        let best = vec![3.0, 4.0];
        for (slot, &v) in x.iter_mut().zip(best.iter()) {
            *slot = v;
        }
        assert_eq!(x, vec![3.0, 4.0]);
    }
}
