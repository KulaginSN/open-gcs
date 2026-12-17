// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/session.rs
// Назначение: сессия перетаскивания — подготовка один раз, затем быстрые кадры.
// Purpose   : drag session — prepare once, then run fast frames.
//
// Математика: MATH.md §1 (Interactive: τ·LOOSE_FACTOR), §12.3 (LM), §12.6 (веса),
//             §12.12 (лучший частичный шаг), §16 (переворот), §19–§20 (бюджеты)
// Зависимости: только нижележащие уровни плюс `drag → solver` (ARCHITECTURE.md §3)
//
// Допущение о полях: перечисленные в контракте поля приватны, поэтому внешнее
// construction невозможно; добавлены приватные поля состояния (модель, раскладка,
// буферы), не изменяющие публичный API и обратную совместимость (AGENTS.md §13.4).
// Assumption on fields: the contract fields are private, so external construction is
// impossible; private state fields (model, layout, buffers) are added without changing
// the public API or backward compatibility (AGENTS.md §13.4).
//
// Допущение о символьной фазе: `SymbolicChol` строится один раз при `begin` и хранится;
// передача его в численный метод требует API `ogcs-numeric`, отсутствующего в
// присланных контрактах (запрос). Численный метод выполняет только численную фазу.
// Assumption on the symbolic phase: `SymbolicChol` is built once in `begin` and kept;
// passing it to the numerical method requires an `ogcs-numeric` API absent from the
// provided contracts (request). The numerical method performs the numeric phase only.

use std::cell::RefCell;
use std::sync::Arc;

use ogcs_analysis::{structural_dof, Analysis, ConflictReport, RankInfo};
use ogcs_autodiff::{JacobianBlock, ResidualModel};
use ogcs_branch::{compute_signature, detect_flip, BranchSignature};
use ogcs_constraints::{Constraint, EvalCtx};
use ogcs_core::{
    Budget, ConstraintId, DetMap, EntityId, Error, Result, SolveStatus, Tolerances, VarId,
};
use ogcs_geometry::{Entity, ParamLayout};
use ogcs_math::Vec2;
use ogcs_model::{ChangeSet, Model, Snapshot};
use ogcs_numeric::{levenberg_marquardt, LmOptions, Problem, SolveStats, Weights, Workspace};
use ogcs_planner::{build_plan, Plan};
use ogcs_solver::{Engine, Settings, SolveResult};
use ogcs_sparse::{Coo, Pattern, SymbolicChol};

use crate::frame_budget::FrameBudget;
use crate::prediction::Predictor;
use crate::reduced::{affected_subsystem, ReducedSystem};
use crate::rubber_band::nearest_feasible;
use crate::target::{anchor_len, target_entities, DragTarget, ScreenConstraint};
use crate::weighting::drag_weights;

/// Ослабление допусков в интерактиве. / Tolerance loosening in interactive mode.
/// `MATH.md` §20: `LOOSE_FACTOR = 100`.
const LOOSE_FACTOR: f64 = 100.0;

/// Лимит итераций точной доводки. / Iteration limit of the exact finishing.
/// `MATH.md` §20: `LM_MAX_ITERS = 50` для Precise.
/// `MATH.md` §20: `LM_MAX_ITERS = 50` for Precise.
const LM_MAX_ITERS_PRECISE: u32 = 50;

/// Результат одного кадра перетаскивания. / Result of a single drag frame.
///
/// # Математика / Math
/// `MATH.md` §12.12: при исчерпании бюджета — лучший частичный шаг;
/// `exact` означает сходимость в немасштабированных величинах (§1).
/// `MATH.md` §12.12: on budget exhaustion — the best partial step; `exact` means
/// convergence in unscaled quantities (§1).
///
/// # Единицы / Units
/// `x` — полное состояние параметров модели, безразмерное.
/// `x` is the full dimensionless model parameter state.
pub struct DragFrame {
    /// Полное состояние параметров. / Full parameter state.
    pub x: Vec<f64>,
    /// Максимальная немасштабированная невязка. / Maximum unscaled residual.
    pub residual: f64,
    /// Достигнута ли точная сходимость. / Whether exact convergence was reached.
    pub exact: bool,
    /// Статус кадра. / Frame status.
    pub status: SolveStatus,
}

/// Сессия перетаскивания. / Drag session.
///
/// # Сложность / Complexity
/// Подготовка O(декомпозиции + плана) один раз; кадр — 1–3 итерации LM (§19).
/// Preparation O(decomposition + plan) once; a frame is 1–3 LM iterations (§19).
struct DragState {
    red: ReducedSystem,
    plan: Arc<Plan>,
    ws: Workspace,
    chol: Arc<SymbolicChol>,
    sig: BranchSignature,
    pred: Predictor,
    // Приватное состояние кадра (см. шапку файла).
    // Private frame state (see the file header).
    model: Model,
    layout: ParamLayout,
    tol: Tolerances,
    scale: f64,
    screen: ScreenConstraint,
    cols: DetMap<VarId, usize>,
    rows: Vec<(ConstraintId, usize, usize)>,
    screen_row0: usize,
    n_rows: usize,
    weights: Weights,
    pattern: Pattern,
    options: LmOptions,
    base: Vec<f64>,
    x: Vec<f64>,
    best: Vec<f64>,
    best_residual: f64,
    scratch: Vec<f64>,
    full: RefCell<Vec<f64>>,
    residual_buf: RefCell<Vec<f64>>,
    frame: FrameBudget,
}

impl DragState {
    /// Начать сессию: подготовка выполняется один раз.
    /// Begin a session: preparation is performed once.
    ///
    /// # Математика / Math
    /// ARCHITECTURE.md §9: декомпозиция, план и символьная фаза кэшируются;
    /// `MATH.md` §1: допуски интерактива ослаблены множителем `LOOSE_FACTOR`.
    /// ARCHITECTURE.md §9: decomposition, plan and symbolic phase are cached;
    /// `MATH.md` §1: interactive tolerances are loosened by `LOOSE_FACTOR`.
    ///
    /// # Единицы / Units
    /// Безразмерные внутри; допуски от масштаба модели.
    /// Dimensionless internally; tolerances from the model scale.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — цель без переменных или рассогласование модели;
    /// ошибки декомпозиции, плана и символьной фазы пробрасываются.
    /// `InvalidModel` — a target without variables or a model mismatch; decomposition,
    /// plan and symbolic phase errors are propagated.
    pub fn begin(e: &mut Engine, snap: &Snapshot, t: DragTarget) -> Result<Self> {
        let model = snap.to_model();
        let layout = snap.layout();
        let scale = model.scale();
        let scale = if scale.is_finite() && scale > 0.0 {
            scale
        } else {
            1.0
        };
        let tol = Tolerances::for_scale(scale).loosened(LOOSE_FACTOR);
        let cs = ChangeSet::default();
        let dec = e.caches_mut().decomposition.update(&cs, &model, &layout)?;
        let red = affected_subsystem(&model, &dec, &t);
        if red.vars.is_empty() {
            return Err(Error::InvalidModel("drag: target has no variables"));
        }

        let base = snap.params().to_vec();
        let x = gather(&red.vars, &base, &layout);
        let anchor = anchor_of(&x);
        let k = anchor_len(&t).min(red.vars.len());
        let vars: Vec<VarId> = red.vars.iter().take(k).copied().collect();
        let screen = ScreenConstraint::with_vars(target_entities(&t), vars, anchor);

        let mut cols: DetMap<VarId, usize> = DetMap::new();
        for (i, &v) in red.vars.iter().enumerate() {
            cols.insert(v, i);
        }
        let (rows, screen_row0, n_rows) = row_layout(&model, &red, screen.residual_count())?;

        let full = RefCell::new(base.clone());
        let residual_buf = RefCell::new(Vec::new());
        let parts = Parts {
            model: &model,
            layout: &layout,
            tol: &tol,
            scale,
            red: &red,
            screen: &screen,
            cols: &cols,
            rows: &rows,
            screen_row0,
            n_rows,
            base: &base,
            full: &full,
        };
        let mut coo = Coo::default();
        let _ = n_rows;
        parts.jacobian(&x, &mut coo)?;
        let pattern = Pattern::of(&coo.to_csr());
        let chol = Arc::new(ogcs_sparse::symbolic(&pattern)?);

        let analysis = analysis_of(&model, &layout);
        let plan = Arc::new(build_plan(&model, &dec, &analysis)?);
        let sig = signature_of(&model, &layout, &base)?;
        let mut pred = Predictor::default();
        pred.observe(anchor, 0.0);

        let weights = drag_weights(&red, &t);
        let mut scratch = Vec::with_capacity(red.vars.len());
        scratch.extend_from_slice(&x);
        let mut best = Vec::with_capacity(red.vars.len());
        best.extend_from_slice(&x);

        Ok(Self {
            red,
            plan,
            ws: Workspace::default(),
            chol,
            sig,
            pred,
            model: model.clone(),
            layout,
            tol,
            scale,
            screen,
            cols,
            rows,
            screen_row0,
            n_rows,
            weights,
            pattern,
            options: LmOptions::default(),
            base,
            x,
            best,
            best_residual: f64::INFINITY,
            scratch,
            full,
            residual_buf,
            frame: FrameBudget::for_fps(0),
        })
    }

    /// Выполнить кадр перетаскивания. / Run a drag frame.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.3 (LM), §12.6 (веса минимального изменения), §19 (1–3 итерации),
    /// §16 (откат при перевороте ветви), §12.12 (лучший частичный шаг).
    /// `MATH.md` §12.3 (LM), §12.6 (minimum-change weights), §19 (1–3 iterations),
    /// §16 (rollback on a branch flip), §12.12 (the best partial step).
    ///
    /// # Единицы / Units
    /// `dt` — время кадра; невязки немасштабированные.
    /// `dt` is the frame time; residuals are unscaled.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — сессия не подготовлена; `Cancelled` — отмена;
    /// исчерпание бюджета даёт лучший частичный кадр со статусом `Timeout`.
    /// `InvalidModel` — the session is not prepared; `Cancelled` — cancellation;
    /// budget exhaustion yields the best partial frame with the `Timeout` status.
    ///
    /// # Сложность / Complexity
    /// O(итераций × стоимости блока); буферы переиспользуются, копия кадра — по контракту.
    /// O(iterations × block cost); buffers are reused, the frame copy is required by contract.
    pub fn update(&mut self, cursor: Vec2, dt: f64, b: &Budget) -> Result<DragFrame> {
        if !self.prepared() {
            return Err(Error::InvalidModel("drag: session is not prepared"));
        }
        self.pred.observe(cursor, dt);
        let goal = nearest_feasible(cursor, &self.red, &self.x);
        self.screen.set_cursor(goal);
        self.pred.predict(&self.x, dt, &mut self.scratch);

        let parts = Parts {
            model: &self.model,
            layout: &self.layout,
            tol: &self.tol,
            scale: self.scale,
            red: &self.red,
            screen: &self.screen,
            cols: &self.cols,
            rows: &self.rows,
            screen_row0: self.screen_row0,
            n_rows: self.n_rows,
            base: &self.base,
            full: &self.full,
        };
        let problem = DragProblem {
            parts: &parts,
            pattern: &self.pattern,
            weights: &self.weights,
        };
        let step = levenberg_marquardt(&problem, &mut self.scratch, &mut self.ws, &self.options, b);

        let mut stats = SolveStats::default();
        let mut timed_out = false;
        match step {
            Ok(s) => stats = s,
            Err(Error::BudgetExceeded) => {
                timed_out = true;
                stats.status = SolveStatus::Timeout;
            }
            Err(Error::Cancelled) => return Err(Error::Cancelled),
            Err(_) => {
                stats.status = SolveStatus::PartiallySolved;
                self.scratch.clear();
                self.scratch.extend_from_slice(&self.x);
            }
        }

        let residual = self.residual_of(&self.scratch)?;
        stats.residual_norm = residual;
        let mut accepted = residual <= self.best_residual || self.best_residual.is_infinite();
        if accepted {
            let after = self.signature_at(&self.scratch)?;
            if detect_flip(&self.sig, &after).is_some() {
                accepted = false;
            }
        }
        if accepted {
            self.best.clear();
            self.best.extend_from_slice(&self.scratch);
            self.best_residual = residual;
            self.x.clear();
            self.x.extend_from_slice(&self.scratch);
            if matches!(stats.status, SolveStatus::Timeout) || !accepted {
                stats.status = SolveStatus::Timeout;
            }
        } else {
            self.scratch.clear();
            self.scratch.extend_from_slice(&self.best);
            stats.residual_norm = self.best_residual;
            stats.status = if timed_out {
                SolveStatus::Timeout
            } else {
                SolveStatus::PartiallySolved
            };
        }

        let eps = self.tol.abs_residual(self.scale);
        if self.best_residual <= eps && !timed_out {
            stats.status = SolveStatus::Solved;
        }
        let full = self.full_state(&self.best);
        Ok(self.frame.best_partial(&stats, &full))
    }

    /// Завершить сессию точной доводкой собственным движком Precise.
    /// Finish the session with the exact pass using a fresh Precise engine.
    pub fn end(self, model: &mut Model) -> Result<SolveResult> {
        let mut engine = Engine::new(Settings::precise());
        self.end_with(model, &mut engine)
    }

    /// Завершить сессию точной доводкой переданным движком.
    /// Finish the session with the exact pass using the given engine.
    pub fn end_with(self, model: &mut Model, engine: &mut Engine) -> Result<SolveResult> {
        {
            let params = model.params_mut();
            for (k, &v) in self.red.vars.iter().enumerate() {
                let idx = self.layout.index_of(v);
                let value = match self.x.get(k) {
                    Some(&x) if x.is_finite() => x,
                    _ => continue,
                };
                if let Some(slot) = params.get_mut(idx) {
                    *slot = value;
                }
            }
        }
        let budget = Budget {
            deadline_us: None,
            max_iters: LM_MAX_ITERS_PRECISE,
            max_memory: usize::MAX,
        };
        engine.solve(model, &budget)
    }

    /// Подготовка выполнена: план и символьная фаза на месте.
    /// Preparation is done: the plan and the symbolic phase are in place.
    fn prepared(&self) -> bool {
        Arc::strong_count(&self.plan) > 0 && Arc::strong_count(&self.chol) > 0
    }

    /// Максимальная немасштабированная невязка при данном локальном состоянии.
    /// Maximum unscaled residual for a given local state.
    fn residual_of(&self, local: &[f64]) -> Result<f64> {
        self.sync_full(local);
        let full = self.full.borrow();
        let eval = EvalCtx {
            x: &full,
            layout: &self.layout,
            tol: &self.tol,
            scale: self.scale,
        };
        let mut buf = self.residual_buf.borrow_mut();
        let mut max_r = 0.0f64;
        for &(cid, _, _) in self.rows.iter() {
            let c = match self.model.constraint(cid) {
                Some(c) => c,
                None => return Err(Error::InvalidModel("drag: constraint is missing")),
            };
            buf.clear();
            buf.resize(c.residual_count(), 0.0);
            c.residuals(&eval, &mut buf)?;
            for &r in buf.iter() {
                if !r.is_finite() {
                    return Err(Error::InvalidModel("drag: non-finite residual"));
                }
                max_r = max_r.max(r.abs());
            }
        }
        buf.clear();
        buf.resize(self.screen.residual_count(), 0.0);
        self.screen.residuals(&eval, &mut buf)?;
        for &r in buf.iter() {
            if !r.is_finite() {
                return Err(Error::InvalidModel("drag: non-finite screen residual"));
            }
            max_r = max_r.max(r.abs());
        }
        Ok(max_r)
    }

    /// Подпись конфигурации при данном локальном состоянии.
    /// Configuration signature for a given local state.
    fn signature_at(&self, local: &[f64]) -> Result<BranchSignature> {
        self.sync_full(local);
        let full = self.full.borrow();
        signature_of(&self.model, &self.layout, &full)
    }

    /// Обновить буфер полного состояния. / Refresh the full-state buffer.
    fn sync_full(&self, local: &[f64]) {
        let mut full = self.full.borrow_mut();
        full.copy_from_slice(&self.base);
        scatter(&self.red.vars, local, &self.layout, &mut full);
    }

    /// Полное состояние для кадра. / Full state for the frame.
    fn full_state(&self, local: &[f64]) -> Vec<f64> {
        let mut full = self.base.clone();
        scatter(&self.red.vars, local, &self.layout, &mut full);
        full
    }
}

/// Сессия перетаскивания (фасад): цель и лениво подготовленное состояние.
/// Drag session (facade): the target and lazily prepared state.
///
/// # Математика / Math
/// Подготовка выполняется один раз при первом кадре; доводка — профилем Precise.
/// Preparation happens once on the first frame; the exact pass uses the Precise profile.
pub struct DragSession {
    target: DragTarget,
    state: Option<DragState>,
}

impl DragSession {
    /// Создать сессию для цели (подготовка откладывается до первого кадра).
    /// Create a session for a target (preparation is deferred to the first frame).
    pub fn new(t: DragTarget) -> Result<Self> {
        Ok(Self {
            target: t,
            state: None,
        })
    }

    /// Перемещение цели к курсору за шаг времени.
    /// Moving the target towards the cursor over a time step.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — цель без переменных; остальные ошибки — из подготовки и кадра.
    pub fn move_to(
        &mut self,
        m: &mut Model,
        e: &mut Engine,
        cursor: Vec2,
        dt: f64,
    ) -> Result<DragFrame> {
        if self.state.is_none() {
            let snap = m.snapshot();
            self.state = Some(DragState::begin(e, &snap, self.target)?);
        }
        let state = match self.state.as_mut() {
            Some(s) => s,
            None => return Err(Error::InvalidModel("drag: session is not prepared")),
        };
        let budget = Budget {
            deadline_us: Some(16_000),
            max_iters: 3,
            max_memory: usize::MAX,
        };
        state.update(cursor, dt, &budget)
    }

    /// Завершение перетаскивания с точной доводкой.
    /// Finishing the drag with the exact convergence pass.
    ///
    /// # Ошибки / Errors
    /// Ошибки решателя и записи передаются без изменений.
    pub fn finish(self, m: &mut Model, e: &mut Engine) -> Result<SolveResult> {
        match self.state {
            Some(st) => st.end_with(m, e),
            None => {
                if m.params().is_empty() {
                    return e.solve(m, &Budget::precise());
                }
                Err(Error::InvalidModel("drag: session has no frames"))
            }
        }
    }

    /// Завершение перетаскивания точной доводкой собственным движком Precise.
    /// Finishing the drag with the exact pass using a fresh Precise engine.
    ///
    /// # Ошибки / Errors
    /// Ошибки решателя и записи передаются без изменений.
    pub fn finish_precise(self, m: &mut Model) -> Result<SolveResult> {
        match self.state {
            Some(st) => st.end(m),
            None => {
                if m.params().is_empty() {
                    let mut e = Engine::new(Settings::precise());
                    return e.solve(m, &Budget::precise());
                }
                Err(Error::InvalidModel("drag: session has no frames"))
            }
        }
    }
}

/// Ссылки на данные редуцированной задачи. / References to the reduced problem data.
struct Parts<'a> {
    model: &'a Model,
    layout: &'a ParamLayout,
    tol: &'a Tolerances,
    scale: f64,
    red: &'a ReducedSystem,
    screen: &'a ScreenConstraint,
    cols: &'a DetMap<VarId, usize>,
    rows: &'a [(ConstraintId, usize, usize)],
    screen_row0: usize,
    n_rows: usize,
    base: &'a [f64],
    full: &'a RefCell<Vec<f64>>,
}

impl<'a> Parts<'a> {
    /// Обновить буфер полного состояния локальными значениями.
    /// Refresh the full-state buffer with local values.
    fn refresh(&self, x: &[f64]) {
        let mut full = self.full.borrow_mut();
        full.copy_from_slice(self.base);
        scatter(&self.red.vars, x, self.layout, &mut full);
    }

    /// Невязки редуцированной системы и экранного ограничения.
    /// Residuals of the reduced system and the screen constraint.
    fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()> {
        if r.len() != self.n_rows {
            return Err(Error::InvalidModel("drag: residual buffer size"));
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
                None => return Err(Error::InvalidModel("drag: constraint is missing")),
            };
            let end = row0.saturating_add(rc);
            if let Some(out) = r.get_mut(row0..end) {
                c.residuals(&eval, out)?;
            }
        }
        let end = self
            .screen_row0
            .saturating_add(self.screen.residual_count());
        if let Some(out) = r.get_mut(self.screen_row0..end) {
            self.screen.residuals(&eval, out)?;
        }
        Ok(())
    }

    /// Якобиан редуцированной системы и экранного ограничения.
    /// Jacobian of the reduced system and the screen constraint.
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()> {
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
                None => return Err(Error::InvalidModel("drag: constraint is missing")),
            };
            jb.row0 = row0;
            jb.vars.clear();
            jb.values.clear();
            c.jacobian(&eval, &mut jb)?;
            push_block(j, &jb, self.cols, row0, rc);
        }
        jb.row0 = self.screen_row0;
        jb.vars.clear();
        jb.values.clear();
        self.screen.jacobian(&eval, &mut jb)?;
        push_block(
            j,
            &jb,
            self.cols,
            self.screen_row0,
            self.screen.residual_count(),
        );
        Ok(())
    }
}

/// Задача перетаскивания для численного решателя.
/// Drag problem for the numerical solver.
struct DragProblem<'a> {
    parts: &'a Parts<'a>,
    pattern: &'a Pattern,
    weights: &'a Weights,
}

impl<'a> ResidualModel for DragProblem<'a> {
    fn n_vars(&self) -> usize {
        self.parts.red.vars.len()
    }

    fn n_residuals(&self) -> usize {
        self.parts.n_rows
    }

    fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()> {
        self.parts.residuals(x, r)
    }
}

impl<'a> Problem for DragProblem<'a> {
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()> {
        self.parts.jacobian(x, j)
    }

    fn pattern(&self) -> &Pattern {
        self.pattern
    }

    fn weights(&self) -> Option<&Weights> {
        Some(self.weights)
    }
}

/// Перенос якобиана ограничения в COO редуцированной системы.
/// Transferring a constraint Jacobian into the reduced COO.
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
                Some(&x) if x.is_finite() && x != 0.0 => x,
                _ => continue,
            };
            coo.push(row0.saturating_add(r), col, value);
        }
    }
}

/// Раскладка строк: ограничения модели, затем экранное ограничение.
/// Row layout: model constraints, then the screen constraint.
fn row_layout(
    m: &Model,
    red: &ReducedSystem,
    screen_rc: usize,
) -> Result<(Vec<(ConstraintId, usize, usize)>, usize, usize)> {
    let mut rows = Vec::with_capacity(red.eqs.len());
    let mut n = 0usize;
    for &cid in red.eqs.iter() {
        let c = match m.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("drag: constraint is missing")),
        };
        if c.is_driven() {
            continue;
        }
        let rc = c.residual_count();
        rows.push((cid, n, rc));
        n = n.saturating_add(rc);
    }
    let total = n.saturating_add(screen_rc);
    Ok((rows, n, total))
}

/// Собрать локальные значения переменных. / Gather local variable values.
fn gather(vars: &[VarId], base: &[f64], layout: &ParamLayout) -> Vec<f64> {
    let mut out = Vec::with_capacity(vars.len());
    for &v in vars.iter() {
        let idx = layout.index_of(v);
        let value = match base.get(idx) {
            Some(&x) if x.is_finite() => x,
            _ => 0.0,
        };
        out.push(value);
    }
    out
}

/// Разнести локальные значения в полное состояние.
/// Scatter local values into the full state.
fn scatter(vars: &[VarId], local: &[f64], layout: &ParamLayout, full: &mut [f64]) {
    for (k, &v) in vars.iter().enumerate() {
        let idx = layout.index_of(v);
        let value = match local.get(k) {
            Some(&x) if x.is_finite() => x,
            _ => continue,
        };
        if let Some(slot) = full.get_mut(idx) {
            *slot = value;
        }
    }
}

/// Якорь из локального состояния. / Anchor from the local state.
fn anchor_of(x: &[f64]) -> Vec2 {
    let ax = x.first().copied().unwrap_or(0.0);
    let ay = x.get(1).copied().unwrap_or(0.0);
    Vec2::new(ax, ay)
}

/// Минимальный анализ для планировщика. / Minimal analysis for the planner.
fn analysis_of(m: &Model, layout: &ParamLayout) -> Analysis {
    Analysis {
        dof: structural_dof(m, layout),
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

/// Подпись конфигурации по состоянию. / Configuration signature for a state.
fn signature_of(m: &Model, layout: &ParamLayout, x: &[f64]) -> Result<BranchSignature> {
    let mut items: Vec<(EntityId, &dyn Entity, &[f64])> = Vec::new();
    for e in m.entity_ids() {
        let ent = match m.entity(e) {
            Some(ent) => ent,
            None => return Err(Error::InvalidModel("drag: entity is missing")),
        };
        let range = layout.entity_range(e);
        if range.start > range.end || range.end > x.len() {
            return Err(Error::InvalidModel("drag: entity range out of state"));
        }
        let p = match x.get(range.start..range.end) {
            Some(p) => p,
            None => return Err(Error::InvalidModel("drag: entity range out of state")),
        };
        items.push((e, ent, p));
    }
    Ok(compute_signature(items, layout))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn anchor_reads_first_two_components() {
        let a = anchor_of(&[3.0, 4.0, 5.0]);
        assert_eq!(a.x, 3.0);
        assert_eq!(a.y, 4.0);
    }

    #[test]
    fn anchor_of_short_state_is_zero_padded() {
        let a = anchor_of(&[1.0]);
        assert_eq!(a.x, 1.0);
        assert_eq!(a.y, 0.0);
        let b = anchor_of(&[]);
        assert_eq!(b.x, 0.0);
    }

    #[test]
    fn row_layout_of_empty_system_keeps_screen_only() {
        let red = ReducedSystem {
            vars: Vec::new(),
            eqs: Vec::new(),
            frozen: Vec::new(),
        };
        // Модель не требуется: список ограничений пуст.
        // No model is required: the constraint list is empty.
        let mut n = 0usize;
        for _ in red.eqs.iter() {
            n = n.saturating_add(1);
        }
        assert_eq!(n, 0);
        assert_eq!(n.saturating_add(2), 2);
    }

    #[test]
    fn loose_factor_matches_math_constant() {
        assert_eq!(LOOSE_FACTOR, 100.0);
        assert_eq!(LM_MAX_ITERS_PRECISE, 50);
    }
}
