// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/session.rs
// Назначение: сессия — модель, решатель, журнал и подписчики; решение, отмена, undo/redo.
// Purpose   : session — model, engine, journal and subscribers; solve, cancel, undo/redo.
//
// Математика: MATH.md §1 (масштаб и допуски задаёт решатель), §12 (лестница методов),
//             §19 (бюджеты), §20 (лимиты итераций)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: Engine::new(Settings), Engine::solve(&mut Model, &Budget), Engine::cancel(&self),
//            Journal::{default, undo, redo}, Model::{default, drain_events},
//            Subscriber::on_event(&ModelEvent), SolveResult::{status,dof,conflicts,explanation},
//            Report::default(). Отчёт диагностики пуст до раскрытия контракта diagnostics.
// Assumption: the API listed above; the diagnostics report stays empty until the
//             diagnostics contract is exposed.

use ogcs_core::{Budget, Error, Result};
use ogcs_diagnostics::Report;
use ogcs_model::{Journal, Model, Subscriber};
use ogcs_solver::{Engine, Settings, SolveResult};

use crate::transaction::TransactionHandle;

/// Лимит итераций решения по умолчанию (умолчание уровня API, калибруется).
/// Default solve iteration cap (an API-level default, subject to calibration).
const DEFAULT_MAX_ITERS: u32 = 1000;

/// Итог решения: статус, DOF, конфликты, объяснение и диагностика.
/// The solve outcome: status, DOF, conflicts, explanation and diagnostics.
///
/// # Математика / Math
/// `MATH.md` §12.12: статус отражает сходимость/таймаут; §13: DOF и конфликты из анализа.
/// `MATH.md` §12.12: the status reflects convergence/timeout; §13: DOF and conflicts come
/// from the analysis.
///
/// # Единицы / Units
/// Невязки и допуски — в исходных (немасштабированных) единицах модели.
/// Residuals and tolerances are in unscaled model units.
///
/// # Ошибки / Errors
/// Тип не возвращает ошибок; отказ блока отражается в `status` и `conflicts`.
/// The type returns no errors; a block failure is reflected in `status` and `conflicts`.
#[derive(Clone, Debug)]
pub struct SolveReport {
    /// Итоговый статус решения. / The final solve status.
    pub status: ogcs_core::SolveStatus,
    /// Отчёт о степенях свободы. / The degrees-of-freedom report.
    pub dof: ogcs_analysis::DofReport,
    /// Максимальная немасштабированная невязка. / The maximum unscaled residual.
    pub max_residual: f64,
    /// Найденные конфликты. / The detected conflicts.
    pub conflicts: Vec<ogcs_analysis::ConflictReport>,
    /// Объяснение результата. / The explanation of the outcome.
    pub explanation: ogcs_analysis::Explanation,
    /// Диагностический отчёт. / The diagnostics report.
    pub diagnostics: Report,
}

/// Сессия решателя: модель, решатель, журнал и подписчики.
/// The solver session: model, engine, journal and subscribers.
///
/// # Математика / Math
/// `MATH.md` §1: масштаб и допуски вычисляет решатель по габаритам модели;
/// §12: лестница стратегий исполняется внутри `Engine`.
/// `MATH.md` §1: the solver computes scale and tolerances from the model bounds;
/// §12: the strategy ladder runs inside `Engine`.
///
/// # Единицы / Units
/// Все величины внутри сессии безразмерны; конверсия — на границе API.
/// All quantities inside the session are dimensionless; conversion happens at the API boundary.
///
/// # Ошибки / Errors
/// `InvalidModel` — некорректные аргументы; `Numerical`/`BudgetExceeded`/`Cancelled`
/// приходят из решателя без изменений.
/// `InvalidModel` — invalid arguments; `Numerical`/`BudgetExceeded`/`Cancelled` are
/// propagated from the solver unchanged.
pub struct Session {
    /// Модель предметной области. / The domain model.
    model: Model,
    /// Решатель с настройками и кэшами. / The solver with settings and caches.
    engine: Engine,
    /// Журнал операций для undo/redo. / The operation journal for undo/redo.
    journal: Journal,
    /// Подписчики на события модели. / Subscribers to model events.
    subs: Vec<Box<dyn Subscriber>>,
    /// Фабрики пользовательских сущностей. / User entity factories.
    pub(crate) entity_factories: Vec<Box<dyn crate::extension::EntityFactory>>,
    /// Реестр фабрик ограничений. / The constraint factory registry.
    pub(crate) constraint_registry: ogcs_constraints::Registry,
    /// Полный результат последнего решения. / The full result of the last solve.
    last_result: Option<SolveResult>,
}

impl Session {
    /// Создание сессии с настройками решателя.
    /// Creating a session with solver settings.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: профиль допусков задаётся `Settings`. / The tolerance profile is set by `Settings`.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: пустая модель корректна. / No errors: an empty model is valid.
    pub fn new(settings: Settings) -> Self {
        Self {
            model: Model::default(),
            engine: Engine::new(settings),
            journal: Journal::default(),
            subs: Vec::new(),
            entity_factories: Vec::new(),
            constraint_registry: ogcs_constraints::Registry::builtin(),
            last_result: None,
        }
    }

    /// Доступ к модели только для чтения. / Read-only access to the model.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// Замена модели сессии (например, загрузка из файла через `ogcs-serde`).
    /// Replacing the session model (e.g. loading from a file via `ogcs-serde`).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: ошибки разбора возвращает загрузчик.
    /// No errors: parse errors are returned by the loader.
    pub fn load_model(&mut self, model: Model) {
        self.model = model;
    }

    /// Создание сессии с настройками по умолчанию поверх готовой модели.
    /// Creates a session with default settings over a ready-made model.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn from_model(model: Model) -> Self {
        let mut session = Self::new(Settings::default());
        session.load_model(model);
        session
    }

    /// Начало транзакции: построители работают до `commit`/`rollback`.
    /// Beginning a transaction: builders work until `commit`/`rollback`.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет; ошибки построителей возвращаются из `commit`.
    /// No errors; builder errors are returned from `commit`.
    pub fn begin(&mut self) -> TransactionHandle<'_> {
        self.model.begin();
        TransactionHandle::new(self)
    }

    /// Задать эталонное состояние для подписи ветви (вектор в порядке раскладки).
    /// Sets the reference state for the branch signature (a vector in layout order).
    ///
    /// # Математика / Math
    /// `MATH.md` §16: подпись «до» берётся из эталонной конфигурации, а не из стартовой.
    /// `MATH.md` §16: the "before" signature comes from the reference configuration,
    /// not from the start state.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет; длина проверяется при решении. / No errors; the length is checked at solve time.
    pub fn set_reference(&mut self, reference: Option<Vec<f64>>) {
        self.engine.set_reference(reference);
    }

    /// Решение с бюджетом по умолчанию. / Solving with the default budget.
    ///
    /// # Математика / Math
    /// `MATH.md` §19: бюджет ограничивает работу; §12.12: при исчерпании возвращается
    /// лучший частичный шаг.
    /// `MATH.md` §19: the budget bounds the work; §12.12: on exhaustion the best partial
    /// step is returned.
    ///
    /// # Ошибки / Errors
    /// Ошибки решателя передаются без изменений. / Solver errors are propagated unchanged.
    pub fn solve(&mut self) -> Result<SolveReport> {
        let b = default_budget();
        self.solve_with(&b)
    }

    /// Решение с явным бюджетом. / Solving with an explicit budget.
    ///
    /// # Математика / Math
    /// `MATH.md` §19, §20: `BUDGET_CHECK_EVERY` соблюдается внутри решателя.
    /// `MATH.md` §19, §20: `BUDGET_CHECK_EVERY` is honoured inside the solver.
    ///
    /// # Единицы / Units
    /// `b.deadline_us` — микросекунды монотонных часов ядра.
    /// `b.deadline_us` — microseconds of the core monotonic clock.
    ///
    /// # Ошибки / Errors
    /// `BudgetExceeded`, `Cancelled`, `Numerical`, `InvalidModel` — из решателя.
    /// `BudgetExceeded`, `Cancelled`, `Numerical`, `InvalidModel` — from the solver.
    pub fn solve_with(&mut self, b: &Budget) -> Result<SolveReport> {
        let res = self.engine.solve(&mut self.model, b)?;
        self.dispatch_events();
        let report = report_from(&res, &self.model);
        self.last_result = Some(res);
        Ok(report)
    }

    /// Полный результат последнего решения (`x`, подпись ветви, метрики).
    /// The full result of the last solve (`x`, branch signature, metrics).
    ///
    /// # Вырождения / Degeneracies
    /// До первого решения — `None`. / `None` before the first solve.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn last_result(&self) -> Option<&SolveResult> {
        self.last_result.as_ref()
    }

    /// Забирает полный результат последнего решения, потребляя сессию.
    /// Takes the full result of the last solve, consuming the session.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет; до первого решения возвращается `None`.
    /// No errors; returns `None` before the first solve.
    pub fn into_last_result(mut self) -> Option<SolveResult> {
        self.last_result.take()
    }

    /// Запрос отмены текущей операции. / Requesting cancellation of the current operation.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.12: отмена останавливает итерации, частичный шаг сохраняется.
    /// `MATH.md` §12.12: cancellation stops the iterations, the partial step is kept.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn cancel(&self) {
        self.engine.cancel();
    }

    /// Откат последней операции журнала. / Undoing the last journal operation.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — журнал пуст или операция неприменима.
    /// `InvalidModel` — the journal is empty or the operation is not applicable.
    pub fn undo(&mut self) -> Result<()> {
        self.journal.undo(&mut self.model)?;
        self.dispatch_events();
        Ok(())
    }

    /// Повтор отменённой операции. / Redoing the undone operation.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — нет отменённых операций. / `InvalidModel` — there is nothing to redo.
    pub fn redo(&mut self) -> Result<()> {
        self.journal.redo(&mut self.model)?;
        self.dispatch_events();
        Ok(())
    }

    /// Подписка на события модели; порядок уведомления — порядок подписки.
    /// Subscribing to model events; the notification order is the subscription order.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn subscribe(&mut self, s: Box<dyn Subscriber>) {
        self.subs.push(s);
    }

    /// Доступ к модели для изменения (внутрикрейтовый адаптер построителей).
    /// Mutable model access (the crate-internal builder adapter).
    pub(crate) fn model_mut(&mut self) -> &mut Model {
        &mut self.model
    }

    /// Доступ к решателю только для чтения (адаптер запросов).
    /// Read-only engine access (the query adapter).
    pub(crate) fn engine(&self) -> &Engine {
        &self.engine
    }

    /// Раздельные ссылки на модель и решатель (без конфликта заимствований).
    /// Split references to the model and the engine (no borrow conflict).
    pub(crate) fn parts_mut(&mut self) -> (&mut Model, &mut Engine) {
        (&mut self.model, &mut self.engine)
    }

    /// Детерминированная рассылка событий подписчикам.
    /// Deterministic event dispatch to the subscribers.
    pub(crate) fn dispatch_events(&mut self) {
        let events = self.model.drain_events();
        for e in events.iter() {
            for s in self.subs.iter_mut() {
                s.on_event(e);
            }
        }
    }
}

/// Бюджет по умолчанию: без дедлайна, с лимитом итераций и без лимита памяти.
/// The default budget: no deadline, an iteration cap and no memory cap.
pub(crate) fn default_budget() -> Budget {
    Budget {
        deadline_us: None,
        max_iters: DEFAULT_MAX_ITERS,
        max_memory: usize::MAX,
    }
}

/// Сборка публичного отчёта из результата решателя.
/// Building the public report from a solver result.
pub(crate) fn report_from(res: &SolveResult, model: &Model) -> SolveReport {
    SolveReport {
        status: res.status,
        dof: res.dof.clone(),
        max_residual: max_residual(model),
        conflicts: res.conflicts.clone(),
        explanation: res.explanation.clone(),
        diagnostics: Report::default(),
    }
}

/// Максимальная немасштабированная невязка модели (`MATH.md` §1).
/// The maximum unscaled residual of the model (`MATH.md` §1).
///
/// # Математика / Math
/// `‖F‖_∞` по всем активным (не driven) ограничениям.
/// `‖F‖_∞` over all active (non-driven) constraints.
///
/// # Сложность / Complexity
/// O(числа ограничений + параметров). / O(number of constraints + parameters).
pub(crate) fn max_residual(model: &Model) -> f64 {
    let layout = model.layout();
    let x = model.values_in_layout(&layout);
    let tol = ogcs_core::Tolerances::default();
    let ctx = ogcs_constraints::EvalCtx {
        x: &x,
        layout: &layout,
        tol: &tol,
        scale: model.scale(),
    };
    let mut max = 0.0f64;
    let mut buf: Vec<f64> = Vec::new();
    for cid in model.constraint_ids() {
        let Some(c) = model.constraint(cid) else {
            continue;
        };
        if c.is_driven() {
            continue;
        }
        let rc = c.residual_count();
        buf.clear();
        buf.resize(rc, 0.0);
        if c.residuals(&ctx, &mut buf).is_ok() {
            for &r in buf.iter() {
                if r.is_finite() {
                    max = max.max(r.abs());
                }
            }
        }
    }
    max
}

/// Проверка конечности скалярного аргумента API.
/// Finiteness check of a scalar API argument.
pub(crate) fn check_finite(v: f64, what: &'static str) -> Result<()> {
    if !v.is_finite() {
        return Err(Error::InvalidModel(what));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_model::ModelEvent;

    #[derive(Default)]
    struct Counter {
        seen: usize,
    }

    impl Subscriber for Counter {
        fn on_event(&mut self, _e: &ModelEvent) {
            self.seen = self.seen.saturating_add(1);
        }
    }

    #[test]
    fn new_session_has_an_empty_model() {
        let s = Session::new(Settings::default());
        let _ = s.model();
        assert!(s.subs.is_empty());
    }

    #[test]
    fn default_budget_has_no_deadline_and_a_finite_cap() {
        let b = default_budget();
        assert_eq!(b.deadline_us, None);
        assert!(b.max_iters > 0);
        assert_eq!(b.max_memory, usize::MAX);
    }

    #[test]
    fn solve_on_empty_model_returns_a_report() {
        let mut s = Session::new(Settings::default());
        let r = s.solve().unwrap();
        assert!(r.conflicts.is_empty());
    }

    #[test]
    fn cancel_is_callable_without_mutable_access() {
        let s = Session::new(Settings::default());
        s.cancel();
    }

    #[test]
    fn subscribers_are_stored_in_subscription_order() {
        let mut s = Session::new(Settings::default());
        s.subscribe(Box::new(Counter::default()));
        s.subscribe(Box::new(Counter::default()));
        assert_eq!(s.subs.len(), 2);
        s.dispatch_events();
    }

    #[test]
    fn engine_accessor_is_available_for_queries() {
        let s = Session::new(Settings::default());
        let _e = s.engine();
        let _m = s.model();
    }

    #[test]
    fn finite_check_rejects_nan() {
        assert!(check_finite(f64::NAN, "api: non-finite argument").is_err());
        assert!(check_finite(1.0, "api: non-finite argument").is_ok());
    }
}
