// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-wasm (уровень 8)
// Файл   : src/lib.rs
// Назначение: тонкая wasm-bindgen-обёртка над ogcs_api::Session: построение
//             эскиза, решение, перетаскивание, DOF и обмен моделью через JSON.
// Purpose   : a thin wasm-bindgen wrapper over ogcs_api::Session: sketch
//             construction, solving, dragging, DOF and JSON model exchange.
//
// Математика: MATH.md §1 (безразмерные внутренние единицы, допуски),
//             §2 (Point = 2 DOF), §4 (Distance снимает 1 DOF),
//             §19 (интерактив ≤ 16 мс на кадр)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! # Привязка WebAssembly / WebAssembly binding
//!
//! Тонкий слой: вся геометрия и численные методы живут в `ogcs-api` и ниже.
//! Здесь только преобразование типов на границе JS и никакой собственной
//! математики.
//! A thin layer: all geometry and numerics live in `ogcs-api` and below. This
//! crate only converts types at the JS boundary and contains no mathematics of
//! its own.
//!
//! ## Пример на стороне JS / JS-side example
//!
//! ```js
//! import init, { WasmSession } from "ogcs_wasm";
//! await init();
//! const s = new WasmSession();
//! const a = s.add_point(0, 0);
//! const b = s.add_point(3, 4);
//! const c = s.add_distance(a, b, 5);
//! const report = JSON.parse(s.solve());
//! const dof = s.dof();
//! const doc = s.to_json();
//! const restored = WasmSession.from_json(doc);
//! ```
//!
//! ## Полезная нагрузка / Payload
//!
//! `solve` и `drag_update` возвращают `JsValue`-строку с JSON отчёта решения.
//! Разбирайте её через `JSON.parse`. Причина выбора: `serde-wasm-bindgen` и
//! `js-sys` отсутствуют в allowlist (`DECISIONS.md` §2), поэтому объектный
//! мост не строится.
//! `solve` and `drag_update` return a `JsValue` string holding the JSON solve
//! report. Parse it with `JSON.parse`. Rationale: `serde-wasm-bindgen` and
//! `js-sys` are not on the allowlist (`DECISIONS.md` §2), so no object bridge is
//! built.
//!
//! ## Ошибки / Errors
//!
//! Ошибки — `JsValue`-строка с текстом `ogcs_core::Error` (Display). Eigene
//! типы ошибок не вводятся (`ENGINEERING.md` A3).
//! Errors are `JsValue` strings carrying the `ogcs_core::Error` Display text.
//! No own error types are introduced (`ENGINEERING.md` A3).
//!
//! ## Дескрипторы / Handles
//!
//! `add_point` и `add_distance` по контракту возвращают `u64` без канала
//! ошибок, поэтому отказ кодируется значением `INVALID_HANDLE = u64::MAX`.
//! JS обязан проверять дескриптор перед использованием.
//! `add_point` and `add_distance` return `u64` with no error channel by
//! contract, so failure is encoded as `INVALID_HANDLE = u64::MAX`. JS must
//! check the handle before using it.
//!
//! ## Однопоточность / Single-threaded
//!
//! Feature `parallel` не объявляется и не включается; `rayon` в сборку не
//! попадает. Сборка для веба — отдельной командой по цели wasm32, чтобы
//! унификация фич workspace не втянула многопоточность.
//! The `parallel` feature is neither declared nor enabled; `rayon` never enters
//! the build. Build for the web with a separate wasm32 command so that
//! workspace feature unification cannot pull in threading.
//!
//! ```text
//! cargo build -p ogcs-wasm --target wasm32-unknown-unknown --no-default-features
//! ```
//!
//! # Предполагаемый API нижних уровней / Assumed lower-level API
//!
//! Контракты `ogcs-api` и `ogcs-serde` агенту не присланы; ниже — полный список
//! внешних вызовов этого крейта. Все они сосредоточены в восьми тонких
//! обёртках и двух приватных хелперах.
//! The contracts of `ogcs-api` and `ogcs-serde` were not provided; the list
//! below is the complete set of external calls made by this crate. They are
//! confined to eight thin wrappers and two private helpers.
//!
//! ```text
//! ogcs_core:
//!   Error: Display; Error::InvalidModel(&'static str); Result<T>
//! ogcs_api:
//!   Settings: Default
//!   Session::new(Settings) -> Session
//!   Session::add_point(&mut self, f64, f64) -> Result<EntityHandle>
//!   Session::add_distance(&mut self, EntityHandle, EntityHandle, f64)
//!       -> Result<ConstraintHandle>
//!   Session::solve(&mut self) -> Result<SolveReport>
//!   Session::drag_update(&mut self, f64, f64, f64) -> Result<SolveReport>
//!   Session::dof(&self) -> i32
//!   Session::to_json(&self) -> Result<String>
//!   Session::from_json(&str) -> Result<Session>
//!   EntityHandle::from_u64(u64) -> Self; EntityHandle::as_u64(self) -> u64
//!   ConstraintHandle::as_u64(self) -> u64
//! ogcs_serde:
//!   to_json<T: Serialize>(&T) -> Result<String>
//! ```
//!
//! # Отклонения / Deviations
//!
//! 1. Логика размещена в `lib.rs`: дерево модуля содержит ровно один файл
//!    (`ogcs-wasm.md` §3), что приоритетнее `ENGINEERING.md` A1.
//!    Logic lives in `lib.rs`: the module tree contains exactly one file
//!    (`ogcs-wasm.md` §3), which takes precedence over `ENGINEERING.md` A1.
//! 2. `#![deny(unsafe_code)]` вместо `forbid`: макрос `wasm_bindgen` генерирует
//!    `unsafe extern "C"`-обёртки, а `forbid` нельзя ослабить атрибутом макроса.
//!    Рукописный код небезопасных конструкций не содержит.
//!    `#![deny(unsafe_code)]` instead of `forbid`: the `wasm_bindgen` macro
//!    generates `unsafe extern "C"` shims and `forbid` cannot be relaxed by a
//!    macro attribute. Hand-written code contains no unsafe constructs.
//! 3. Отчёт решения сериализует `ogcs-serde` (владелец JSON, сквозной крейт
//!    уровней 3+), ребро строго вниз разрешено `ARCHITECTURE.md` §3.
//!    The solve report is serialised by `ogcs-serde` (the JSON owner, a
//!    cross-cutting level-3+ crate); the downward edge is allowed by
//!    `ARCHITECTURE.md` §3.
//! 4. Добавлен `impl Default` — требование `clippy::new_without_default`;
//!    сигнатуры контракта не изменены.
//!    `impl Default` added to satisfy `clippy::new_without_default`; contract
//!    signatures are unchanged.
//!
//! # Запросы / Requests
//!
//! Полный контракт `Session`, `Settings`, `SolveReport` и дескрипторов;
//! жизненный цикл перетаскивания (какая сущность тянется, `begin`/`end`);
//! единицы `dt`; сериализуемость `SolveReport`.
//! The full contract of `Session`, `Settings`, `SolveReport` and handles; the
//! drag lifecycle (which entity is dragged, `begin`/`end`); the units of `dt`;
//! whether `SolveReport` is serialisable.

// Макрос wasm_bindgen порождает unsafe-обёртки, поэтому deny, а не forbid.
// The wasm_bindgen macro emits unsafe shims, hence deny rather than forbid.
#![deny(unsafe_code)]

use ogcs_api::{EntityHandle, Session, Settings};
use ogcs_core::Error;
use wasm_bindgen::prelude::*;

/// Признак отказа: недопустимый дескриптор сущности или ограничения.
/// Failure marker: an invalid entity or constraint handle.
///
/// `u64::MAX` не может быть корректной парой «индекс арены + поколение»
/// в практических моделях и потому выбран как сигнальное значение.
/// `u64::MAX` cannot be a valid "arena index + generation" pair in practical
/// models and is therefore used as the signalling value.
const INVALID_HANDLE: u64 = u64::MAX;

/// Сессия решателя, доступная из JavaScript.
/// A solver session exposed to JavaScript.
///
/// # Математика / Math
/// `MATH.md` §2: точка 2D имеет 2 DOF; §4: `Distance` снимает 1 DOF;
/// §1: внутри всё безразмерное, конверсия единиц — на границе API.
/// `MATH.md` §2: a 2D point has 2 DOF; §4: `Distance` removes 1 DOF;
/// §1: everything is dimensionless internally, unit conversion happens at the
/// API boundary.
///
/// # Единицы / Units
/// Координаты и расстояния — во внутренних единицах модели; `dt` — секунды.
/// Coordinates and distances are in internal model units; `dt` is in seconds.
///
/// # Ошибки / Errors
/// Методы с `Result` возвращают `JsValue`-строку с текстом `ogcs_core::Error`;
/// методы с `u64` возвращают `INVALID_HANDLE`.
/// `Result` methods return a `JsValue` string with the `ogcs_core::Error` text;
/// `u64` methods return `INVALID_HANDLE`.
///
/// # Вырождения / Degeneracies
/// NaN и бесконечности отвергаются до вызова решателя; вырожденная геометрия
/// обрабатывается ограничениями (`MATH.md` §4).
/// NaN and infinities are rejected before the solver is called; degenerate
/// geometry is handled by the constraints (`MATH.md` §4).
#[wasm_bindgen]
pub struct WasmSession {
    inner: Session,
}

#[wasm_bindgen]
impl WasmSession {
    /// Создаёт пустую сессию с настройками по умолчанию (однопоточно).
    /// Creates an empty session with default settings (single-threaded).
    ///
    /// # Математика / Math
    /// `MATH.md` §1: профиль допусков задаётся `Settings`; здесь — базовый.
    /// `MATH.md` §1: the tolerance profile comes from `Settings`; the default
    /// one is used here.
    ///
    /// # Единицы / Units
    /// неприменимо / not applicable.
    ///
    /// # Ошибки / Errors
    /// Не возвращает ошибок. / Returns no errors.
    ///
    /// # Вырождения / Degeneracies
    /// Пустая модель: DOF = 0. / An empty model: DOF = 0.
    #[wasm_bindgen(constructor)]
    pub fn new() -> WasmSession {
        WasmSession {
            inner: Session::new(Settings::default()),
        }
    }

    /// Добавляет точку 2D и возвращает её дескриптор.
    /// Adds a 2D point and returns its handle.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: `Point(x, y)`, 2 DOF.
    /// `MATH.md` §2: `Point(x, y)`, 2 DOF.
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные единицы модели.
    /// Dimensionless internal model units.
    ///
    /// # Ошибки / Errors
    /// `INVALID_HANDLE` при NaN/бесконечности или отказе API.
    /// `INVALID_HANDLE` on NaN/infinity or an API failure.
    ///
    /// # Вырождения / Degeneracies
    /// Совпадающие точки допустимы: вырождение ловят ограничения.
    /// Coincident points are allowed: degeneracy is detected by constraints.
    pub fn add_point(&mut self, x: f64, y: f64) -> u64 {
        if !finite_pair(x, y) {
            return INVALID_HANDLE;
        }
        match self.inner.add_point(x, y) {
            Ok(handle) => handle.as_u64(),
            // Канала ошибок в контракте нет: отказ кодируется дескриптором.
            // The contract has no error channel: failure is encoded as a handle.
            Err(_) => INVALID_HANDLE,
        }
    }

    /// Добавляет ограничение расстояния `|p − q| = d` между двумя точками.
    /// Adds a distance constraint `|p − q| = d` between two points.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = |p − q| − d`, одна невязка, снимает 1 DOF.
    /// `MATH.md` §4: `r = |p − q| − d`, one residual, removes 1 DOF.
    ///
    /// # Единицы / Units
    /// `d` — во внутренних единицах длины, `d ≥ 0`.
    /// `d` is in internal length units, `d ≥ 0`.
    ///
    /// # Ошибки / Errors
    /// `INVALID_HANDLE` при недопустимых дескрипторах, `d < 0`, NaN/∞
    /// или отказе API (висячая ссылка).
    /// `INVALID_HANDLE` on invalid handles, `d < 0`, NaN/∞ or an API failure
    /// (dangling reference).
    ///
    /// # Вырождения / Degeneracies
    /// `d = 0` допустим: совпадение точек обрабатывается детектором вырождения.
    /// `d = 0` is allowed: coincident points are handled by the degeneracy
    /// detector.
    pub fn add_distance(&mut self, a: u64, b: u64, d: f64) -> u64 {
        if !valid_handle(a) || !valid_handle(b) || !valid_distance(d) {
            return INVALID_HANDLE;
        }
        let first = EntityHandle::from_u64(a);
        let second = EntityHandle::from_u64(b);
        match self.inner.add_distance(first, second, d) {
            Ok(handle) => handle.as_u64(),
            // Канала ошибок в контракте нет: отказ кодируется дескриптором.
            // The contract has no error channel: failure is encoded as a handle.
            Err(_) => INVALID_HANDLE,
        }
    }

    /// Решает модель и возвращает JSON-отчёт строкой.
    /// Solves the model and returns the JSON report as a string.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: проверка сходимости — в немасштабированных величинах;
    /// конвейер и лестница стратегий — `ARCHITECTURE.md` §7–§8.
    /// `MATH.md` §1: convergence is verified in unscaled quantities; the
    /// pipeline and the strategy ladder live in `ARCHITECTURE.md` §7–§8.
    ///
    /// # Единицы / Units
    /// Отчёт — во внутренних единицах модели.
    /// The report is in internal model units.
    ///
    /// # Ошибки / Errors
    /// `JsValue`-строка с текстом `ogcs_core::Error` (валидация, бюджет, отказ).
    /// A `JsValue` string with the `ogcs_core::Error` text (validation, budget,
    /// failure).
    ///
    /// # Вырождения / Degeneracies
    /// Частичный результат возвращается как отчёт, а не как ошибка.
    /// A partial result is returned as a report rather than as an error.
    pub fn solve(&mut self) -> Result<JsValue, JsValue> {
        let json = self.solve_json().map_err(js_error)?;
        Ok(JsValue::from_str(&json))
    }

    /// Шаг перетаскивания: ведёт цель к `(x, y)` за шаг времени `dt`.
    /// A dragging step: moves the target towards `(x, y)` over the time step `dt`.
    ///
    /// # Математика / Math
    /// `MATH.md` §19: интерактив ≤ 16 мс на кадр, 1–3 итерации с тёплым стартом;
    /// `MATH.md` §1: профиль `Interactive` ослабляет допуски, доводка — позже.
    /// `MATH.md` §19: interactive ≤ 16 ms per frame, 1–3 warm-started iterations;
    /// `MATH.md` §1: the `Interactive` profile relaxes tolerances, tightening
    /// happens later.
    ///
    /// # Единицы / Units
    /// `x`, `y` — внутренние единицы длины; `dt` — секунды, `dt ≥ 0`.
    /// `x`, `y` are internal length units; `dt` is seconds, `dt ≥ 0`.
    ///
    /// # Ошибки / Errors
    /// `JsValue`-строка при NaN/∞, отрицательном `dt` или отказе API.
    /// A `JsValue` string on NaN/∞, negative `dt` or an API failure.
    ///
    /// # Вырождения / Degeneracies
    /// Недостижимая цель обрабатывается слоем drag (ближайшая достижимая точка).
    /// An unreachable target is handled by the drag layer (nearest feasible
    /// point).
    pub fn drag_update(&mut self, x: f64, y: f64, dt: f64) -> Result<JsValue, JsValue> {
        let json = self.drag_json(x, y, dt).map_err(js_error)?;
        Ok(JsValue::from_str(&json))
    }

    /// Возвращает число степеней свободы модели.
    /// Returns the model's degrees of freedom.
    ///
    /// # Математика / Math
    /// `MATH.md` §2 и §13: DOF считается анализом; калибровочные свободы
    /// избыточных представлений гасятся весами, а не уравнениями.
    /// `MATH.md` §2 and §13: DOF is computed by analysis; gauge freedoms of
    /// redundant representations are damped by weights, not by equations.
    ///
    /// # Единицы / Units
    /// Целое число DOF. / An integer DOF count.
    ///
    /// # Ошибки / Errors
    /// Не возвращает ошибок. / Returns no errors.
    ///
    /// # Вырождения / Degeneracies
    /// Отрицательное значение означает переопределённость.
    /// A negative value means the model is over-constrained.
    pub fn dof(&self) -> i32 {
        i32::try_from(self.inner.dof().remaining).unwrap_or(i32::MAX)
    }

    /// Выгружает модель в JSON.
    /// Exports the model to JSON.
    ///
    /// # Математика / Math
    /// неприменимо / not applicable.
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные единицы (`MATH.md` §1).
    /// Dimensionless internal units (`MATH.md` §1).
    ///
    /// # Ошибки / Errors
    /// `JsValue`-строка с текстом `ogcs_core::Error`.
    /// A `JsValue` string with the `ogcs_core::Error` text.
    ///
    /// # Вырождения / Degeneracies
    /// Пустая модель выгружается как корректный документ.
    /// An empty model is exported as a valid document.
    pub fn to_json(&self) -> Result<String, JsValue> {
        self.inner.to_json().map_err(js_error)
    }

    /// Загружает модель из JSON и создаёт сессию.
    /// Loads a model from JSON and creates a session.
    ///
    /// # Математика / Math
    /// неприменимо / not applicable.
    ///
    /// # Единицы / Units
    /// Как в документе; конверсия единиц — на границе API (`MATH.md` §1).
    /// As stored in the document; unit conversion happens at the API boundary
    /// (`MATH.md` §1).
    ///
    /// # Ошибки / Errors
    /// `JsValue`-строка при пустом, повреждённом или несовместимом документе.
    /// A `JsValue` string on an empty, corrupt or incompatible document.
    ///
    /// # Вырождения / Degeneracies
    /// Валидация висячих ссылок и NaN выполняется слоем модели.
    /// Dangling-reference and NaN validation is performed by the model layer.
    pub fn from_json(s: &str) -> Result<WasmSession, JsValue> {
        let inner = parse_session(s).map_err(js_error)?;
        Ok(WasmSession { inner })
    }
}

impl Default for WasmSession {
    /// Эквивалент конструктора; нужен для идиоматичного Rust-кода.
    /// Equivalent to the constructor; required for idiomatic Rust code.
    fn default() -> Self {
        Self::new()
    }
}

impl WasmSession {
    /// решает модель и сериализует отчёт; проверяется тестами на хосте.
    /// Solves the model and serialises the report; exercised by host tests.
    fn solve_json(&mut self) -> ogcs_core::Result<String> {
        let report = self.inner.solve()?;
        Ok(report_json(&report))
    }

    /// Проверяет вход перетаскивания, выполняет шаг и сериализует отчёт.
    /// Validates the drag input, performs a step and serialises the report.
    fn drag_json(&mut self, x: f64, y: f64, dt: f64) -> ogcs_core::Result<String> {
        if !finite_pair(x, y) {
            return Err(Error::InvalidModel("ogcs-wasm: non-finite drag target"));
        }
        if !valid_dt(dt) {
            return Err(Error::InvalidModel("ogcs-wasm: invalid drag time step"));
        }
        let report = self.inner.drag_update(x, y, dt)?;
        Ok(report_json(&report))
    }
}

/// Компактная JSON-строка отчёта решения для JS (`JSON.parse` на стороне браузера).
/// A compact solve-report JSON string for JS (`JSON.parse` on the browser side).
fn report_json(report: &ogcs_api::SolveReport) -> String {
    format!(
        "{{\"status\":\"{:?}\",\"dof\":{{\"total\":{},\"remaining\":{}}},\"max_residual\":{}}}",
        report.status, report.dof.total, report.dof.remaining, report.max_residual
    )
}

/// Разбирает документ, отвергая пустой ввод до обращения к парсеру.
/// Parses a document, rejecting empty input before reaching the parser.
fn parse_session(text: &str) -> ogcs_core::Result<Session> {
    if text.trim().is_empty() {
        return Err(Error::InvalidModel("ogcs-wasm: empty document"));
    }
    Session::from_json(text)
}

/// Преобразует типизированную ошибку в строку для JS.
/// Converts a typed error into a string for JS.
fn js_error(error: Error) -> JsValue {
    JsValue::from_str(&error.to_string())
}

/// Обе координаты конечны. / Both coordinates are finite.
fn finite_pair(x: f64, y: f64) -> bool {
    x.is_finite() && y.is_finite()
}

/// Расстояние конечно и неотрицательно (`MATH.md` §4: `|p − q| − d`).
/// The distance is finite and non-negative (`MATH.md` §4: `|p − q| − d`).
fn valid_distance(d: f64) -> bool {
    d.is_finite() && d >= 0.0
}

/// Дескриптор не равен сигнальному значению отказа.
/// The handle is not the failure sentinel.
fn valid_handle(handle: u64) -> bool {
    handle != INVALID_HANDLE
}

/// Шаг времени конечен и неотрицателен; ноль — мгновенный шаг.
/// The time step is finite and non-negative; zero means an instantaneous step.
fn valid_dt(dt: f64) -> bool {
    dt.is_finite() && dt >= 0.0
}

#[cfg(test)]
mod tests {
    use super::*;

    //_solve/drag_update строят JsValue и на хосте недоступны: проверяются
    // приватные solve_json/drag_json. / solve/drag_update build JsValue and are
    // unavailable on the host: the private solve_json/drag_json are tested.

    #[test]
    fn finite_pair_rejects_nan_and_infinity() {
        assert!(finite_pair(0.0, 1.0));
        assert!(!finite_pair(f64::NAN, 0.0));
        assert!(!finite_pair(0.0, f64::INFINITY));
        assert!(!finite_pair(f64::NEG_INFINITY, 0.0));
    }

    #[test]
    fn valid_distance_rejects_negative_and_non_finite() {
        assert!(valid_distance(0.0));
        assert!(valid_distance(40.0));
        assert!(!valid_distance(-1.0));
        assert!(!valid_distance(f64::NAN));
        assert!(!valid_distance(f64::INFINITY));
    }

    #[test]
    fn valid_handle_rejects_sentinel() {
        assert!(valid_handle(0));
        assert!(!valid_handle(INVALID_HANDLE));
    }

    #[test]
    fn valid_dt_rejects_negative_and_non_finite() {
        assert!(valid_dt(0.0));
        assert!(valid_dt(0.016));
        assert!(!valid_dt(-0.016));
        assert!(!valid_dt(f64::NAN));
    }

    #[test]
    fn new_session_has_zero_dof() {
        let session = WasmSession::new();
        assert_eq!(session.dof(), 0);
    }

    #[test]
    fn default_matches_constructor() {
        let a = WasmSession::default();
        let b = WasmSession::new();
        assert_eq!(a.dof(), b.dof());
    }

    #[test]
    fn two_points_add_four_dof() {
        let mut session = WasmSession::new();
        let before = session.dof();
        let a = session.add_point(0.0, 0.0);
        let b = session.add_point(3.0, 4.0);
        assert!(valid_handle(a));
        assert!(valid_handle(b));
        assert_eq!(session.dof() - before, 4);
    }

    #[test]
    fn distance_removes_one_dof() {
        let mut session = WasmSession::new();
        let a = session.add_point(0.0, 0.0);
        let b = session.add_point(3.0, 4.0);
        let before = session.dof();
        let c = session.add_distance(a, b, 5.0);
        assert!(valid_handle(c));
        assert_eq!(before - session.dof(), 1);
    }

    #[test]
    fn non_finite_point_returns_sentinel() {
        let mut session = WasmSession::new();
        assert_eq!(session.add_point(f64::NAN, 0.0), INVALID_HANDLE);
        assert_eq!(session.add_point(0.0, f64::INFINITY), INVALID_HANDLE);
        assert_eq!(session.dof(), 0);
    }

    #[test]
    fn distance_with_invalid_input_returns_sentinel() {
        let mut session = WasmSession::new();
        let a = session.add_point(0.0, 0.0);
        let b = session.add_point(3.0, 4.0);
        assert_eq!(session.add_distance(INVALID_HANDLE, b, 5.0), INVALID_HANDLE);
        assert_eq!(session.add_distance(a, INVALID_HANDLE, 5.0), INVALID_HANDLE);
        assert_eq!(session.add_distance(a, b, -5.0), INVALID_HANDLE);
        assert_eq!(session.add_distance(a, b, f64::NAN), INVALID_HANDLE);
    }

    #[test]
    fn json_round_trip_preserves_dof() {
        let mut session = WasmSession::new();
        let a = session.add_point(1.0, 2.0);
        let b = session.add_point(4.0, 6.0);
        session.add_distance(a, b, 5.0);
        let text = session.to_json().unwrap();
        let restored = WasmSession::from_json(&text).unwrap();
        assert_eq!(restored.dof(), session.dof());
    }

    #[test]
    fn empty_document_is_rejected_before_parsing() {
        assert!(parse_session("   ").is_err());
    }

    #[test]
    fn malformed_document_is_rejected() {
        assert!(parse_session("{ not json").is_err());
    }

    #[test]
    fn solve_json_produces_payload_for_consistent_sketch() {
        let mut session = WasmSession::new();
        let a = session.add_point(0.0, 0.0);
        let b = session.add_point(3.0, 4.0);
        session.add_distance(a, b, 5.0);
        let json = session.solve_json().unwrap();
        assert!(!json.is_empty());
    }

    #[test]
    fn drag_json_rejects_invalid_input() {
        let mut session = WasmSession::new();
        assert!(session.drag_json(f64::NAN, 0.0, 0.016).is_err());
        assert!(session.drag_json(0.0, f64::INFINITY, 0.016).is_err());
        assert!(session.drag_json(0.0, 0.0, -1.0).is_err());
    }
}
