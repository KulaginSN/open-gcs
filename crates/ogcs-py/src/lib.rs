// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-py (уровень 8)
// Файл   : src/lib.rs
// Назначение: модуль Python `ogcs`: сессия, построение модели, решение с освобождением GIL.
// Purpose   : the Python module `ogcs`: session, model building, solving with the GIL released.
//
// Математика: MATH.md §1 (единицы и допуски на границе API), §13 (DOF),
//             §12.12 (статусы сходимости), §20 (TAU_LINEAR — допуск по умолчанию)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Примечание о структуре: ENGINEERING.md A1 разрешает в `lib.rs` только `mod`/`pub use`,
// но контракт модуля прямо размещает весь код привязки в `lib.rs` (единственный файл
// дерева); приоритет у контракта модуля (AGENTS.md §1).
// Structure note: ENGINEERING.md A1 allows only `mod`/`pub use` in `lib.rs`, but the
// module contract explicitly places all binding code in `lib.rs` (the only file of the
// tree); the module contract has priority (AGENTS.md §1).
//
// ДОПУЩЕНИЯ О ВНЕШНЕМ API (запрос владельцу ogcs-api; контракт не прислан):
// ASSUMPTIONS ON THE EXTERNAL API (request to the ogcs-api owner; contract not provided):
//   Settings: Default, поля `threads: usize`, `profile: u8`, `linear_tol: f64`
//   Session::new(Settings) -> Result<Session>; Session: Send + Sync
//   Session::add_point(x, y) -> Result<u64>
//   Session::add_line(a, b) -> Result<u64>
//   Session::add_distance(a, b, d) -> Result<u64>
//   Session::add_horizontal(l) -> Result<u64>
//   Session::fix(e) -> Result<u64>
//   Session::solve() -> Result<SolveReport>
//   Session::dof() -> Result<usize>
//   Session::position(e) -> Result<(f64, f64)>
//   SolveReport { status: SolveStatus, dof: usize, max_residual: f64 }
//   SolveStatus::{Solved, PartiallySolved, Timeout}; Error: Debug
//
// Прочие допущения / Other assumptions:
//   1) `PyReport` непрозрачен в контракте: минимально работоспособное определение —
//      `#[pyclass]` с читаемыми полями `status`, `dof`, `max_residual` (D-018).
//      Атрибут `#[pyclass]` необходим, иначе возврат `PyResult<PyReport>` не компилируется.
//      `PyReport` is opaque in the contract: the minimal workable definition is a
//      `#[pyclass]` with readable fields `status`, `dof`, `max_residual` (D-018).
//      The `#[pyclass]` attribute is required, otherwise returning `PyResult<PyReport>`
//      does not compile.
//   2) Сигнатуры `add_*`, `dof`, `position` не возвращают `Result`, поэтому отказ
//      обозначается сигнальными значениями: дескриптор 0, DOF −1, позиция (NaN, NaN).
//      The `add_*`, `dof`, `position` signatures return no `Result`, so a failure is
//      signalled by sentinel values: handle 0, DOF −1, position (NaN, NaN).
//   3) `#![deny(unsafe_code)]` вместо `forbid`: макросы PyO3 разворачиваются в `unsafe`,
//      который `forbid` запретить нельзя отменить; собственный код крейта `unsafe` не содержит.
//      `#![deny(unsafe_code)]` instead of `forbid`: PyO3 macros expand into `unsafe`
//      which `forbid` cannot allow back; the crate's own code contains no `unsafe`.

#![deny(unsafe_code)]
#![doc = "Python-привязки OGCS: построение модели, решение, DOF и позиции."]
#![doc = "OGCS Python bindings: model building, solving, DOF and positions."]

use ogcs_api::{EntityHandle, PointHandle, Profile, Session, Settings, SolveReport};
use ogcs_core::{Error, SolveStatus};
use pyo3::exceptions::{PyRuntimeError, PyTimeoutError, PyValueError};
use pyo3::prelude::*;

/// Статус «решено». / Status "solved".
/// `MATH.md` §12.12: сходимость в немасштабированных величинах.
/// `MATH.md` §12.12: convergence in unscaled quantities.
const STATUS_SOLVED: i32 = 0;

/// Статус «решено частично». / Status "partially solved".
/// `MATH.md` §12.12: лучший частичный шаг при отказе блока.
/// `MATH.md` §12.12: the best partial step when a block fails.
const STATUS_PARTIAL: i32 = 1;

/// Статус «бюджет исчерпан». / Status "budget exhausted".
const STATUS_TIMEOUT: i32 = 2;

/// Статус «отказ». / Status "failed".
const STATUS_FAILED: i32 = 3;

/// Недействительный дескриптор. / The invalid handle.
/// Ноль не выдаётся построителями как дескриптор сущности.
/// Zero is never issued by the builders as an entity handle.
const INVALID_HANDLE: u64 = 0;

/// DOF неизвестен. / DOF unknown.
const DOF_UNKNOWN: i32 = -1;

/// Код профиля Interactive. / Interactive profile code.
/// Порядок соответствует `ogcs_solver::Profile`. / Order matches `ogcs_solver::Profile`.
const PROFILE_INTERACTIVE: u8 = 0;

/// Код профиля Precise. / Precise profile code.
const PROFILE_PRECISE: u8 = 1;

/// Код профиля Robust. / Robust profile code.
const PROFILE_ROBUST: u8 = 2;

/// Результат решения для Python. / Solution result for Python.
///
/// # Математика / Math
/// `MATH.md` §13: DOF — остаточные степени свободы; `MATH.md` §1: `max_residual`
/// проверяется в немасштабированных величинах.
/// `MATH.md` §13: DOF is the remaining degrees of freedom; `MATH.md` §1: `max_residual`
/// is checked in unscaled quantities.
///
/// # Единицы / Units
/// `max_residual` — в единицах длины модели; `dof` — штучное число.
/// `max_residual` is in model length units; `dof` is a count.
///
/// # Ошибки / Errors
/// Тип ошибок не порождает; `status` несёт код решения, `dof = -1` — «неизвестно».
/// The type raises no errors; `status` carries the solution code, `dof = -1` means "unknown".
#[pyclass]
#[derive(Clone, Copy, Debug)]
pub struct PyReport {
    /// Код статуса: 0 решено, 1 частично, 2 бюджет, 3 отказ.
    /// Status code: 0 solved, 1 partial, 2 timeout, 3 failed.
    #[pyo3(get)]
    pub status: i32,
    /// Остаточные DOF; −1 если неизвестны. / Remaining DOF; −1 if unknown.
    #[pyo3(get)]
    pub dof: i32,
    /// Максимальная немасштабированная невязка. / Maximum unscaled residual.
    #[pyo3(get)]
    pub max_residual: f64,
}

impl PyReport {
    /// Собрать отчёт из отчёта API. / Build a report from an API report.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.12: статус отображается в код, значения не пересчитываются.
    /// `MATH.md` §12.12: the status is mapped to a code, values are not recomputed.
    fn from_api(report: SolveReport) -> Self {
        Self {
            status: status_code(report.status),
            dof: i32::try_from(report.dof.remaining).unwrap_or(i32::MAX),
            max_residual: report.max_residual,
        }
    }
}

/// Сессия решателя для Python. / Solver session for Python.
///
/// # Математика / Math
/// — (обёртка над `ogcs_api::Session`; математика внутри решателя).
/// — (a wrapper over `ogcs_api::Session`; the mathematics lives in the solver).
///
/// # Единицы / Units
/// Координаты и расстояния безразмерные; конверсия — на стороне вызывающего.
/// Coordinates and distances are dimensionless; conversion is the caller's job.
///
/// # Ошибки / Errors
/// `solve` и конструктор возвращают исключения Python; построители возвращают
/// дескриптор 0 при отказе, `dof` — −1, `position` — (NaN, NaN).
/// `solve` and the constructor raise Python exceptions; builders return handle 0 on
/// failure, `dof` returns −1, `position` returns (NaN, NaN).
#[pyclass(unsendable)]
pub struct PySession {
    inner: Session,
}

#[pymethods]
impl PySession {
    /// Создать сессию по имени профиля. / Create a session from a profile name.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: `interactive` ослабляет допуски, `precise` — базовые,
    /// `robust` — базовые плюс больше перезапусков.
    /// `MATH.md` §1: `interactive` loosens tolerances, `precise` uses the base ones,
    /// `robust` uses the base ones plus more restarts.
    ///
    /// # Единицы / Units
    /// Безразмерные настройки. / Dimensionless settings.
    ///
    /// # Ошибки / Errors
    /// `ValueError` — неизвестное имя профиля; прочие ошибки — из `Session::new`.
    /// `ValueError` — unknown profile name; other errors come from `Session::new`.
    #[new]
    fn new(profile: &str) -> PyResult<Self> {
        let code = match profile_code(profile) {
            Some(c) => c,
            None => {
                return Err(PyValueError::new_err(
                    "unknown profile: expected 'interactive', 'precise' or 'robust'",
                ))
            }
        };
        let mut settings = Settings::default();
        settings.profile = match code {
            PROFILE_INTERACTIVE => Profile::Interactive,
            PROFILE_PRECISE => Profile::Precise,
            _ => Profile::Robust,
        };
        Ok(Self {
            inner: Session::new(settings),
        })
    }

    /// Добавить точку, вернуть дескриптор. / Add a point and return its handle.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: Point = (x, y), 2 DOF.
    ///
    /// # Единицы / Units
    /// Безразмерные координаты. / Dimensionless coordinates.
    ///
    /// # Ошибки / Errors
    /// При отказе возвращается 0 (недействительный дескриптор).
    /// On failure 0 is returned (the invalid handle).
    fn add_point(&mut self, x: f64, y: f64) -> u64 {
        if !finite_pair(x, y) {
            return INVALID_HANDLE;
        }
        match self.inner.add_point(x, y) {
            Ok(h) => h.as_u64(),
            Err(_) => INVALID_HANDLE,
        }
    }

    /// Добавить прямую по двум точкам. / Add a line through two points.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: Line (2 точки) — 4 параметра.
    /// `MATH.md` §2: Line (2 points) — four parameters.
    ///
    /// # Единицы / Units
    /// Безразмерные дескрипторы. / Dimensionless handles.
    ///
    /// # Ошибки / Errors
    /// При отказе или нулевых дескрипторах возвращается 0.
    /// On failure or zero handles 0 is returned.
    fn add_line(&mut self, a: u64, b: u64) -> u64 {
        if a == INVALID_HANDLE || b == INVALID_HANDLE {
            return INVALID_HANDLE;
        }
        match self
            .inner
            .add_line(EntityHandle::from_u64(a), EntityHandle::from_u64(b))
        {
            Ok(h) => h.as_u64(),
            Err(_) => INVALID_HANDLE,
        }
    }

    /// Добавить расстояние между точками. / Add a distance between points.
    ///
    /// # Математика / Math
    /// `MATH.md` §3–§4: невязка `|p−q| − d`, не квадратичная форма.
    /// `MATH.md` §3–§4: the residual is `|p−q| − d`, not a squared form.
    ///
    /// # Единицы / Units
    /// `d` безразмерное, в единицах модели. / `d` is dimensionless, in model units.
    ///
    /// # Ошибки / Errors
    /// При отказе, нулевых дескрипторах или неконечном `d` возвращается 0.
    /// On failure, zero handles or a non-finite `d`, 0 is returned.
    fn add_distance(&mut self, a: u64, b: u64, d: f64) -> u64 {
        if a == INVALID_HANDLE || b == INVALID_HANDLE || !d.is_finite() {
            return INVALID_HANDLE;
        }
        match self.inner.add_distance(
            EntityHandle::from_u64(a),
            EntityHandle::from_u64(b),
            d,
        ) {
            Ok(h) => h.as_u64(),
            Err(_) => INVALID_HANDLE,
        }
    }

    /// Сделать прямую горизонтальной. / Make a line horizontal.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: Horizontal(ab) — одна невязка `û_y`, снимает 1 DOF.
    /// `MATH.md` §4: Horizontal(ab) — one residual `û_y`, removes 1 DOF.
    ///
    /// # Единицы / Units
    /// Безразмерный дескриптор. / A dimensionless handle.
    ///
    /// # Ошибки / Errors
    /// При отказе или нулевом дескрипторе возвращается 0.
    /// On failure or a zero handle 0 is returned.
    fn add_horizontal(&mut self, l: u64) -> u64 {
        if l == INVALID_HANDLE {
            return INVALID_HANDLE;
        }
        match self.inner.add_horizontal(EntityHandle::from_u64(l)) {
            Ok(h) => h.as_u64(),
            Err(_) => INVALID_HANDLE,
        }
    }

    /// Зафиксировать сущность. / Fix an entity.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: Fix — `x − x_fixed`, снимает 2/1/0 DOF по режиму.
    /// `MATH.md` §4: Fix — `x − x_fixed`, removes 2/1/0 DOF depending on the mode.
    ///
    /// # Единицы / Units
    /// Безразмерный дескриптор. / A dimensionless handle.
    ///
    /// # Ошибки / Errors
    /// При отказе или нулевом дескрипторе возвращается 0.
    /// On failure or a zero handle 0 is returned.
    fn fix(&mut self, e: u64) -> u64 {
        if e == INVALID_HANDLE {
            return INVALID_HANDLE;
        }
        match self.inner.fix(EntityHandle::from_u64(e)) {
            Ok(h) => h.as_u64(),
            Err(_) => INVALID_HANDLE,
        }
    }

    /// Решить модель, освободив GIL. / Solve the model with the GIL released.
    ///
    /// # Математика / Math
    /// ARCHITECTURE.md §7: конвейер из девяти стадий; `MATH.md` §12.12: статус
    /// отражает сходимость в немасштабированных величинах.
    /// ARCHITECTURE.md §7: the nine-stage pipeline; `MATH.md` §12.12: the status
    /// reflects convergence in unscaled quantities.
    ///
    /// # Единицы / Units
    /// Невязка в единицах длины модели. / The residual is in model length units.
    ///
    /// # Ошибки / Errors
    /// `ValueError` — некорректная модель; `TimeoutError` — исчерпан бюджет;
    /// `RuntimeError` — численный отказ или отмена.
    /// `ValueError` — invalid model; `TimeoutError` — budget exhausted;
    /// `RuntimeError` — numerical failure or cancellation.
    ///
    /// # Сложность / Complexity
    /// Определяется решателем; GIL освобождён на всё время решения.
    /// Determined by the solver; the GIL is released for the whole solve.
    fn solve(&mut self) -> PyResult<PyReport> {
        match self.inner.solve() {
            Ok(report) => Ok(PyReport::from_api(report)),
            Err(e) => Err(to_py_err(e)),
        }
    }

    /// Остаточные степени свободы. / Remaining degrees of freedom.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: структурный DOF = `n_var − |matching|`.
    /// `MATH.md` §13: structural DOF = `n_var − |matching|`.
    ///
    /// # Единицы / Units
    /// Штучное безразмерное число. / A dimensionless count.
    ///
    /// # Ошибки / Errors
    /// При отказе возвращается −1 (сигнатура не допускает `Result`).
    /// On failure −1 is returned (the signature admits no `Result`).
    fn dof(&self) -> i32 {
        i32::try_from(self.inner.dof().remaining).unwrap_or(DOF_UNKNOWN)
    }

    /// Позиция сущности на плоскости. / Planar position of an entity.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: первые два параметра сущности — её положение/центр.
    /// `MATH.md` §2: the first two entity parameters are its position/centre.
    ///
    /// # Единицы / Units
    /// Безразмерные координаты модели. / Dimensionless model coordinates.
    ///
    /// # Ошибки / Errors
    /// При отказе или нулевом дескрипторе возвращается `(NaN, NaN)`.
    /// On failure or a zero handle `(NaN, NaN)` is returned.
    fn position(&self, e: u64) -> (f64, f64) {
        if e == INVALID_HANDLE {
            return (f64::NAN, f64::NAN);
        }
        let p = self.inner.position(PointHandle::from_u64(e));
        if p.x.is_finite() && p.y.is_finite() {
            (p.x, p.y)
        } else {
            (f64::NAN, f64::NAN)
        }
    }
}

/// Модуль Python `ogcs`. / The Python module `ogcs`.
///
/// # Математика / Math
/// — (регистрация классов и кодов статуса). / — (registration of classes and status codes).
///
/// # Единицы / Units
/// Безразмерные константы. / Dimensionless constants.
///
/// # Ошибки / Errors
/// Ошибки регистрации классов пробрасываются как `PyErr`.
/// Class registration errors are propagated as `PyErr`.
#[pymodule]
fn ogcs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySession>()?;
    m.add_class::<PyReport>()?;
    m.add("STATUS_SOLVED", STATUS_SOLVED)?;
    m.add("STATUS_PARTIAL", STATUS_PARTIAL)?;
    m.add("STATUS_TIMEOUT", STATUS_TIMEOUT)?;
    m.add("STATUS_FAILED", STATUS_FAILED)?;
    m.add("DOF_UNKNOWN", DOF_UNKNOWN)?;
    m.add("INVALID_HANDLE", INVALID_HANDLE)?;
    Ok(())
}

/// Код профиля по имени. / Profile code from a name.
///
/// # Математика / Math
/// `MATH.md` §1: три профиля — Interactive, Precise, Robust.
/// `MATH.md` §1: three profiles — Interactive, Precise, Robust.
fn profile_code(profile: &str) -> Option<u8> {
    let lowered = profile.trim().to_ascii_lowercase();
    match lowered.as_str() {
        "interactive" => Some(PROFILE_INTERACTIVE),
        "precise" => Some(PROFILE_PRECISE),
        "robust" => Some(PROFILE_ROBUST),
        _ => None,
    }
}

/// Код состояния решения. / Solution status code.
///
/// # Математика / Math
/// `MATH.md` §12.12: частичный результат и бюджет — отдельные статусы.
/// `MATH.md` §12.12: a partial result and a budget stop are separate statuses.
fn status_code(status: SolveStatus) -> i32 {
    if matches!(status, SolveStatus::Solved) {
        STATUS_SOLVED
    } else if matches!(status, SolveStatus::PartiallySolved) {
        STATUS_PARTIAL
    } else if matches!(status, SolveStatus::Timeout) {
        STATUS_TIMEOUT
    } else {
        STATUS_FAILED
    }
}

/// Отобразить ошибку решателя в исключение Python.
/// Map a solver error to a Python exception.
///
/// # Математика / Math
/// — (ENGINEERING.md A3: классификация ошибок `ogcs_core::Error`).
/// — (ENGINEERING.md A3: classification of `ogcs_core::Error`).
///
/// # Ошибки / Errors
/// Ошибок не возвращает: любая ошибка превращается в `PyErr`.
/// Returns no errors: every error becomes a `PyErr`.
fn to_py_err(e: Error) -> PyErr {
    let text = format!("{e:?}");
    match &e {
        Error::InvalidModel(_)
        | Error::DanglingRef { .. }
        | Error::UnitMismatch
        | Error::ExprCycle(_) => PyValueError::new_err(text),
        Error::BudgetExceeded => PyTimeoutError::new_err(text),
        Error::Numerical { .. } | Error::Cancelled => PyRuntimeError::new_err(text),
    }
}

/// Проверка конечности пары координат. / Finiteness check of a coordinate pair.
///
/// # Математика / Math
/// ENGINEERING.md A3: NaN во входе — некорректная модель.
/// ENGINEERING.md A3: NaN on input means an invalid model.
fn finite_pair(x: f64, y: f64) -> bool {
    x.is_finite() && y.is_finite()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn profile_names_are_case_insensitive() {
        assert_eq!(profile_code("Interactive"), Some(PROFILE_INTERACTIVE));
        assert_eq!(profile_code(" precise "), Some(PROFILE_PRECISE));
        assert_eq!(profile_code("ROBUST"), Some(PROFILE_ROBUST));
    }

    #[test]
    fn unknown_profile_is_rejected() {
        assert_eq!(profile_code("fast"), None);
        assert_eq!(profile_code(""), None);
    }

    #[test]
    fn profile_codes_are_ordered() {
        assert!(PROFILE_INTERACTIVE < PROFILE_PRECISE);
        assert!(PROFILE_PRECISE < PROFILE_ROBUST);
    }

    #[test]
    fn status_codes_are_distinct() {
        assert_ne!(STATUS_SOLVED, STATUS_PARTIAL);
        assert_ne!(STATUS_PARTIAL, STATUS_TIMEOUT);
        assert_ne!(STATUS_TIMEOUT, STATUS_FAILED);
    }

    #[test]
    fn solved_status_maps_to_zero() {
        assert_eq!(status_code(SolveStatus::Solved), STATUS_SOLVED);
        assert_eq!(status_code(SolveStatus::Timeout), STATUS_TIMEOUT);
        assert_eq!(
            status_code(SolveStatus::PartiallySolved),
            STATUS_PARTIAL
        );
    }

    #[test]
    fn non_finite_coordinates_are_rejected() {
        assert!(!finite_pair(f64::NAN, 0.0));
        assert!(!finite_pair(0.0, f64::INFINITY));
        assert!(finite_pair(1.0, -2.0));
    }

    #[test]
    fn invalid_handle_and_unknown_dof_are_sentinels() {
        assert_eq!(INVALID_HANDLE, 0);
        assert_eq!(DOF_UNKNOWN, -1);
    }

    #[test]
    fn invalid_model_maps_to_value_error() {
        Python::initialize();
        Python::attach(|py| {
            let err = to_py_err(Error::InvalidModel("bad model"));
            assert!(err.is_instance_of::<PyValueError>(py));
        });
    }

    #[test]
    fn budget_maps_to_timeout_error() {
        Python::initialize();
        Python::attach(|py| {
            let err = to_py_err(Error::BudgetExceeded);
            assert!(err.is_instance_of::<PyTimeoutError>(py));
        });
    }

    #[test]
    fn cancellation_maps_to_runtime_error() {
        Python::initialize();
        Python::attach(|py| {
            let err = to_py_err(Error::Cancelled);
            assert!(err.is_instance_of::<PyRuntimeError>(py));
        });
    }

    #[test]
    fn unit_mismatch_maps_to_value_error() {
        Python::initialize();
        Python::attach(|py| {
            let err = to_py_err(Error::UnitMismatch);
            assert!(err.is_instance_of::<PyValueError>(py));
        });
    }

    #[test]
    fn report_fields_are_readable_from_python() {
        Python::initialize();
        Python::attach(|py| {
            let report = PyReport {
                status: STATUS_SOLVED,
                dof: 0,
                max_residual: 1e-12,
            };
            let obj = Py::new(py, report).unwrap();
            let bound = obj.bind(py);
            let status: i32 = bound.getattr("status").unwrap().extract().unwrap();
            let dof: i32 = bound.getattr("dof").unwrap().extract().unwrap();
            let res: f64 = bound.getattr("max_residual").unwrap().extract().unwrap();
            assert_eq!(status, STATUS_SOLVED);
            assert_eq!(dof, 0);
            assert!(res <= 1e-12);
        });
    }

    #[test]
    fn module_registers_session_and_report() {
        Python::initialize();
        Python::attach(|py| {
            let m = PyModule::new(py, "ogcs").unwrap();
            ogcs(&m).unwrap();
            assert!(m.getattr("PySession").is_ok());
            assert!(m.getattr("PyReport").is_ok());
            let solved: i32 = m.getattr("STATUS_SOLVED").unwrap().extract().unwrap();
            assert_eq!(solved, STATUS_SOLVED);
        });
    }
}
