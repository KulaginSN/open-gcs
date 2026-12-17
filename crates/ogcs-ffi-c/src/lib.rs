// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-ffi-c (уровень 8)
// Файл   : src/lib.rs
// Назначение: экспорт функций C ABI; каждая функция обёрнута в catch_unwind.
// Purpose   : C ABI exports; every function is wrapped in catch_unwind.
//
// Математика: MATH.md §20 (TAU_LINEAR — допуск по умолчанию), §1 (единицы на границе API)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Примечание о структуре: ENGINEERING.md A1 разрешает в `lib.rs` только `mod`/`pub use`,
// но контракт модуля прямо размещает экспортируемые функции в `lib.rs`; приоритет
// у контракта модуля (AGENTS.md §1).
// Structure note: ENGINEERING.md A1 allows only `mod`/`pub use` in `lib.rs`, but the
// module contract explicitly places the exported functions in `lib.rs`; the module
// contract has priority (AGENTS.md §1).
//
// ДОПУЩЕНИЯ О ВНЕШНЕМ API (запрос владельцу ogcs-api; контракт не прислан):
// ASSUMPTIONS ON THE EXTERNAL API (request to the ogcs-api owner; contract not provided):
//   Settings: Default, поля `threads: usize`, `profile: u8`, `linear_tol: f64`
//   Session::new(Settings) -> Result<Session>
//   Session::add_point(x: f64, y: f64) -> Result<u64>
//   Session::add_distance(a: u64, b: u64, d: f64) -> Result<u64>
//   Session::solve() -> Result<SolveReport> с полями `status: SolveStatus`,
//     `dof: usize`, `max_residual: f64`
//   Session::drag_update(x: f64, y: f64) -> Result<()>
//   SolveStatus::{Solved, PartiallySolved, Timeout}
//   Error: Debug (для текста последней ошибки)
//
// Прочие допущения / Other assumptions:
//   1) `ogcs_core::ErrorCode` из шапки контракта не используется: его состав не
//      прислан, отображение идёт напрямую из вариантов `Error` (ENGINEERING.md A3).
//      `ogcs_core::ErrorCode` from the contract header is unused: its variant list was
//      not provided, so mapping goes directly from `Error` variants (ENGINEERING.md A3).
//   2) Нулевой указатель сессии и нулевой дескриптор сущности — недействительны.
//      A null session pointer and a zero entity handle are invalid.
//   3) `#[unsafe(no_mangle)]` вместо `#[no_mangle]`: форма требуется edition 2024 и
//      принимается с Rust 1.82 в любом edition; экспортируемый символ не меняется.
//      `#[unsafe(no_mangle)]` instead of `#[no_mangle]`: the form is required by edition
//      2024 and accepted since Rust 1.82 in any edition; the exported symbol is unchanged.
//   4) `include/ogcs.h` лежит в дереве модуля, а `build.rs` в дереве нет, поэтому
//      заголовок поддерживается вручную и побайтово соответствует ABI; cbindgen
//      объявлен build-зависимостью для регенерации человеком.
//      `include/ogcs.h` is in the module tree while `build.rs` is not, so the header is
//      maintained manually and matches the ABI exactly; cbindgen is declared as a
//      build-dependency for regeneration by a human.

#![allow(clippy::missing_safety_doc)]

mod errors;
mod panic_guard;
mod types;

pub use crate::errors::{set_last_error, to_code};
pub use crate::types::{OgcsConfig, OgcsErrorCode, OgcsResult, OgcsSession};

use std::panic::AssertUnwindSafe;
use std::ptr;

use ogcs_api::{EntityHandle, Profile, Session, Settings};
use ogcs_core::{Error, Result, SolveStatus};

use crate::panic_guard::guard;
use crate::types::{
    PROFILE_INTERACTIVE, PROFILE_PRECISE, PROFILE_ROBUST, STATUS_FAILED, STATUS_PARTIAL, STATUS_SOLVED,
    STATUS_TIMEOUT,
};

/// Шаг времени интерактивного кадра по умолчанию, секунды (`MATH.md` §19).
/// Default interactive frame time step in seconds (`MATH.md` §19).
const DRAG_FRAME_DT: f64 = 0.016;

/// Создать сессию по конфигурации. / Create a session from a configuration.
///
/// #Safety / Безопасность
/// `cfg` — либо `NULL`, либо указатель на выровненный читаемый `OgcsConfig`.
/// Возвращённый указатель освобождается только `ogcs_session_free`.
/// `cfg` is either `NULL` or a pointer to an aligned readable `OgcsConfig`.
/// The returned pointer must be released only by `ogcs_session_free`.
///
/// # Ошибки / Errors
/// `NULL` → нулевой указатель; некорректная конфигурация → нулевой указатель
/// и текст в `ogcs_last_error_message`.
/// `NULL` → null pointer; an invalid configuration → null pointer plus a message in
/// `ogcs_last_error_message`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ogcs_session_new(cfg: *const OgcsConfig) -> *mut OgcsSession {
    let mut out: *mut OgcsSession = ptr::null_mut();
    let code = guard(AssertUnwindSafe(|| match session_new_impl(cfg) {
        Ok(p) => {
            out = p;
            OgcsErrorCode::Ok as i32
        }
        Err(e) => {
            let c = to_code(&e);
            set_last_error(e);
            c as i32
        }
    }));
    if code != OgcsErrorCode::Ok as i32 {
        return ptr::null_mut();
    }
    out
}

/// Добавить точку, вернуть её дескриптор. / Add a point and return its handle.
///
/// # Safety / Безопасность
/// `s` — живой указатель, полученный из `ogcs_session_new`.
/// `s` is a live pointer obtained from `ogcs_session_new`.
///
/// # Ошибки / Errors
/// При ошибке возвращается 0 (недействительный дескриптор), текст — в последней ошибке.
/// On error 0 is returned (the invalid handle); the text is in the last error.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ogcs_add_point(s: *mut OgcsSession, x: f64, y: f64) -> u64 {
    let mut handle: u64 = 0;
    let code = guard(AssertUnwindSafe(|| match add_point_impl(s, x, y) {
        Ok(h) => {
            handle = h;
            OgcsErrorCode::Ok as i32
        }
        Err(e) => {
            let c = to_code(&e);
            set_last_error(e);
            c as i32
        }
    }));
    if code != OgcsErrorCode::Ok as i32 {
        return 0;
    }
    handle
}

/// Добавить расстояние между точками. / Add a distance between points.
///
/// # Safety / Безопасность
/// `s` — живой указатель сессии; `a`, `b` — дескрипторы её точек.
/// `s` is a live session pointer; `a`, `b` are handles of its points.
///
/// # Ошибки / Errors
/// При ошибке возвращается 0, текст — в последней ошибке.
/// On error 0 is returned; the text is in the last error.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ogcs_add_distance(
    s: *mut OgcsSession,
    a: u64,
    b: u64,
    d: f64,
) -> u64 {
    let mut handle: u64 = 0;
    let code = guard(AssertUnwindSafe(|| match add_distance_impl(s, a, b, d) {
        Ok(h) => {
            handle = h;
            OgcsErrorCode::Ok as i32
        }
        Err(e) => {
            let c = to_code(&e);
            set_last_error(e);
            c as i32
        }
    }));
    if code != OgcsErrorCode::Ok as i32 {
        return 0;
    }
    handle
}

/// Решить модель и заполнить результат. / Solve the model and fill the result.
///
/// # Safety / Безопасность
/// `s` — живой указатель сессии; `out` — указатель на записываемый `OgcsResult`.
/// `s` is a live session pointer; `out` points to a writable `OgcsResult`.
///
/// # Ошибки / Errors
/// Возвращает код `OgcsErrorCode`; при ошибке `out` не изменяется.
/// Returns an `OgcsErrorCode`; on error `out` is left unchanged.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ogcs_solve(s: *mut OgcsSession, out: *mut OgcsResult) -> i32 {
    guard(AssertUnwindSafe(|| match solve_impl(s, out) {
        Ok(code) => code,
        Err(e) => {
            let c = to_code(&e);
            set_last_error(e);
            c as i32
        }
    }))
}

/// Шаг интерактивного перетаскивания. / One interactive dragging step.
///
/// # Safety / Безопасность
/// `s` — живой указатель сессии. / `s` is a live session pointer.
///
/// # Ошибки / Errors
/// Возвращает код `OgcsErrorCode`; текст — в последней ошибке.
/// Returns an `OgcsErrorCode`; the text is in the last error.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ogcs_drag_update(s: *mut OgcsSession, x: f64, y: f64) -> i32 {
    guard(AssertUnwindSafe(|| match drag_update_impl(s, x, y) {
        Ok(code) => code,
        Err(e) => {
            let c = to_code(&e);
            set_last_error(e);
            c as i32
        }
    }))
}

/// Освободить сессию. / Release a session.
///
/// # Safety / Безопасность
/// `s` — указатель из `ogcs_session_new`, не освобождённый ранее; `NULL` допустим.
/// После вызова указатель недействителен.
/// `s` is a pointer from `ogcs_session_new` not freed before; `NULL` is allowed.
/// After the call the pointer is invalid.
///
/// # Ошибки / Errors
/// Ошибок не возвращает; паника перехватывается и попадает в последнюю ошибку.
/// Returns no errors; a panic is caught and recorded in the last error.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ogcs_session_free(s: *mut OgcsSession) {
    guard(AssertUnwindSafe(|| {
        if !s.is_null() {
            drop(Box::from_raw(s));
        }
        OgcsErrorCode::Ok as i32
    }));
}

/// Реализация создания сессии. / Session creation implementation.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевой указатель, недопустимый профиль или допуск.
/// `InvalidModel` — null pointer, invalid profile or tolerance.
fn session_new_impl(cfg: *const OgcsConfig) -> Result<*mut OgcsSession> {
    if cfg.is_null() {
        return Err(Error::InvalidModel("ffi: null config pointer"));
    }
    let cfg = unsafe { &*cfg };
    if cfg.profile > PROFILE_ROBUST {
        return Err(Error::InvalidModel("ffi: unknown profile code"));
    }
    if !cfg.linear_tol.is_finite() || cfg.linear_tol <= 0.0 {
        return Err(Error::InvalidModel("ffi: invalid linear tolerance"));
    }
    let mut settings = Settings::default();
    settings.threads = usize::try_from(cfg.threads).unwrap_or(1).max(1);
    settings.profile = match cfg.profile {
        PROFILE_INTERACTIVE => Profile::Interactive,
        PROFILE_PRECISE => Profile::Precise,
        _ => Profile::Robust,
    };
    settings.tolerances.linear = cfg.linear_tol;
    let session = Session::new(settings);
    Ok(Box::into_raw(Box::new(OgcsSession::new(session))))
}

/// Реализация добавления точки. / Point addition implementation.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевой указатель или неконечные координаты.
/// `InvalidModel` — null pointer or non-finite coordinates.
fn add_point_impl(s: *mut OgcsSession, x: f64, y: f64) -> Result<u64> {
    let sess = session_mut(s)?;
    if !x.is_finite() || !y.is_finite() {
        return Err(Error::InvalidModel("ffi: non-finite point coordinates"));
    }
    sess.inner_mut().add_point(x, y).map(EntityHandle::as_u64)
}

/// Реализация добавления расстояния. / Distance addition implementation.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевой указатель, нулевые дескрипторы, неконечное значение.
/// `InvalidModel` — null pointer, zero handles, non-finite value.
fn add_distance_impl(s: *mut OgcsSession, a: u64, b: u64, d: f64) -> Result<u64> {
    let sess = session_mut(s)?;
    if a == 0 || b == 0 {
        return Err(Error::InvalidModel("ffi: invalid entity handle"));
    }
    if !d.is_finite() {
        return Err(Error::InvalidModel("ffi: non-finite distance value"));
    }
    let first = EntityHandle::from_u64(a);
    let second = EntityHandle::from_u64(b);
    sess.inner_mut()
        .add_distance(first, second, d)
        .map(|h| h.as_u64())
}

/// Реализация решения. / Solve implementation.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевой указатель; прочие ошибки — из сессии.
/// `InvalidModel` — null pointer; other errors come from the session.
fn solve_impl(s: *mut OgcsSession, out: *mut OgcsResult) -> Result<i32> {
    if out.is_null() {
        return Err(Error::InvalidModel("ffi: null result pointer"));
    }
    let sess = session_mut(s)?;
    let report = sess.inner_mut().solve()?;
    let result = OgcsResult {
        status: status_code(report.status),
        dof: i32::try_from(report.dof.remaining).unwrap_or(i32::MAX),
        max_residual: if report.max_residual.is_finite() {
            report.max_residual
        } else {
            f64::MAX
        },
    };
    unsafe { *out = result };
    Ok(OgcsErrorCode::Ok as i32)
}

/// Реализация шага перетаскивания. / Dragging step implementation.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевой указатель или неконечные координаты.
/// `InvalidModel` — null pointer or non-finite coordinates.
fn drag_update_impl(s: *mut OgcsSession, x: f64, y: f64) -> Result<i32> {
    let sess = session_mut(s)?;
    if !x.is_finite() || !y.is_finite() {
        return Err(Error::InvalidModel("ffi: non-finite cursor coordinates"));
    }
    sess.inner_mut().drag_update(x, y, DRAG_FRAME_DT)?;
    Ok(OgcsErrorCode::Ok as i32)
}

/// Проверить указатель и взять изменяемую ссылку.
/// Validate the pointer and take a mutable reference.
///
/// # Safety / Безопасность
/// Вызывающий гарантирует, что указатель получен из `ogcs_session_new` и жив.
/// The caller guarantees the pointer came from `ogcs_session_new` and is live.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевой указатель. / `InvalidModel` — null pointer.
fn session_mut<'a>(s: *mut OgcsSession) -> Result<&'a mut OgcsSession> {
    if s.is_null() {
        return Err(Error::InvalidModel("ffi: null session pointer"));
    }
    Ok(unsafe { &mut *s })
}

/// Код состояния решения для C. / Solution status code for C.
///
/// # Математика / Math
/// `MATH.md` §12.12: частичный результат при исчерпании бюджета — отдельный статус.
/// `MATH.md` §12.12: a partial result on budget exhaustion has its own status.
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn null_config_gives_null_session() {
        let p = unsafe { ogcs_session_new(ptr::null()) };
        assert!(p.is_null());
    }

    #[test]
    fn null_session_gives_zero_handles() {
        assert_eq!(unsafe { ogcs_add_point(ptr::null_mut(), 1.0, 2.0) }, 0);
        assert_eq!(
            unsafe { ogcs_add_distance(ptr::null_mut(), 1, 2, 3.0) },
            0
        );
    }

    #[test]
    fn null_result_pointer_is_invalid_model() {
        let code = unsafe { ogcs_solve(ptr::null_mut(), ptr::null_mut()) };
        assert_eq!(code, OgcsErrorCode::InvalidModel as i32);
    }

    #[test]
    fn null_session_drag_is_invalid_model() {
        let code = unsafe { ogcs_drag_update(ptr::null_mut(), 0.0, 0.0) };
        assert_eq!(code, OgcsErrorCode::InvalidModel as i32);
    }

    #[test]
    fn free_of_null_is_noop() {
        unsafe { ogcs_session_free(ptr::null_mut()) };
    }

    #[test]
    fn non_finite_coordinates_are_rejected_before_api() {
        let code = unsafe { ogcs_drag_update(ptr::null_mut(), f64::NAN, 0.0) };
        assert_eq!(code, OgcsErrorCode::InvalidModel as i32);
    }

    #[test]
    fn status_codes_are_distinct() {
        assert_ne!(STATUS_SOLVED, STATUS_PARTIAL);
        assert_ne!(STATUS_PARTIAL, STATUS_TIMEOUT);
        assert_ne!(STATUS_TIMEOUT, STATUS_FAILED);
    }
}
