// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-ffi-c (уровень 8)
// Файл   : src/errors.rs
// Назначение: отображение Error в код C и thread-local текст последней ошибки.
// Purpose   : mapping Error to a C code and the thread-local last-error text.
//
// Математика: — (отображение ошибок, ENGINEERING.md A3)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: отдельного кода для отмены в `OgcsErrorCode` нет, поэтому `Cancelled`
// отображается в `Timeout` (прерванная операция). Состав `ogcs_core::ErrorCode`
// не прислан, отображение идёт напрямую из вариантов `Error`.
// Assumption: `OgcsErrorCode` has no dedicated cancellation code, so `Cancelled` maps
// to `Timeout` (an interrupted operation). The `ogcs_core::ErrorCode` variant list was
// not provided, so mapping goes directly from the `Error` variants.

use std::cell::RefCell;
use std::ffi::{c_char, CString};
use std::panic::AssertUnwindSafe;

use ogcs_core::Error;

use crate::panic_guard::guard;
use crate::types::OgcsErrorCode;

/// Пустая строка для случая «ошибок не было».
/// Empty string for the "no error yet" case.
static EMPTY_CSTR: &[u8] = b"\0";

/// Резервный текст при невозможности построить CString.
/// Fallback text when a CString cannot be built.
const FALLBACK_MESSAGE: &str = "ffi: error message unavailable";

thread_local! {
    /// Текст последней ошибки текущего потока.
    /// Last-error text of the current thread.
    static LAST_ERROR: RefCell<Option<CString>> = RefCell::new(None);
}

/// Отобразить ошибку в код C ABI. / Map an error to a C ABI code.
///
/// # Математика / Math
/// — (ENGINEERING.md A3: висячие ссылки и арность → InvalidModel; сингулярность и
/// отказ факторизации → Numerical; бюджет → Timeout).
/// — (ENGINEERING.md A3: dangling refs and arity → InvalidModel; singularity and
/// factorization failure → Numerical; budget → Timeout).
///
/// # Единицы / Units
/// Безразмерный код. / A dimensionless code.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
pub fn to_code(e: &Error) -> OgcsErrorCode {
    match e {
        Error::InvalidModel(_)
        | Error::DanglingRef { .. }
        | Error::UnitMismatch
        | Error::ExprCycle(_) => OgcsErrorCode::InvalidModel,
        Error::BudgetExceeded | Error::Cancelled => OgcsErrorCode::Timeout,
        Error::Numerical { .. } => OgcsErrorCode::Numerical,
    }
}

/// Запомнить последнюю ошибку текущего потока.
/// Record the last error of the current thread.
///
/// # Математика / Math
/// — (диагностика ошибки, формул нет). / — (error diagnostics, no formulas).
///
/// # Единицы / Units
/// Безразмерный текст. / Dimensionless text.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: нулевые байты в тексте заменяются пробелами.
/// Returns no errors: NUL bytes in the text are replaced by spaces.
pub fn set_last_error(e: Error) {
    let code = to_code(&e);
    let text = format!("{code:?}: {e:?}");
    store_message(text);
}

/// Запомнить текст перехваченной паники. / Record the text of a caught panic.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
pub(crate) fn set_panic_message(text: String) {
    store_message(text);
}

/// Текст последней ошибки текущего потока. / Last-error text of the current thread.
///
/// # Safety / Безопасность
/// Функция безопасна; возвращаемый указатель действителен до следующего
/// `set_last_error` в том же потоке и не должен освобождаться вызывающим.
/// The function is safe; the returned pointer stays valid until the next
/// `set_last_error` in the same thread and must not be freed by the caller.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: при отсутствии ошибки возвращается пустая строка.
/// Returns no errors: an empty string is returned when there is no error.
#[unsafe(no_mangle)]
pub extern "C" fn ogcs_last_error_message() -> *const c_char {
    let mut out: *const c_char = EMPTY_CSTR.as_ptr().cast::<c_char>();
    guard(AssertUnwindSafe(|| {
        LAST_ERROR.with(|cell| match cell.borrow().as_ref() {
            Some(cs) => out = cs.as_ptr(),
            None => out = EMPTY_CSTR.as_ptr().cast::<c_char>(),
        });
        OgcsErrorCode::Ok as i32
    }));
    if out.is_null() {
        return EMPTY_CSTR.as_ptr().cast::<c_char>();
    }
    out
}

/// Сохранить текст в thread-local хранилище.
/// Store the text in the thread-local slot.
fn store_message(text: String) {
    let sanitized = text.replace('\0', " ");
    let cs = match CString::new(sanitized) {
        Ok(c) => c,
        Err(_) => match CString::new(FALLBACK_MESSAGE) {
            Ok(c) => c,
            Err(_) => CString::default(),
        },
    };
    LAST_ERROR.with(|cell| {
        let mut slot = cell.borrow_mut();
        *slot = Some(cs);
    });
}

/// Указатель на пустую строку (для внутренних проверок).
/// Pointer to the empty string (for internal checks).
#[cfg(test)]
pub(crate) fn empty_message_ptr() -> *const c_char {
    let p = EMPTY_CSTR.as_ptr().cast::<c_char>();
    if p.is_null() {
        return std::ptr::null();
    }
    p
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CStr;

    #[test]
    fn invalid_model_maps_to_invalid_model_code() {
        let e = Error::InvalidModel("bad input");
        assert_eq!(to_code(&e), OgcsErrorCode::InvalidModel);
    }

    #[test]
    fn budget_maps_to_timeout_code() {
        assert_eq!(to_code(&Error::BudgetExceeded), OgcsErrorCode::Timeout);
    }

    #[test]
    fn cancellation_maps_to_timeout_code() {
        assert_eq!(to_code(&Error::Cancelled), OgcsErrorCode::Timeout);
    }

    #[test]
    fn unit_mismatch_maps_to_invalid_model_code() {
        assert_eq!(to_code(&Error::UnitMismatch), OgcsErrorCode::InvalidModel);
    }

    #[test]
    fn last_error_message_is_readable_after_set() {
        set_last_error(Error::InvalidModel("ffi test message"));
        let p = ogcs_last_error_message();
        assert!(!p.is_null());
        let s = unsafe { CStr::from_ptr(p) };
        assert!(s.to_bytes().len() > 0);
    }

    #[test]
    fn nul_bytes_are_sanitized() {
        set_panic_message("before\0after".to_string());
        let p = ogcs_last_error_message();
        let s = unsafe { CStr::from_ptr(p) };
        assert!(!s.to_bytes().contains(&0));
    }

    #[test]
    fn empty_pointer_helper_is_not_null() {
        assert!(!empty_message_ptr().is_null());
    }
}
