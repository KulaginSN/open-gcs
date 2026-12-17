// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-ffi-c (уровень 8)
// Файл   : src/panic_guard.rs
// Назначение: catch_unwind на каждой экспортируемой функции, паника → код Panic.
// Purpose   : catch_unwind on every exported function, a panic → the Panic code.
//
// Математика: — (защита границы FFI, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// D-017: `unsafe` разрешён только в этом крейте, и каждая `extern "C"` функция
// обязана быть обёрнута в `catch_unwind`. Работает при `panic = "unwind"`.
// D-017: `unsafe` is allowed only in this crate, and every `extern "C"` function must
// be wrapped in `catch_unwind`. This works with `panic = "unwind"`.

use std::panic::{catch_unwind, UnwindSafe};

use crate::errors::set_panic_message;
use crate::types::OgcsErrorCode;

/// Префикс сообщения о перехваченной панике. / Prefix of a caught-panic message.
const PANIC_PREFIX: &str = "ffi: panic caught: ";

/// Сообщение при неопознанной полезной нагрузке паники.
/// Message for an unrecognised panic payload.
const PANIC_UNKNOWN: &str = "ffi: panic caught with unknown payload";

/// Выполнить замыкание, перехватив панику. / Run a closure, catching a panic.
///
/// # Математика / Math
/// — (защита границы FFI; паника не должна пересекать границу).
/// — (FFI boundary protection; a panic must not cross the boundary).
///
/// # Единицы / Units
/// Безразмерный код `OgcsErrorCode`. / A dimensionless `OgcsErrorCode`.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: паника превращается в `OgcsErrorCode::Panic` (99)
/// и записывается в последнюю ошибку потока.
/// Returns no errors: a panic becomes `OgcsErrorCode::Panic` (99) and is recorded
/// as the thread's last error.
///
/// # Сложность / Complexity
/// O(замыкания); без рекурсии и без аллокаций на успешном пути.
/// O(closure); no recursion and no allocations on the success path.
pub(crate) fn guard<F: FnOnce() -> i32 + UnwindSafe>(f: F) -> i32 {
    match catch_unwind(f) {
        Ok(code) => code,
        Err(payload) => {
            let detail = if let Some(s) = payload.downcast_ref::<&str>() {
                (*s).to_string()
            } else if let Some(s) = payload.downcast_ref::<String>() {
                s.clone()
            } else {
                PANIC_UNKNOWN.to_string()
            };
            set_panic_message(format!("{PANIC_PREFIX}{detail}"));
            OgcsErrorCode::Panic as i32
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CStr;
    use std::panic::AssertUnwindSafe;

    #[test]
    fn successful_closure_code_is_passed_through() {
        assert_eq!(guard(|| 7), 7);
    }

    #[test]
    fn str_panic_becomes_panic_code() {
        let code = guard(|| panic!("boom"));
        assert_eq!(code, OgcsErrorCode::Panic as i32);
        let p = crate::errors::ogcs_last_error_message();
        let s = unsafe { CStr::from_ptr(p) };
        assert!(s.to_bytes().windows(4).any(|w| w == b"boom"));
    }

    #[test]
    fn string_panic_becomes_panic_code() {
        let code = guard(|| panic!("{}", "formatted boom"));
        assert_eq!(code, 99);
    }

    #[test]
    fn non_string_payload_is_handled() {
        let code = guard(|| std::panic::panic_any(42u32));
        assert_eq!(code, 99);
    }

    #[test]
    fn raw_pointer_closure_needs_assert_unwind_safe() {
        let mut value = 0i32;
        let ptr = &mut value as *mut i32;
        let code = guard(AssertUnwindSafe(|| {
            unsafe { *ptr = 5 };
            0
        }));
        assert_eq!(code, 0);
        assert_eq!(value, 5);
    }
}
