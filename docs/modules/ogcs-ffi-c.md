# ogcs-ffi-c — привязка C ABI

Уровень 8.

## 1. Назначение

Стабильный C ABI для встраивания в САПР на C++ и C#. Непрозрачные указатели на сессию,
`#[repr(C)]` структуры, коды ошибок, thread-local текст последней ошибки.
Главное требование — **никаких паник через границу FFI**: `catch_unwind` на каждой
экспортируемой функции. Заголовок `include/ogcs.h` генерируется через cbindgen.

## 2. Граф зависимостей

```mermaid
flowchart TB
    ffi["ogcs-ffi-c"] --> api["ogcs-api"]
    api --> solver["ogcs-solver"]
    api --> drag["ogcs-drag"]
    api --> kin["ogcs-kinematics"]
    api --> serde["ogcs-serde"]
    api --> diag["ogcs-diagnostics"] --> core["ogcs-core"]
    ffi -.-> cbindgen["cbindgen (build)"]

    cpp["САПР на C++ / C#"] -.-> ffi
```

## 3. Структура

```
ogcs-ffi-c/
├── src/
│   ├── lib.rs           # экспорт extern "C" функций
│   ├── types.rs         # #[repr(C)] структуры
│   ├── errors.rs        # Error → код, last_error
│   └── panic_guard.rs   # catch_unwind на каждой функции
└── include/
    └── ogcs.h           # генерируется cbindgen
```

## 4. Контракты файлов

```rust
use ogcs_api::{Session, Settings};
use ogcs_core::{Error, ErrorCode};

// ── types.rs — #[repr(C)] структуры ───────────────────────────────────────
#[repr(C)] pub struct OgcsConfig { pub threads: u32, pub profile: u8, pub linear_tol: f64 }
#[repr(C)] pub struct OgcsResult { pub status: i32, pub dof: i32, pub max_residual: f64 }
pub struct OgcsSession { /* непрозрачная обёртка над Session */ }
#[repr(i32)] pub enum OgcsErrorCode { Ok = 0, InvalidModel = 1, Numerical = 2, Timeout = 3, Panic = 99 }

// ── panic_guard.rs — catch_unwind на КАЖДОЙ функции ───────────────────────
pub(crate) fn guard<F: FnOnce() -> i32 + UnwindSafe>(f: F) -> i32;  // паника → Panic

// ── errors.rs — Error → код, thread-local last_error ──────────────────────
pub fn to_code(e: &Error) -> OgcsErrorCode;
pub fn set_last_error(e: Error);
#[no_mangle] pub extern "C" fn ogcs_last_error_message() -> *const c_char;

// ── lib.rs — C ABI ────────────────────────────────────────────────────────
#[no_mangle] pub unsafe extern "C" fn ogcs_session_new(cfg: *const OgcsConfig) -> *mut OgcsSession;
#[no_mangle] pub unsafe extern "C" fn ogcs_add_point(s: *mut OgcsSession, x: f64, y: f64) -> u64;
#[no_mangle] pub unsafe extern "C" fn ogcs_add_distance(s: *mut OgcsSession, a: u64, b: u64, d: f64) -> u64;
#[no_mangle] pub unsafe extern "C" fn ogcs_solve(s: *mut OgcsSession, out: *mut OgcsResult) -> i32;
#[no_mangle] pub unsafe extern "C" fn ogcs_drag_update(s: *mut OgcsSession, x: f64, y: f64) -> i32;
#[no_mangle] pub unsafe extern "C" fn ogcs_session_free(s: *mut OgcsSession);
```