# ogcs-wasm — привязка WebAssembly

Уровень 8.

## 1. Назначение

Привязки `wasm-bindgen` для веб-САПР: сессия, решение, перетаскивание, обмен
моделью через JSON. Многопоточность (`parallel`) для WASM отключается —
однопоточный режим либо режим с Web Workers.

## 2. Граф зависимостей

```mermaid
flowchart TB
    wasm["ogcs-wasm"] --> api["ogcs-api"]
    api --> solver["ogcs-solver"]
    api --> drag["ogcs-drag"]
    api --> serde["ogcs-serde"]
    api --> diag["ogcs-diagnostics"] --> core["ogcs-core"]
    wasm -.-> bindgen["wasm-bindgen"]

    web["Веб-САПР (JS/TS)"] -.-> wasm
```

> Feature `parallel` выключен; `rayon` в сборку не попадает.

## 3. Структура

```
ogcs-wasm/
└── src/
    └── lib.rs      # #[wasm_bindgen] WasmSession
```

## 4. Контракты файлов

```rust
use ogcs_api::{Session, Settings};
use wasm_bindgen::prelude::*;

// ── lib.rs — wasm-bindgen, без feature = parallel ─────────────────────────
#[wasm_bindgen] pub struct WasmSession { inner: Session }

#[wasm_bindgen] impl WasmSession {
    #[wasm_bindgen(constructor)] pub fn new() -> WasmSession;
    pub fn add_point(&mut self, x: f64, y: f64) -> u64;
    pub fn add_distance(&mut self, a: u64, b: u64, d: f64) -> u64;
    pub fn solve(&mut self) -> Result<JsValue, JsValue>;
    pub fn drag_update(&mut self, x: f64, y: f64, dt: f64) -> Result<JsValue, JsValue>;
    pub fn dof(&self) -> i32;
    pub fn to_json(&self) -> Result<String, JsValue>;
    pub fn from_json(s: &str) -> Result<WasmSession, JsValue>;
}
```