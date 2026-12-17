# ogcs-py — привязки Python

Уровень 8.

## 1. Назначение

Привязки PyO3 для скриптинга, тестов и исследований: построение моделей, решение,
запросы DOF и статусов, доступ к результатам как к обычным Python-объектам.
На время решения GIL освобождается (`py.allow_threads`), чтобы не блокировать
интерпретатор.

## 2. Граф зависимостей

```mermaid
flowchart TB
    py["ogcs-py"] --> api["ogcs-api"]
    api --> solver["ogcs-solver"]
    api --> serde["ogcs-serde"]
    api --> diag["ogcs-diagnostics"] --> core["ogcs-core"]
    py -.-> pyo3["pyo3"]

    scripts["Python-скрипты, тесты, исследования"] -.-> py
```

## 3. Структура

```
ogcs-py/
└── src/
    └── lib.rs      # #[pyclass] PySession, #[pymodule] ogcs
```

## 4. Контракты файлов

```rust
use ogcs_api::{Session, Settings};
use pyo3::prelude::*;

// ── lib.rs — PyO3, освобождение GIL на время решения ──────────────────────
pub struct PyReport { /* статус, DOF, невязки */ }

#[pyclass] pub struct PySession { inner: Session }

#[pymethods] impl PySession {
    #[new] fn new(profile: &str) -> PyResult<Self>;
    fn add_point(&mut self, x: f64, y: f64) -> u64;
    fn add_line(&mut self, a: u64, b: u64) -> u64;
    fn add_distance(&mut self, a: u64, b: u64, d: f64) -> u64;
    fn add_horizontal(&mut self, l: u64) -> u64;
    fn fix(&mut self, e: u64) -> u64;
    fn solve(&mut self, py: Python<'_>) -> PyResult<PyReport> { py.allow_threads(|| /* ... */) }
    fn dof(&self) -> i32;
    fn position(&self, e: u64) -> (f64, f64);
}

#[pymodule] fn ogcs(m: &Bound<'_, PyModule>) -> PyResult<()>;
```