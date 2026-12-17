# ogcs-replay — воспроизведение журналов и дампов

Уровень 8, `tools/ogcs-replay`.

## 1. Назначение

Воспроизведение журналов операций и автоматических дампов сбоев, превращение дампа
в регрессионный тест. Обеспечивает правило «каждая найденная ошибка = тест с моделью».

## 2. Граф зависимостей

```mermaid
flowchart TB
    replay["tools/ogcs-replay"] --> api["ogcs-api"]
    replay --> serde["ogcs-serde"] --> model["ogcs-model"]
    replay --> diag["ogcs-diagnostics"] --> core["ogcs-core"]
    api --> solver["ogcs-solver"]

    corpus["tests/regression"] -.-> replay
```

## 3. Структура

```
tools/ogcs-replay/
├── Cargo.toml
└── src/
    └── main.rs      # загрузка дампа, воспроизведение, экспорт теста
```

## 4. Контракты файлов

```rust
use ogcs_core::Result;
use ogcs_diagnostics::FailureDump;
use ogcs_solver::SolveResult;
use ogcs_serde::{from_binary, write_journal};

// ── main.rs ───────────────────────────────────────────────────────────────
pub fn load_dump(p: &Path) -> Result<FailureDump>;
pub fn replay(d: &FailureDump) -> Result<SolveResult>;
pub fn export_regression(d: &FailureDump, out: &Path) -> Result<()>;  // дамп → тест
fn main() -> Result<()>;
```