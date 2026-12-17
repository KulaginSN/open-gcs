# ogcs-cli — консольный инструмент

Уровень 8, `tools/ogcs-cli`.

## 1. Назначение

Решение, анализ и бенчмарк файлов моделей из консоли, конвертация форматов.
Нужен для CI, воспроизведения корпусов и быстрой диагностики без САПР.

## 2. Граф зависимостей

```mermaid
flowchart TB
    cli["tools/ogcs-cli"] --> api["ogcs-api"]
    cli --> serde["ogcs-serde"] --> model["ogcs-model"]
    cli --> diag["ogcs-diagnostics"] --> core["ogcs-core"]
    api --> solver["ogcs-solver"]
```

## 3. Структура

```
tools/ogcs-cli/
├── Cargo.toml
└── src/
    └── main.rs      # разбор команд, вызовы api/serde/diagnostics
```

## 4. Контракты файлов

```rust
use ogcs_api::{Session, Settings};
use ogcs_serde::{from_json, from_binary, to_json, to_binary};
use ogcs_diagnostics::Report;

// ── main.rs — команды ─────────────────────────────────────────────────────
enum Cmd {
    Help,
    Solve   { file: PathBuf, profile: String, threads: usize, out: Option<PathBuf>,
              reference: Option<PathBuf>, json: bool },
    Analyze { file: PathBuf, json: bool },           // DOF, конфликты, избыточность
    Bench   { dir: PathBuf, repeat: u32 },
    Convert { from: PathBuf, to: PathBuf },          // json ⇄ binary
}

fn main() -> ogcs_core::Result<()>;                  // коды: 0 — успех, 1 — ошибка выполнения, 2 — аргументы
fn cmd_solve(file: &Path, settings: Settings, out: Option<&Path>, reference: Option<&Path>)
    -> ogcs_core::Result<SolveReport>;
fn cmd_analyze(file: &Path, as_json: bool) -> ogcs_core::Result<()>;
fn cmd_bench(dir: &Path, repeat: u32) -> ogcs_core::Result<()>;
fn cmd_convert(from: &Path, to: &Path) -> ogcs_core::Result<()>;

// solve печатает краткую сводку (status, DOF, max_residual, conflicts) или JSON с --json.
// detect_format: .json → JSON, .ogb/.ogcb → binary.
// Справка: --help/-h/help, <команда> --help → Cmd::Help, код 0.
```