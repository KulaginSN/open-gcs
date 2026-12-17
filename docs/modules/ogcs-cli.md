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
    Solve   { file: PathBuf, profile: String, threads: usize, out: Option<PathBuf> },
    Analyze { file: PathBuf, json: bool },           // DOF, конфликты, избыточность
    Bench   { dir: PathBuf, repeat: u32 },
    Convert { from: PathBuf, to: PathBuf },          // json ⇄ binary
}

fn main() -> ogcs_core::Result<()>;
fn cmd_solve(file: &Path, settings: Settings, out: Option<&Path>) -> ogcs_core::Result<Report>;
fn cmd_analyze(file: &Path, as_json: bool) -> ogcs_core::Result<()>;
fn cmd_bench(dir: &Path, repeat: u32) -> ogcs_core::Result<()>;
fn cmd_convert(from: &Path, to: &Path) -> ogcs_core::Result<()>;
```