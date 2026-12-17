# ogcs-diagnostics — наблюдаемость

Сквозной крейт, доступен всем уровням. Feature-флаг `tracing` (в релизе выключен — нулевая стоимость).

## 1. Назначение

Трассировка, метрики, профилирование стадий, история итераций, автоматический дамп
модели при сбое и сводный отчёт. Решает задачу воспроизводимости: дамп каждого сбоя
превращается в регрессионный тест через `ogcs-replay`.

Крейт намеренно не знает типов модели и решателя: на вход принимает уже
сериализованные байты и простые сводки — это сохраняет его независимость.

## 2. Граф зависимостей

```mermaid
flowchart TB
    diag["ogcs-diagnostics"] --> core["ogcs-core"]
    diag -.-> tracing["tracing (feature)"]

    solver["ogcs-solver"] -.-> diag
    api["ogcs-api"] -.-> diag
```

## 3. Структура

```
ogcs-diagnostics/src/
├── lib.rs
├── tracing.rs
├── metrics.rs
├── profiler.rs
├── dump.rs
├── iteration_log.rs
└── report.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{DetMap, Error, SolveStatus, Result};

// ── tracing.rs — спаны на стадию и блок ───────────────────────────────────
pub fn stage_span(name: &'static str) -> tracing::Span;
pub fn block_span(id: u32, method: &'static str) -> tracing::Span;

// ── metrics.rs ────────────────────────────────────────────────────────────
pub struct Metrics { pub iterations: u64, pub factorizations: u64,
                    pub cache_hits: u64, pub cache_misses: u64, pub rollbacks: u64,
                    pub stage_micros: DetMap<&'static str, u64> }
impl Metrics { pub fn record_iter(&mut self, n: u32);
               pub fn merge(&mut self, o: &Metrics); }        // детерминированный порядок

// ── profiler.rs ───────────────────────────────────────────────────────────
pub struct Profiler { /* ... */ }
impl Profiler { pub fn start(&mut self, name: &'static str);
                pub fn stop(&mut self, name: &'static str);
                pub fn flamegraph(&self) -> String; }

// ── iteration_log.rs ──────────────────────────────────────────────────────
pub struct IterEntry { pub block: u32, pub iter: u32, pub residual: f64,
                      pub lambda: f64, pub step: f64, pub x_hash: u64 }
pub struct IterationLog { pub entries: Vec<IterEntry> }
impl IterationLog { pub fn push(&mut self, e: IterEntry);
                    pub fn for_block(&self, id: u32) -> Vec<&IterEntry>; }

// ── dump.rs — автодамп при сбое → ogcs-replay ─────────────────────────────
pub struct DumpInput<'a> { pub model_bin: &'a [u8], pub change_set_bin: &'a [u8],
                          pub settings_bin: &'a [u8], pub log: &'a IterationLog }
pub struct FailureDump { pub model_bin: Vec<u8>, pub change_set_bin: Vec<u8>,
                        pub settings_bin: Vec<u8>, pub log: IterationLog,
                        pub version: String, pub error: String }
pub fn dump_on_failure(input: &DumpInput, err: &Error) -> Result<PathBuf>;

// ── report.rs — сводный отчёт ─────────────────────────────────────────────
pub struct BlockSummary { pub id: u32, pub status: SolveStatus, pub iters: u32, pub residual: f64 }
pub struct Report { pub summary: String, pub blocks: Vec<BlockSummary>,
                   pub warnings: Vec<String>, pub metrics: Metrics }
pub fn build_report(blocks: &[BlockSummary], warnings: Vec<String>, metrics: &Metrics) -> Report;
```