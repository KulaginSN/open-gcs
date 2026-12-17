# ogcs-viewer — отладочный визуализатор

Уровень 8, `tools/ogcs-viewer`.

## 1. Назначение

Интерактивный просмотр внутренностей решения на egui: граф ограничений, жёсткие
кластеры и блоки декомпозиции, сходимость итераций по блокам. Инструмент отладки
алгоритмов декомпозиции и численных методов.

## 2. Граф зависимостей

```mermaid
flowchart TB
    viewer["tools/ogcs-viewer"] --> api["ogcs-api"]
    viewer --> dec["ogcs-decompose"] --> model["ogcs-model"]
    viewer --> diag["ogcs-diagnostics"] --> core["ogcs-core"]
    viewer --> serde["ogcs-serde"]
    viewer -.-> egui["egui"]
    api --> solver["ogcs-solver"]
```

## 3. Структура

```
tools/ogcs-viewer/
├── Cargo.toml
└── src/
    └── main.rs      # ViewerApp: граф, кластеры, итерации
```

## 4. Контракты файлов

```rust
use ogcs_api::Session;
use ogcs_model::Model;
use ogcs_decompose::Decomposition;
use ogcs_diagnostics::IterationLog;

// ── main.rs — приложение egui ─────────────────────────────────────────────
struct ViewerApp { model: Model, dec: Arc<Decomposition>, log: IterationLog }

impl ViewerApp {
    fn new(model: Model, dec: Arc<Decomposition>, log: IterationLog) -> Self;
    fn draw_graph(&mut self, ui: &mut egui::Ui);
    fn draw_clusters(&mut self, ui: &mut egui::Ui);
    fn draw_convergence(&mut self, ui: &mut egui::Ui);
}

fn main() -> ogcs_core::Result<()>;
```