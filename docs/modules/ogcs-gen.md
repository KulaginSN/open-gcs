# ogcs-gen — генератор синтетических моделей

Уровень 8, `tools/ogcs-gen`.

## 1. Назначение

Генерация синтетических нагрузочных моделей заданного размера и типа для бенчмарков
и стресс-тестов: большие эскизы, сборки, патологии. Питает `benches/` и `corpus/`.

## 2. Граф зависимостей

```mermaid
flowchart TB
    gen["tools/ogcs-gen"] --> api["ogcs-api"]
    gen --> serde["ogcs-serde"] --> model["ogcs-model"]
    api --> solver["ogcs-solver"] --> core["ogcs-core"]

    benches["benches/"] -.-> gen
    corpus["corpus/"] -.-> gen
```

## 3. Структура

```
tools/ogcs-gen/
├── Cargo.toml
└── src/
    └── main.rs      # спецификация генерации, запись модели
```

## 4. Контракты файлов

```rust
use ogcs_core::Result;
use ogcs_model::Model;
use ogcs_serde::{to_json, to_binary};

// ── main.rs ───────────────────────────────────────────────────────────────
pub enum GenKind { Sketch2D, Assembly3D, Pathological }
pub struct GenSpec { pub entities: usize, pub constraints: usize, pub seed: u64, pub kind: GenKind }
pub fn generate(spec: &GenSpec) -> Model;
fn main() -> Result<()>;
```