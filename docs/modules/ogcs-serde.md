# ogcs-serde — сериализация

Сквозной крейт, используется на уровнях 3 и выше. Feature-флаг `serde`.

## 1. Назначение

Читаемый (JSON) и быстрый компактный (binary) форматы модели, описание схемы,
версионирование и миграции, запись/чтение журналов операций. Обеспечивает корпус
эталонных моделей, обмен с инструментами и долговременную совместимость файлов.

## 2. Граф зависимостей

```mermaid
flowchart TB
    serde["ogcs-serde"] --> model["ogcs-model"] --> cons["ogcs-constraints"]
    cons --> geom["ogcs-geometry"] --> math["ogcs-math"] --> core["ogcs-core"]
    cons --> expr["ogcs-expr"]
    cons --> ad["ogcs-autodiff"] --> sparse["ogcs-sparse"] --> math

    api["ogcs-api"] -.-> serde
```

## 3. Структура

```
ogcs-serde/src/
├── lib.rs
├── json.rs
├── binary.rs
├── schema.rs
├── versioning.rs
├── migration.rs
└── journal_io.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::Result;
use ogcs_model::{Model, Journal};

// ── json.rs — читаемый формат (отладка, тесты, корпус) ────────────────────
pub fn to_json(m: &Model, pretty: bool) -> Result<String>;
pub fn from_json(s: &str) -> Result<Model>;

// ── binary.rs — быстрый компактный формат ─────────────────────────────────
pub fn to_binary(m: &Model) -> Result<Vec<u8>>;
pub fn from_binary(b: &[u8]) -> Result<Model>;

// ── schema.rs ─────────────────────────────────────────────────────────────
pub struct Schema { /* поля, типы, версии */ }
pub fn schema() -> Schema;

// ── versioning.rs ─────────────────────────────────────────────────────────
pub const SCHEMA_VERSION: u32 = 1;
pub fn read_version(b: &[u8]) -> Result<u32>;

// ── migration.rs ──────────────────────────────────────────────────────────
pub struct Document { /* промежуточное представление */ }
pub fn migrate(doc: Document, from: u32, to: u32) -> Result<Document>;

// ── journal_io.rs ─────────────────────────────────────────────────────────
pub fn write_journal(j: &Journal, w: &mut dyn Write) -> Result<()>;
pub fn read_journal(r: &mut dyn Read) -> Result<Journal>;
```