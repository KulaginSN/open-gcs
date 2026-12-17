<p align="center">
  <img src="logo.svg" alt="OGCS — Open Geometry Constraint Solver" width="680">
</p>

# OGCS — Open Geometry Constraint Solver

**Версия:** `0.1.0` (workspace, `Cargo.toml`: `workspace.package.version`)

**Лицензия:** MIT

**Язык:** Rust 1.80+, edition 2021, resolver 2

OGCS — решатель геометрических ограничений для встраивания в САПР. Workspace организован
слоями: от ядра (`ogcs-core`) через геометрию, ограничения, модель, анализ, планирование,
аналитические и численные решатели к публичному API (`ogcs-api`), привязкам
(FFI-C, Python, WASM) и инструментам (`ogcs-cli`, `ogcs-gen`, `ogcs-replay`, `ogcs-viewer`).
Детерминизм обеспечивается упорядоченными коллекциями (`DetMap`/`BitSet`), паник в
библиотечном коде нет, ошибки типизированные (`ogcs_core::Error`).

## Быстрый старт

```bash
cargo build --workspace                              # сборка всего workspace
cargo check --workspace --all-targets                # проверка (без ошибок и предупреждений)
cargo test --no-fail-fast --workspace                # все тесты (2197 passed, 0 failed)
cargo build -p ogcs-cli && ./target/debug/ogcs-cli   # CLI (solve, analyze, bench, convert)
```

Пример использования API:

```bash
cargo run -p ogcs-api --example quickstart
```

Тестовая модель и просмотр:

```bash
cargo run -p ogcs-gen -- --kind sketch2d --entities 6 --constraints 12 --seed 1 --out /tmp/sketch.json
./target/debug/ogcs-cli solve /tmp/sketch.json
cargo run -p ogcs-viewer -- /tmp/sketch.json
```

## Документация

| Документ | Содержимое |
|---|---|
| `AGENTS.md` | краткие правила для AI-агентов |
| `ARCHITECTURE.md` | слои, белый список зависимостей, конвейер решения |
| `docs/API.md` | полное руководство по `ogcs-api` |
| `docs/VIEWER.md` | сборка и запуск `ogcs-viewer` |
| `docs/AGENT_GUIDE.md` | карта кода, статус, известные проблемы |
| `docs/modules/*.md` | контракты модулей (частично устарели) |

## Структура

| Путь | Содержимое |
|---|---|
| `crates/ogcs-*` | библиотечные крейты по слоям (см. `ARCHITECTURE.md` §2) |
| `crates/ogcs-ffi-c`, `ogcs-py`, `ogcs-wasm` | привязки: C ABI, Python (pyo3), WebAssembly |
| `crates/ogcs-testkit` | тестовая обвязка |
| `tools/ogcs-cli` | CLI: `solve`, `analyze`, `bench`, `convert` |
| `tools/ogcs-gen` | генератор тестовых моделей |
| `tools/ogcs-replay` | воспроизведение дампов отказов |
| `tools/ogcs-viewer` | внеэкранный просмотрщик и текстовый отчёт |
| `tests/` | determinism / integration / metamorphic / regression |

## Бенчмарки

`bench/run.sh` генерирует модели `ogcs-gen` (виды `sketch2d`, `assembly3d`) и пишет CSV
с временем решения и столбцом `status` (статус `ogcs-cli solve --reference`):
`Solved` — все блоки решены из эталона ветви, `PartiallySolved` — часть блоков не решена
или обнаружен переворот ветви, `Conflicting` — найдены MUS-конфликты, `Timeout` — исчерпан
бюджет итераций. Вид `pathological` — диагностический корпус с намеренными конфликтами
(одна пара прямых с разными значениями ограничений при `n ≥ 200`), в замеры производительности
он не входит и запускается отдельно: `bench/run.sh --kinds pathological`.

## Статус

Состояние на момент последней проверки:

- `cargo check --workspace --all-targets` — успешно, **0 ошибок и 0 предупреждений**.
- `cargo build --workspace` — успешно.
- `cargo test --no-fail-fast --workspace` — **2197 passed, 0 failed, 3 ignored**.
  Все крейты, привязки и инструменты зелёные. Ранее падавшие 14 тестов в 6 нижних крейтах
  (`ogcs-analytic`, `ogcs-branch`, `ogcs-graph`, `ogcs-kinematics`, `ogcs-numeric`,
  `ogcs-planner`) исправлены: уточнены данные/ожидания неверных тестов и исправлены
  реализации стратегии планирования, LM, активного набора, расширенного лагранжиана и
  лексикографических приоритетов.

При запуске `cargo test --workspace` без `--no-fail-fast` прогон останавливается на первом
падающем крейте — используйте `--no-fail-fast`.

### Известные ограничения

- `ogcs-viewer`: окно не создаётся (`eframe` вне allowlist), кадр рисуется вне экрана;
  таблицы кластеров и итераций всегда пусты (журнал итераций и жёсткие кластеры не входят
  в `SolveReport`/`Decomposition`); вывод ограничен `MAX_ROWS = 512`,
  `MAX_GRAPH_NODES = 64`, `MAX_ID_LIST = 12`.
- `ogcs-api`: feature `serde` (методы `Session::to_json`/`from_json`) не включён по умолчанию;
  `ParamHandle` нельзя получить публичным методом API (метод `dimension_param` зарезервирован
  для привязок и расширений).
- `CHANGELOG.md`, `clippy.toml`, `rustfmt.toml` пока пусты.
- `docs/modules/*.md` частично отражают прежние имена/контракты (см. `docs/AGENT_GUIDE.md` §5).
- Git-репозиторий в рабочей копии отсутствует.

Подробнее о статусе и причинах — в `docs/AGENT_GUIDE.md` §4, о запуске просмотрщика —
в `docs/VIEWER.md`.
