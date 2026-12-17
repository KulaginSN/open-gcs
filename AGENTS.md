# AGENTS.md — инструкции для AI-агентов

Репозиторий: **OGCS** (Open Geometry Constraint Solver) — Rust workspace, решатель геометрических
ограничений для встраивания в САПР. Лицензия MIT. Rust 1.80+, resolver 2.

Подробная архитектура: `ARCHITECTURE.md`. Контракты модулей: `docs/modules/*.md`.
Руководство по API: `docs/API.md`. Подробное руководство для агентов: `docs/AGENT_GUIDE.md`.

## Текущее состояние (важно прочитать первым)

- Собирается весь workspace: библиотечные крейты до `ogcs-api`, привязки (`ogcs-testkit`,
  `ogcs-ffi-c`, `ogcs-wasm`, `ogcs-py`) и инструменты (`ogcs-cli`, `ogcs-replay`, `ogcs-gen`,
  `ogcs-viewer`).
- CLI работает: `cargo build -p ogcs-cli && ./target/debug/ogcs-cli` (`solve`, `analyze`,
  `bench`, `convert`).
- Тесты: все проходят (`cargo test --no-fail-fast --workspace` — 2177 passed, 0 failed,
  3 ignored) во всех крейтах и инструментах, включая `ogcs-testkit`, `ogcs-ffi-c`,
  `ogcs-wasm`, `ogcs-py`, `ogcs-cli`, `ogcs-replay`, `ogcs-gen`, `ogcs-viewer`.
- `ogcs-py`: при отсутствии `python3-dev` `build.rs` добавляет в путь линкера каталог
  `LIBPL` интерпретатора (`PYO3_PYTHON` или `python3`), если там есть симлинк
  `libpython*.so`. Если симлинка нет вовсе — нужен пакет `python3-dev` (или `extension-module`
  для сборки колеса).
- Перед любой правкой проверь, что не ломаешь сборку нижних крейтов и `ogcs-api`.

## Команды

```bash
cargo check --workspace --all-targets          # полная проверка всего workspace
cargo test --no-fail-fast --workspace          # все тесты
cargo test --no-fail-fast -p ogcs-core          # тесты одного крейта
cargo test --no-fail-fast -p <crate1> -p <crate2>   # набор крейтов, без остановки на первом падении
cargo build -p ogcs-cli && ./target/debug/ogcs-cli  # сборка и запуск CLI
```

Не запускай `cargo test --workspace` без `--no-fail-fast`: первый падающий крейт остановит прогон.

## Правила правок

- Минимальные изменения: делай ровно то, что нужно для задачи.
- Не вноси зависимости вверх по слоям и вне белого списка (`ARCHITECTURE.md` §3).
  Любой крейт не зависит от `ogcs-testkit`, в том числе в dev-dependencies.
- Заголовок каждого файла — SPDX-строка и блок «Крейт / Файл / Назначение / Математика».
  Комментарии двуязычные (русский + английский), как в существующем коде.
- `#![forbid(unsafe_code)]` в крейтах. Паник в библиотечном коде быть не должно: ошибки типизированные
  (`ogcs_core::Error`).
- Если нашел мертый код, найди ему применение, не удаляй без согласия пользователя!
- Детерминизм: порядок итерации — через `DetMap`/`BitSet`, не через `HashMap`.
- Не выдумывай правила: `CHANGELOG.md`, `clippy.toml`, `rustfmt.toml` сейчас пусты.
- Git-мутации (`commit`, `push`, `reset`, `rebase`) — только по явной просьбе пользователя.

## Где что лежит

| Путь | Содержимое |
|---|---|
| `crates/ogcs-*` | библиотечные крейты по слоям (см. `ARCHITECTURE.md` §2) |
| `tools/ogcs-*` | бинарные инструменты (cli, replay, gen, viewer) |
| `tests/` | determinism / integration / metamorphic / regression |
| `docs/modules/` | контракт каждого крейта |

## Что делать с ошибкой сборки

1. Найди точное место: `cargo check -p <crate> --message-format=short`.
2. Если метода или варианта нет в нижнем крейте — сначала проверь `docs/modules/<crate>.md`.
   Не додумывай API: зафиксируй расхождение в ответе пользователю.
3. Не заглушай ошибки `todo!()`/`unwrap()`, не отключай тесты ради зелёной сборки.
4. Если нижний крейт расширяется (новый вариант enum, метод трейта, поле результата) —
   обновляй всех потребителей в workspace; переименования делай осознанно, а не «костылём».
