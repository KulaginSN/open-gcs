# OGCS: запуск и работа с `ogcs-viewer`

`ogcs-viewer` — отладочный инструмент, который загружает модель, решает её через
`ogcs-api`, строит декомпозицию и выводит текстовый отчёт о сущностях, ограничениях,
кластерах, блоках и итерациях. Окно **не создаётся**: `eframe` не входит в allowlist
проекта, поэтому кадр рисуется внеэкранно (`egui::Context`, время `0.0`), а результат
наблюдается по отчёту в stdout.

## 1. Сборка

```bash
cargo build -p ogcs-viewer
# или весь workspace:
cargo build --workspace
```

Бинарник: `target/debug/ogcs-viewer` (в release: `cargo build --release -p ogcs-viewer`,
`target/release/ogcs-viewer`).

## 2. Синтаксис запуска

```bash
./target/debug/ogcs-viewer <model.json|model.ogcb> [--width 1280] [--height 900]
./target/debug/ogcs-viewer --help
```

То же через cargo (аргументы после `--`):

```bash
cargo run -p ogcs-viewer -- /tmp/sketch.json --width 1024 --height 768
```

| Аргумент | Значение | По умолчанию |
|---|---|---|
| `<path>` | ровно один путь к файлу модели (обязателен) | — |
| `--width <f32>` | ширина внеэкранного кадра, `320.0 … 8192.0` | `1280.0` |
| `--height <f32>` | высота внеэкранного кадра, `320.0 … 8192.0` | `900.0` |
| `--help`, `-h` | печать справки и выход с кодом 0 | — |

Ограничения и сообщения об ошибках (код выхода 1, `Error::InvalidModel`):

- нет пути к модели — `ogcs-viewer: missing model path`;
- больше одного пути — `ogcs-viewer: more than one model path`;
- неизвестный флаг — `ogcs-viewer: unknown option`;
- флаг без значения — `ogcs-viewer: option requires a value`;
- значение не число/не конечное — `ogcs-viewer: invalid canvas size`;
- значение вне `320.0 … 8192.0` — `ogcs-viewer: canvas size out of range`;
- файл не читается — `ogcs-viewer: cannot read model`;
- пустой файл — `ogcs-viewer: empty model file`;
- `.json` не в UTF-8 — `ogcs-viewer: model is not utf-8`.

Опции и путь можно передавать в любом порядке; `--width` и `--height` принимают число
с плавающей точкой (`f32`).

## 3. Поддерживаемые форматы

Формат определяется по расширению имени файла:

- `*.json` — читается как UTF-8 и разбирается `ogcs_serde::from_json`;
- **любое другое расширение** (в usage указан `.ogcb`, CLI пишет `.ogb`) — читается как
  бинарный формат через `ogcs_serde::from_binary`.

Оба формата создаются и конвертируются инструментом `ogcs-cli`:

```bash
./target/debug/ogcs-cli convert /tmp/sketch.json /tmp/sketch.ogb
./target/debug/ogcs-viewer /tmp/sketch.ogb
```

## 4. Как получить модель для проверки

Если готовой модели нет, её генерирует `ogcs-gen`:

```bash
cargo run -p ogcs-gen -- --kind sketch2d --entities 6 --constraints 12 --seed 1 --out /tmp/sketch.json
./target/debug/ogcs-cli solve /tmp/sketch.json
./target/debug/ogcs-viewer /tmp/sketch.json
```

## 5. Что делает viewer

1. Читает файл (см. §3) и создаёт сессию: `Session::from_model(model)`.
2. Решает модель: `session.solve()?`.
3. Берёт решённую модель и строит структурную декомпозицию:
   `ogcs_decompose::structural_decompose(&solved, &solved.layout())?`.
4. Создаёт `ViewerApp::new(solved, decomposition, IterationLog::default())` и рисует кадр
   вне экрана (`render_headless`) в размере `--width × --height`.
5. Печатает в stdout:

```
модель / model: <путь>
кадр отрисован вне экрана / the frame was rendered off-screen
<сводка>
```

Формат сводки (`summary_lines`):

```
сущностей / entities: N
  <Debug(EntityId)> <Kind> dof=<dof> params=<params>
ограничений / constraints: M
  <Debug(ConstraintId)> <Kind> rows=<строк невязок> dof=<снятые DOF> -> <ID сущностей>
кластеров / clusters: 0
блоков / blocks: K
  block <i> entities=<n_vars> constraints=<n_eqs> dof=<n_vars - n_eqs>
итераций / iterations: 0
```

Пример реального вывода на сгенерированной модели (`/tmp/sketch.json`, 6 сущностей,
12 ограничений, 4 блока):

```
модель / model: /tmp/sketch.json
кадр отрисован вне экрана / the frame was rendered off-screen
сущностей / entities: 6
  Id<ogcs_core::id::EntityTag>(idx=0, gen=1) Point dof=2 params=2
  ...
ограничений / constraints: 12
  Id<ogcs_core::id::ConstraintTag>(idx=0, gen=1) Distance rows=1 dof=1 -> Id<ogcs_core::id::EntityTag>(idx=0, gen=1), Id<ogcs_core::id::EntityTag>(idx=1, gen=1)
  ...
кластеров / clusters: 0
блоков / blocks: 4
  block 0 entities=6 constraints=4 dof=2
  block 1 entities=1 constraints=0 dof=1
  block 2 entities=1 constraints=0 dof=1
  block 3 entities=8 constraints=8 dof=0
итераций / iterations: 0
```

## 6. Ограничения и особенности

- **Окна нет.** `eframe` исключён из allowlist зависимостей; кадр рисуется в
  `egui::Context` вне экрана и никуда не сохраняется. Полезная информация — текстовый
  отчёт в stdout.
- **Пустые кластеры и итерации.** Журнал итераций и жёсткие кластеры не входят в
  `SolveReport`/`Decomposition`, поэтому строки `кластеров / clusters: 0` и
  `итераций / iterations: 0` — штатное поведение, а не ошибка.
- **Лимиты вывода.** Кадр и отчёт усекаются: не более `MAX_ROWS = 512` строк, не более
  `MAX_GRAPH_NODES = 64` узлов графа, в списке ID — не более `MAX_ID_LIST = 12`.
- Строки таблиц упорядочены детерминированно; `Id<...>` печатается в форме `Debug`
  (`idx`, `gen`).
- Если решение вернуло ошибку (`Error`), viewer завершается с кодом 1 и печатает ошибку
  в stderr; статус решения в сводку не выводится.

См. также: `docs/API.md` (использование API), `docs/AGENT_GUIDE.md` (статус проекта и
карта кода).
