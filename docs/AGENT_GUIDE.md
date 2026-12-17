# OGCS: руководство для AI-агентов

Короткая инструкция — в `AGENTS.md` в корне. Здесь — карта кода, статус и известные проблемы.

## 1. Карта слоёв

Уровни и белый список рёбер — `ARCHITECTURE.md` §2–§3. Правило: зависимость идёт строго вниз,
кроме перечисленных внутриуровневых рёбер. Нарушение = ошибка проекта.

Владельцы ключевых типов — `ARCHITECTURE.md` §4. Коротко:

| Тип | Крейт |
|---|---|
| `Scalar`, `Id<T>`, `Arena`, `Tolerances`, `Error`, `Budget`, `DetMap`, `BitSet` | `ogcs-core` |
| `VarLayout`, `ResidualBlock`, `JacobianBlock` | `ogcs-autodiff` |
| `Entity`, `ParamLayout` | `ogcs-geometry` |
| `Constraint`, `ConstraintKind`, `Registry`, `ConstraintFactory`, `ConstraintArgs` | `ogcs-constraints` |
| `Model`, `Snapshot`, `ChangeSet`, `Journal` | `ogcs-model` |
| `Engine`, `Settings`, `SolveResult` | `ogcs-solver` |
| `Plan`, `Step`, `build_plan` | `ogcs-planner` |
| `Mechanism`, `MotionStudy`, `MotionLaw` | `ogcs-kinematics` |

`Id<T>`: индекс + поколение; `Default` даёт невалидный ID. Не сравнивай ID разных арен.

## 2. Конвейер решения

9 стадий: Prepare → Analyze → Decompose → Plan → Execute → Verify → Report, Commit отдельно
(`ARCHITECTURE.md` §7). Стадии лежат в `crates/ogcs-solver/src/stages/`. Лестница стратегий
на блок — `ARCHITECTURE.md` §8 (Propagate → Analytic → Newton → Dogleg/LM → LM+restart → Homotopy).

## 3. Недавние архитектурные изменения

Эти решения приняты при сборке `ogcs-solver`, `ogcs-drag` и адаптации `ogcs-api` (вариант B).
Сохраняй их, если не получил иного указания.

- **Имена видов.** `EntityKind`: `Point`, `Line`, `Circle`, `Arc`, `BSpline` (без суффикса `2`).
  `ConstraintKind`: `Horizontal`, `Vertical`, `Fix`, `Insert`, `Revolute`, `Slider`, `Lock`,
  `Gear`. Потребители в workspace обновлены.
- **Модель и API построителей.** `Model::add_entity(kind, params)` и
  `Model::add_constraint(kind, entities, values)` — новые конструкторы по виду; объектные
  версии переименованы в `add_entity_obj`/`add_constraint_obj`. Транзакции — `Model::begin`,
  `commit`, `rollback` (снимок в `backup`); события — `drain_events`/`push_event`/`ModelEvent`;
  статусы — `set_statuses`/`entity_status`; вставка — `add_sketch`, `add_body`, `attach`,
  `add_mate`, `bind_param` (размер ограничения → `Value::Param`).
- **Решатель.** `Engine::solve_snapshot(snap, cs, budget)` — прежний `solve` по снимку;
  `Engine::solve(&mut Model, &Budget)` — снимок, стадии, `commit`, статусы, событие `Solved`.
  `SolveResult` содержит `dof`, `conflicts`, `explanation`; `Settings: Default` — `Precise`.
  Запросы `Engine::{dof, conflicts, redundant, free_motions, explain, suggestions}`
  принимают `&Model` (анализ выполняется заново, без записи в кэши).
- **Перетаскивание.** `DragSession` — фасад `{ target, state: Option<DragState> }`:
  `new(target)`, `move_to(model, engine, cursor, dt)` (подготовка на первом кадре, бюджет
  16 мс / 3 итерации), `finish(model, engine)` (доводка через переданный движок). Пустая
  модель в `finish` решается `Engine::solve` → `Solved`.
- **Снимок модели.** `ogcs_model::Snapshot` разделяет объекты через `Arc<dyn Entity>` и
  `Arc<dyn Constraint>` (`EntityRec`, `ConstraintRec`). `Snapshot::to_model()` даёт рабочую копию;
  `make_mut` при разделении клонирует арены.
- **Раскладка параметров.** `ParamLayout::from_var_ids(...)` строит раскладку по реальным `VarId`.
  `Model::layout()` и `Snapshot::layout()` используют его. Не используй `VarId::default()` как
  «настоящий» ID: он только часовой.
- **Установка значений.** `Model::set_values_in_layout`, `Model::set_constraint_value`,
  `Model::params_mut`. Для размера ограничения — метод `Constraint::set_dimension` с реализацией
  по умолчанию (ошибка `InvalidModel`); переопределён в `d2/{distance,angle,radius,length}.rs`
  и `d3/{angle,distance}.rs`.
- **План.** `ogcs_planner::build_plan(&Model, &Decomposition, &Analysis)` строит по одному
  `Step::NumericBlock` на подсистему. Волны — `Plan::waves()`. Элементы волны — индексы шагов,
  а не ID подсистем: `parallel.rs` разрешает шаг через `plan.step(i)`.
- **Реестр фабрик API.** `Session` хранит `entity_factories` и `constraint_registry`
  (`ogcs_constraints::Registry`). `Model` фабрик не знает.
- **Битовые множества.** `BitSet::with_len(n)` вместо `BitSet::new(n)`.
- **Инкрементальность.** `incremental.rs` сейчас консервативен: при любом изменении
  (`!cs.is_empty()`) помечаются все блоки. Точный расчёт `touched` не реализован.

## 4. Статус проекта

| Крейт | Сборка | Тесты |
|---|---|---|
| `ogcs-core`, `ogcs-math`, `ogcs-sparse`, `ogcs-autodiff`, `ogcs-geometry`, `ogcs-expr`, `ogcs-constraints`, `ogcs-model`, `ogcs-decompose`, `ogcs-analysis`, `ogcs-graph`, `ogcs-analytic`, `ogcs-branch`, `ogcs-numeric`, `ogcs-planner`, `ogcs-kinematics`, `ogcs-drag`, `ogcs-api`, `ogcs-diagnostics`, `ogcs-serde`, `ogcs-solver`, `ogcs-cli` | OK | OK |
| `ogcs-testkit`, `ogcs-ffi-c`, `ogcs-wasm`, `ogcs-py`, `ogcs-replay`, `ogcs-gen`, `ogcs-viewer` | OK | OK |

`ogcs-cli` собирается и запускается (`cargo build -p ogcs-cli && ./target/debug/ogcs-cli`).
Инструменты `ogcs-gen`, `ogcs-replay`, `ogcs-viewer` также собираются и запускаются.
`ogcs-py`: `build.rs` добавляет в путь линкера каталог `LIBPL` интерпретатора, если в нём есть
симлинк `libpython*.so` (дистрибутив без `python3-dev`); при отсутствии симлинка нужен
`python3-dev`.

Все тесты проходят: `cargo test --no-fail-fast --workspace` — **2177 passed, 0 failed,
3 ignored**. Ранее падавшие 14 тестов в 6 нижних крейтах исправлены:

- `ogcs-analytic` (`ssa_ambiguous_case_has_two_solutions`) — данные теста заменены на
  действительно неоднозначный SSA (`Ssa(3.0, 4.0, 0.5)`).
- `ogcs-branch` (`positive_tetrahedron_is_positive`, `mirrored_tetrahedron_is_negative`) —
  знак тетраэдров приведён к конвенции `orient3d` из `ogcs-math`.
- `ogcs-graph` (`bipartite`, `constraint_graph`, `scc`) — исправлены некорректные ожидания
  и инициализация тестовых структур.
- `ogcs-kinematics` (`four_bar_linkage_has_one_dof` → `spatial_four_bar_clamps_to_zero_and_single_hinge_has_one_dof`) —
  проверка приведена к пространственной формуле Грюблера–Куцбаха.
- `ogcs-numeric` — перенос статуса внутреннего решателя в лексикографических приоритетах;
  критерий сходимости AL по нарушению и статусу внутреннего LM; KKT-критерий сходимости,
  множители и штрафной мерит активного набора; LM не объявляет сходимость до первого
  принятого шага; тест доверительной области использует радиус, вмещающий полный шаг GN.
- `ogcs-planner` — учёт `has_soft` в `warm_allowed` для Newton/Dogleg; гомотопия как
  поглощающее состояние не получает запасных методов.

## 5. Совместимость и адаптация верхних крейтов

Недостающие методы нижних крейтов реализованы, а привязки и инструменты адаптированы под
актуальный контракт:

- `ogcs-api`: `Session::from_model(Model) -> Session` (без `Result`), `Session::last_result()` /
  `into_last_result()` (полный `SolveResult` последнего решения); `report_from` принимает
  `&SolveResult`; совместимый слой `add_point`/`add_line`/`add_distance`/`add_horizontal`/`fix`/
  `drag_update` и `to_json`/`from_json` (feature `serde`). `SolveReport` не содержит
  `decomposition`/`log`.
- `ogcs-model`: `Model::{scale_lengths, reorder_constraints}`.
- `ogcs-diagnostics`: `decode_dump(&[u8]) -> Result<FailureDump>`; `FailureDump` хранит
  `model_bin`, `change_set_bin`, `settings_bin`, `log`, `version`, `error`.
- `ogcs-constraints`: `Registry::builtin()` поддерживает 3D-виды (`Coincident3`, `Distance3`,
  `Angle3`, `Parallel3`, `Perpendicular3`, `Concentric3`, `Symmetric3`, `Tangent3`);
  `Distance3`/`Angle3` реализуют `dimension()`; `Distance2`/`Parallel2` — `degeneracy()`.
- `ogcs-serde`: DTO поддерживает `Horizontal`, `Vertical` и 3D-виды.
- `ogcs-testkit`, `ogcs-ffi-c`, `ogcs-wasm`, `ogcs-py` (pyo3 0.30; в тестах `Python::initialize()`),
  `ogcs-replay`, `ogcs-gen` (`&[f64]` в `add_constraint`, `Direction3` вместо `Line3`,
  `to_json(&m, false)`), `ogcs-viewer` (декомпозиция через `structural_decompose`, журнал итераций
  и жёсткие кластеры в `SolveReport`/`Decomposition` не входят — соответствующие таблицы пусты)
  собираются и проходят тесты.

Контракты в `docs/modules/*.md` в части этих имён частично устарели.

## 6. Что проверять перед завершением задачи

1. `cargo check --workspace --all-targets` — без новых ошибок.
2. `cargo test --no-fail-fast -p <затронутые крейты>` — новые падения недопустимы (все тесты должны оставаться зелёными).
3. Если менял публичные контракты — обнови `docs/modules/<crate>.md`, `docs/API.md` и `docs/AGENT_GUIDE.md`.
4. Не коммить без запроса пользователя.
