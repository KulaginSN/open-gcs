# OGCS: полное руководство по API

Крейт `ogcs-api` (уровень 7) — публичный фасад решателя (SemVer). Привязки
(`ogcs-ffi-c`, `ogcs-py`, `ogcs-wasm`) и инструменты (`ogcs-cli`, `ogcs-gen`,
`ogcs-replay`, `ogcs-viewer`) строятся поверх него.

> **Статус.** `cargo check --workspace --all-targets` проходит без ошибок и предупреждений.
> `ogcs-api` и его потребители собираются; все тесты workspace зелёные (2177 passed, 0 failed).

Содержание:

1. [Подключение](#1-подключение)
2. [Быстрый старт](#2-быстрый-старт)
3. [Основные понятия](#3-основные-понятия)
4. [Настройки и бюджет](#4-настройки-и-бюджет)
5. [Построение модели](#5-построение-модели)
6. [Чтение модели](#6-чтение-модели)
7. [Решение и результат](#7-решение-и-результат)
8. [Запросы](#8-запросы)
9. [Журнал, отмена и события](#9-журнал-отмена-и-события)
10. [Перетаскивание](#10-перетаскивание)
11. [Механизмы](#11-механизмы)
12. [Расширения: пользовательские фабрики](#12-расширения-пользовательские-фабрики)
13. [Сериализация](#13-сериализация)
14. [Ошибки](#14-ошибки)
15. [Привязки и инструменты](#15-привязки-и-инструменты)

## 1. Подключение

```toml
[dependencies]
ogcs-api = { path = "../crates/ogcs-api" }
ogcs-core = { path = "../crates/ogcs-core" }   # Error, Result, Id<T>, Budget
ogcs-serde = { path = "../crates/ogcs-serde" } # если нужна сериализация
```

Features крейта `ogcs-api`:

| Feature | Назначение |
|---|---|
| `serde` | `Session::to_json()` / `Session::from_json(text)` через `ogcs-serde` |
| `parallel` | параллельное исполнение волн плана (`ogcs-solver/parallel`) |
| `tracing` | трассировка решателя |
| `debug-checks` | дополнительные проверки видов сущностей в построителях |

По умолчанию `default = []` (`serde` не включён). Импорт:

```rust
use ogcs_api::prelude::*;
```

`prelude` реэкспортирует основные типы API (`Session`, дескрипторы, построители, `PlaneRef`,
`SolveReport`, `DragTarget`, `DragFrame`, `MotionLaw`, `MotionStudy`, `Trajectory`,
`Callbacks`, `Progress`, `EntityFactory`, `EntityArgs`, `ConstraintFactory`, `Subscriber`,
`Journal`, `ModelEvent`) и граничные типы (`Budget`, `Result`, `SolveStatus`, `EntityStatus`,
`Settings`, `Profile`, `SolveResult`, `Model`, `EntityKind`, `ConstraintKind`, `Transform3`,
`Vec2`, `Entity`, `Constraint`, отчёты анализа и `Report`). Тип ошибки `Error`
и `Tolerances` берутся из `ogcs_core`. При необходимости подключайте модули явно:
`ogcs_api::{session, transaction, sketch_builder, assembly_builder, handles, queries, drag,
kinematics, callbacks, extension, prelude}` или берите типы из корня крейта.

## 2. Быстрый старт

Полный исполняемый пример — `crates/ogcs-api/examples/quickstart.rs`:

```bash
cargo run -p ogcs-api --example quickstart
```

Минимальный сценарий:

```rust
use ogcs_api::prelude::*;

fn main() -> Result<()> {
    let mut s = Session::new(Settings::precise());

    let mut tx = s.begin();
    let mut sk = tx.sketch_on_plane(PlaneRef::XY);
    let a = sk.point(0.0, 0.0);
    let b = sk.point(10.0, 0.0);
    let l = sk.line(a, b);
    sk.horizontal(l);
    sk.distance(a, b, 10.0);
    sk.fix(a);
    sk.finish();
    tx.commit()?;

    let report = s.solve()?;
    println!(
        "{:?}, невязка {:.3e}, DOF {} из {}",
        report.status, report.max_residual, report.dof.remaining, report.dof.total
    );
    let p = s.position(a);
    println!("a = ({}, {})", p.x, p.y);
    Ok(())
}
```

Важно: `solve()` возвращает `Ok(SolveReport)` и у недоопределённой модели (`status: Solved`,
но `dof.remaining > 0`). Проверяйте `status`, `dof.remaining`, `conflicts` и `explanation`,
а не только `Result`.

## 3. Основные понятия

- **Сессия** `Session` владеет моделью `Model` и настройками решателя; изменения идут через неё.
- **Транзакции.** `Session::begin()` возвращает `TransactionHandle`; изменения применяются
  в `commit()`. Построители не возвращают `Result`: первая ошибка запоминается, а `commit()`
  откатывает транзакцию и возвращает `Err(Error)`. Незакрытая транзакция откатывается в `Drop`.
- **Дескрипторы** (`PointHandle`, `LineHandle`, `EntityHandle`, `ConstraintHandle`,
  `SketchHandle`, `BodyHandle`, `ParamHandle`, `AssemblyHandle`) непрозрачны: поля закрыты,
  создаются только построителями. `EntityHandle`, `ConstraintHandle`, `PointHandle`,
  `LineHandle` имеют `as_u64()` и `from_u64(u64)` для границ (FFI, JSON, таблицы) и
  преобразование `PointHandle`/`LineHandle -> EntityHandle` через `From`/`Into`.
  `Default` дескриптора — невалидный ID, не используйте его как настоящий.
- **Единицы.** Внутри всё безразмерно; пересчёт единиц — на стороне пользователя.
  Угол в `SketchBuilder::angle` задаётся в градусах, `Session::value` возвращает радианы.
- **Детерминизм.** Коллекции упорядочены (`DetMap`/`BitSet`), одинаковый вход даёт один результат.
- **Ошибки** типизированные (`ogcs_core::Error`), паник в библиотечном коде нет.

## 4. Настройки и бюджет

### `Settings`

```rust
pub struct Settings {
    pub profile: Profile,          // Interactive | Precise | Robust
    pub threads: usize,
    pub tolerances: Tolerances,
    pub enable_homotopy: bool,
    pub verify_branches: bool,
    pub max_restarts: u32,
}
```

- `Settings::interactive()` — свободные допуски и короткий бюджет (интерактив, перетаскивание).
- `Settings::precise()` — точное решение; `Settings::default()` равен `precise()`.
- `Settings::robust()` — консервативно: проверка ветвей и рестарты.

```rust
let mut settings = Settings::robust();
settings.threads = 4;
let s = Session::new(settings);
```

### `Budget`

```rust
pub struct Budget {
    pub deadline_us: Option<u64>, // дедлайн в микросекундах
    pub max_iters: u32,           // лимит итераций
    pub max_memory: usize,        // лимит памяти в байтах
}
```

- `Budget::interactive()` — 3 итерации и дедлайн 16 мс (`INTERACTIVE_BUDGET_US = 16_000`).
- `Budget::precise()` — 50 итераций.
- Бюджет `Session::solve()` по умолчанию: `deadline_us: None`, `max_iters: 1000`
  (`DEFAULT_MAX_ITERS`), `max_memory: usize::MAX`.
- Ручной бюджет: `Budget { deadline_us: Some(100_000), max_iters: 200, max_memory: 64 << 20 }`.
- Бюджет проверяется каждые `BUDGET_CHECK_EVERY = 16` итераций; исчерпание даёт статус
  `Timeout` в отчёте (или `Error::BudgetExceeded`).

`Session::solve_with(&Budget)` принимает бюджет по ссылке.

## 5. Построение модели

### 5.1 Транзакция

```rust
let mut tx = s.begin();
let mut sk = tx.sketch_on_plane(PlaneRef::XY); // эскиз
// или:
let mut asm = tx.assembly();                   // сборка
// ... построение ...
sk.finish();
tx.commit()?; // первая ошибка построителя -> rollback + Err
```

| Метод `TransactionHandle` | Назначение |
|---|---|
| `sketch_on_plane(PlaneRef)` | открыть `SketchBuilder` для эскиза на плоскости |
| `assembly()` | открыть `AssemblyBuilder` для сборки тел |
| `commit()` | применить изменения; при ошибке построителя — откат и `Err` |
| `rollback()` | явно откатить транзакцию |
| `Drop` | откатывает незакрытую транзакцию |

`PlaneRef`:

| Вариант | Базис |
|---|---|
| `PlaneRef::XY` | o = `[0,0,0]`, x = `[1,0,0]`, y = `[0,1,0]` |
| `PlaneRef::YZ` | o = `[0,0,0]`, x = `[0,1,0]`, y = `[0,0,1]` |
| `PlaneRef::ZX` | o = `[0,0,0]`, x = `[0,0,1]`, y = `[1,0,0]` |
| `PlaneRef::Entity(EntityHandle)` | плоскость существующей сущности (`Model::plane_basis`) |

### 5.2 `SketchBuilder` — 2D-эскиз

Сущности:

| Метод | Возвращает | Описание |
|---|---|---|
| `point(x, y)` | `PointHandle` | точка; координаты должны быть конечными |
| `line(a, b)` | `LineHandle` | прямая/отрезок по двум `PointHandle` |
| `circle(c, r)` | `EntityHandle` | окружность с центром `c` и радиусом `r` (`r ≥ 0`) |
| `arc(c, a, b)` | `EntityHandle` | дуга окружности по центру и двум точкам |
| `spline(&[PointHandle])` | `EntityHandle` | сплайн по ≥ 2 точкам; иначе ошибка в транзакцию |

Ограничения:

| Метод | Сигнатура | Описание |
|---|---|---|
| `coincident` | `(a, b: PointHandle)` | совпадение точек |
| `distance` | `(a, b: PointHandle, d: f64)` | расстояние `d ≥ 0` между точками |
| `horizontal` / `vertical` | `(l: LineHandle)` | горизонтальность / вертикальность прямой |
| `parallel` / `perpendicular` | `(a, b: LineHandle)` | параллельность / перпендикулярность прямых |
| `tangent` | `(a, b: EntityHandle)` | касание сущностей |
| `equal` | `(a, b: EntityHandle)` | равные радиусы для круга/дуги, иначе равные длины |
| `symmetric` | `(a, b: PointHandle, axis: LineHandle)` | симметрия точек относительно прямой |
| `radius` | `(c: EntityHandle, r: f64)` | радиус окружности/дуги (`r ≥ 0`) |
| `angle` | `(a, b: LineHandle, deg: f64)` | угол между прямыми в **градусах** (внутрь — радианы) |
| `fix` | `(e: impl Into<EntityHandle>)` | фиксация текущих параметров сущности |
| `dimension_param` | `(c: ConstraintHandle, p: ParamHandle) -> Result<()>` | привязка размера к параметру |

`finish(self) -> SketchHandle` завершает эскиз.

Ошибки аргументов (NaN, ∞, отрицательное расстояние/радиус, короткий сплайн, неверная
арность, `ratio = 0` и т. п.) откладываются до `commit()`. Под feature `debug-checks`
дополнительно проверяются виды сущностей (например, что `horizontal`, `vertical`, `parallel`,
`perpendicular`, `angle` получают `Line`).

`dimension_param` возвращает `Result` сразу; публичного способа создать `ParamHandle`
в `ogcs-api` нет (поле закрыто) — метод предназначен для привязок и расширений, у которых
есть `ParamId` из модели.

Пример:

```rust
let mut tx = s.begin();
let mut sk = tx.sketch_on_plane(PlaneRef::YZ);
let a = sk.point(0.0, 0.0);
let b = sk.point(10.0, 0.0);
let l = sk.line(a, b);
let c = sk.circle(a, 5.0);
sk.horizontal(l);
sk.radius(c, 5.0);
sk.distance(a, b, 10.0);
sk.fix(a);
let sketch = sk.finish();
tx.commit()?;
```

### 5.3 `AssemblyBuilder` — сборка тел

| Метод | Возвращает | Описание |
|---|---|---|
| `body(frame: Transform3)` | `BodyHandle` | тело с преобразованием; `Transform3::default()` — единичное; первое тело — корневое |
| `attach(b: BodyHandle, e: EntityHandle)` | `Result<()>` | привязать сущность к телу (ошибка сразу) |
| `insert(a, b: BodyHandle)` | `ConstraintHandle` | сопряжение вставкой |
| `revolute(a, b: BodyHandle)` | `ConstraintHandle` | вращательное сопряжение |
| `slider(a, b: BodyHandle)` | `ConstraintHandle` | поступательное сопряжение |
| `lock(a, b: BodyHandle)` | `ConstraintHandle` | жёсткая блокировка |
| `gear(a, b: BodyHandle, ratio: f64)` | `ConstraintHandle` | зубчатое зацепление; `ratio` конечно и ≠ 0 |
| `finish()` | `AssemblyHandle` | завершить сборку; корневое тело или `Default`-дескриптор |

### 5.4 Удобный слой `Session` (для привязок и простых сценариев)

| Метод | Возвращает | Описание |
|---|---|---|
| `add_point(x, y)` | `Result<EntityHandle>` | добавить изолированную 2D-точку |
| `add_line(a, b: EntityHandle)` | `Result<EntityHandle>` | прямая по двум сущностям-точкам |
| `add_distance(a, b: EntityHandle, d: f64)` | `Result<ConstraintHandle>` | размер между сущностями |
| `add_horizontal(l: EntityHandle)` | `Result<ConstraintHandle>` | горизонтальность прямой |
| `fix(e: EntityHandle)` | `Result<ConstraintHandle>` | фиксация сущности |
| `drag_update(x, y, dt: f64)` | `Result<SolveReport>` | потянуть **последнюю добавленную точку** в `(x, y)` за время `dt` (секунды, ≥ 0), выполнить шаг и вернуть отчёт |
| `to_json()` / `from_json(text)` | `Result<String>` / `Result<Session>` | только с feature `serde` (см. §13) |

Методы создают элементы сразу, без транзакции. Их используют `ogcs-ffi-c`, `ogcs-wasm`,
`ogcs-py`.

## 6. Чтение модели

`Session::model(&self) -> &Model` — доступ только для чтения. Полезные методы `Model`:

| Метод | Результат |
|---|---|
| `entity_ids()` / `constraint_ids()` | итераторы `EntityId` / `ConstraintId` в детерминированном порядке |
| `entity(id)` / `constraint(id)` | `Option<&dyn Entity>` / `Option<&dyn Constraint>` |
| `vars_of(e)` | `&[VarId]` переменные сущности |
| `workplane_of(e)` / `sketch_of(e)` | рабочая плоскость / эскиз сущности |
| `params()` / `params_mut()` | срез значений параметров |
| `layout()` | `ParamLayout` для проекции в вектор значений (`values_in_layout`) |
| `entity_kind(id)`, `entity_params(id)` | вид и параметры сущности |
| `entity_status(id)` | `EntityStatus` после решения |
| `point_position(id)` | `Vec2` позиции точки |
| `constraint_value(id)` | значение размера |
| `plane_basis(id)` | `Result<([f64;3], [f64;3], [f64;3])>` |

Изменяющие методы `Model` (`set_constraint_value`, `scale_lengths`, `remove_entity`,
`reorder_constraints`, `set_values_in_layout`, ...) существуют для инструментов; из
прикладного кода изменения лучше делать через `Session` и транзакции.

Преобразование дескриптора в ID для `Model`: `ogcs_core::EntityId::from_u64(h.as_u64())`
(аналогично `ConstraintId`). Обратное — `Id::to_u64()`. ID разных типов/арен несравнимы.

## 7. Решение и результат

```rust
let report = s.solve()?;                              // бюджет по умолчанию (1000 итераций)
let report = s.solve_with(&Budget::interactive())?;   // свой бюджет
```

`SolveReport`:

| Поле | Тип | Назначение |
|---|---|---|
| `status` | `SolveStatus` | `Solved`, `PartiallySolved`, `Underconstrained`, `Overconstrained`, `Conflicting`, `Diverged`, `Timeout`, `Cancelled`, `Invalid` |
| `dof` | `DofReport` | `total`, `remaining`, `per_entity: DetMap<EntityId, i32>`, `per_sketch: DetMap<SketchId, i32>` |
| `max_residual` | `f64` | максимальная невязка |
| `conflicts` | `Vec<ConflictReport>` | `mus: Vec<Vec<ConstraintId>>`, `residual` |
| `explanation` | `Explanation` | `summary` и `items: Vec<ExplanationItem { text, refs, severity: Info/Warning/Error }>` |
| `diagnostics` | `Report` | `summary`, `blocks`, `warnings`, `metrics` (`ogcs_diagnostics::Report`); при отсутствии — `Report::default()` |

Полный `SolveResult` последнего решения: `status`, `x`, `blocks`, `analysis`, `signature`,
`metrics`, `dof`, `conflicts`, `explanation`:
- `last_result(&self) -> Option<&SolveResult>`;
- `into_last_result(self) -> Option<SolveResult>`.

`SolveReport` намеренно не содержит `decomposition` и журнала итераций.

`Session::cancel(&self)` запрашивает отмену текущего решения (виден решателю до следующей
проверки бюджета): результат — `Error::Cancelled` или статус `Cancelled`. После решения в
модели обновлены значения параметров и статусы сущностей.

`EntityStatus`: `WellDefined`, `UnderDefined`, `OverDefined`, `Conflicting`, `Fixed`, `Driven`.

## 8. Запросы

Доступны через `Session` (модуль `queries`) в любой момент; анализ выполняется заново, без
записи в кэши.

| Метод | Результат | Описание |
|---|---|---|
| `dof()` | `DofReport` | общие и оставшиеся степени свободы, по сущностям и эскизам |
| `status(EntityHandle)` | `EntityStatus` | статус сущности |
| `conflicts()` | `Vec<ConflictReport>` | конфликтующие ограничения (минимальные ядра) |
| `redundant()` | `Vec<ConstraintHandle>` | избыточные ограничения |
| `free_motions()` | `Vec<FreeMotion>` | `direction`, `entities`, `kind: Translation/Rotation/Scaling/Flex` |
| `position(PointHandle)` | `Vec2` | позиция точки после решения |
| `value(ConstraintHandle)` | `f64` | значение размера; углы — в радианах |
| `explain()` | `Explanation` | текстовое объяснение состояния модели |
| `suggestions()` | `Vec<Suggestion>` | `AddDimension { entities, kind }`, `RemoveConstraint(ConstraintId)`, `RelaxToDriven(ConstraintId)`, `FixEntity(EntityId)` |

## 9. Журнал, отмена и события

- `undo() -> Result<()>` / `redo() -> Result<()>` — откат и повтор операций журнала.
- `subscribe(Box<dyn Subscriber>)` — подписка на события модели. `Subscriber::on_event(&mut self,
  e: &ModelEvent)`; `ModelEvent`: `EntityAdded(EntityId)`, `Changed(ChangeSet)`,
  `Solved(SolveStatus)`. Подписчики уведомляются в порядке подписки.
- `cancel()` — запрос отмены решения (см. §7).
- `Callbacks` (модуль `callbacks`) — трейт для длительных операций:
  `on_progress(&mut self, Progress { stage: &'static str, done: usize, total: usize })`,
  `on_event(&mut self, &ModelEvent)`, `should_cancel(&self) -> bool`. В `Session` колбэки не
  передаются; это интерфейс для инструментов и привязок, работающих с `Engine`/`Model`.

## 10. Перетаскивание

```rust
use ogcs_core::EntityId;

let target = DragTarget::Point(EntityId::from_u64(point_handle.as_u64()));
let mut drag = s.begin_drag(target)?;
let frame = drag.move_to(Vec2 { x: 12.0, y: 1.0 }, 0.016)?;
let report = drag.finish()?;
```

`DragTarget`:

| Вариант | Описание |
|---|---|
| `Point(EntityId)` | тянется точка |
| `Curve(EntityId, f64)` | точка на кривой (ID кривой, параметр) |
| `Body(BodyId)` | тело |
| `Variable(VarId)` | переменная |

`DragTarget::default()` — `Point(EntityId::default())` (невалидная цель; только для пустых
или тестовых сценариев).

`Session::begin_drag(DragTarget) -> Result<DragHandle<'_>>`.

`DragHandle`:

| Метод | Результат | Описание |
|---|---|---|
| `move_to(cursor: Vec2, dt: f64)` | `Result<DragFrame>` | кадр перетаскивания; `cursor` — внутренние координаты, `dt` — секунды (конечное, ≥ 0); первый кадр готовит состояние |
| `finish(self)` | `Result<SolveReport>` | точная доводка и итоговый отчёт |

`DragFrame { x: Vec<f64>, residual: f64, exact: bool, status: SolveStatus }`.
Кадры считаются в интерактивном бюджете (3 итерации, дедлайн 16 мс) с ослабленными
допусками; `exact` показывает, достигнута ли точная невязка. `finish` выполняет точное
решение. `drag_update` из §5.4 — готовый одношаговый сценарий для последней добавленной точки.

## 11. Механизмы

```rust
let mut mech = s.mechanism()?; // MechanismHandle
mech.add_driver(driver_constraint, MotionLaw::Constant(0.5));
let traj = mech.run(MotionStudy { t0: 0.0, t1: 1.0, steps: 100 })?;
```

- `Session::mechanism(&mut self) -> Result<MechanismHandle<'_>>`.
- `MechanismHandle::add_driver(&mut self, c: ConstraintHandle, law: MotionLaw)`.
- `MechanismHandle::run(&mut self, study: MotionStudy) -> Result<Trajectory>`.

| Тип | Содержимое |
|---|---|
| `MotionLaw` | `Constant(f64)`; `Ramp { from, to, dur }`; `Sinusoidal { amp, freq, phase }`; `Function(ogcs_expr::Program)` (вход программы — время; нужен крейт `ogcs-expr`) |
| `MotionStudy` | `t0: f64`, `t1: f64`, `steps: u32` — интервал (секунды) и число шагов |
| `Trajectory` | `times: Vec<f64>`, `states: Vec<Vec<f64>>`, `events: Vec<MotionEvent>` |

## 12. Расширения: пользовательские фабрики

```rust
pub struct EntityArgs { pub kind: EntityKind, pub params: Vec<f64> }

pub trait EntityFactory {
    fn kind(&self) -> EntityKind;
    fn create(&self, args: &EntityArgs) -> Result<Box<dyn Entity>>;
}
```

- `Session::register_entity(Box<dyn EntityFactory>) -> Result<()>`.
- Для ограничений: `ogcs_constraints::ConstraintFactory` с
  `fn kind(&self) -> ConstraintKind` и
  `fn create(&self, args: &ConstraintArgs) -> Result<Box<dyn Constraint>>`;
  `Session::register_constraint(Box<dyn ConstraintFactory>) -> Result<()>`.

Фабрики хранятся в самой `Session` (`entity_factories`, `constraint_registry`), модель о них
не знает. Повторная регистрация того же вида → `Error::InvalidModel`. Встроенный реестр
ограничений — `ogcs_constraints::Registry::builtin()`.

## 13. Сериализация

Крейт `ogcs-serde`:

- `to_json(&Model, pretty: bool) -> Result<String>` и `from_json(&str) -> Result<Model>`;
- `to_binary(&Model) -> Result<Vec<u8>>` и `from_binary(&[u8]) -> Result<Model>`;
- журнал и версии: `write_journal`, `read_journal`, `migrate`, `schema`, `read_version`,
  `SCHEMA_VERSION`.

Через `Session` (только с feature `serde`):

```rust
let json = s.to_json()?;
let s2 = Session::from_json(&json)?;
```

Без feature `serde`:

```rust
let model = ogcs_serde::from_json(text)?; // или from_binary(&bytes)?
let mut s = Session::from_model(model);   // или s.load_model(model)
```

Форматы: JSON (UTF-8) и бинарный. CLI определяет формат по расширению `.json`/`.ogb`/`.ogcb`;
viewer читает `.json` как JSON, всё остальное — как бинарный формат (см. `docs/VIEWER.md`).

## 14. Ошибки

`ogcs_api::Result<T> = core::result::Result<T, ogcs_core::Error>`. Паник в библиотеке нет.

| Вариант `Error` | Когда |
|---|---|
| `InvalidModel(&'static str)` | некорректные аргументы: NaN/∞, отрицательный размер, неверная арность, неизвестный вид/опция, повторная регистрация фабрики |
| `DanglingRef { entity: EntityId }` | ссылка на несуществующую сущность/ограничение |
| `UnitMismatch` | несовместимые единицы на границе |
| `BudgetExceeded` | исчерпан бюджет итераций/памяти или дедлайн |
| `Cancelled` | отмена через `Session::cancel()` / `Callbacks::should_cancel` |
| `Numerical { block: u32, reason: &'static str }` | отказ численного решателя, особое положение |
| `ExprCycle(Vec<ParamId>)` | цикл в выражениях параметров |

## 15. Привязки и инструменты

- `ogcs-cli`: `solve <file> [--profile Interactive|Precise|Robust] [--threads N] [--out path]
  [--reference path] [--json]`, `analyze <file> [--json]`, `bench <dir> [--repeat N]`,
  `convert <from> <to>`, `help`.
  Профили регистрозависимы, `--threads > 0`, формат входа — по расширению `.json`/`.ogb`/`.ogcb`.
  `solve` печатает краткую сводку (`status`, `DOF`, `max_residual`, `conflicts`) или JSON с `--json`.
  Справка: `--help`/`-h`/`help` или `<команда> --help` (код 0); ошибка аргументов — код 2, ошибка
  выполнения — код 1.
- `ogcs-ffi-c`, `ogcs-py`, `ogcs-wasm` — обёртки над `Session` и дескрипторами; граница
  передаёт `as_u64()`/`from_u64()` и коды `Error`.
- `ogcs-gen` — генератор тестовых моделей (`--kind sketch2d|... --entities N --constraints M
  --seed S --out file`); `ogcs-replay` — воспроизведение дампов;
  `ogcs-viewer` — внеэкранный просмотрщик и отчёт (см. `docs/VIEWER.md`).
- Исполняемый пример API: `cargo run -p ogcs-api --example quickstart`.

## Расширения под адаптацию привязок и инструментов

В рамках реализации варианта B и адаптации верхних крейтов добавлено:

- `ogcs_geometry::EntityKind`: варианты `Point`, `Line`, `Circle`, `Arc`, `BSpline`
  (переименованы из `*2`); потребители обновлены.
- `ogcs_constraints::ConstraintKind`: варианты `Horizontal`, `Vertical`, `Fix`, `Insert`,
  `Revolute`, `Slider`, `Lock`, `Gear`; `Horizontal2`/`Vertical2` возвращают свои виды;
  в трейт `Constraint` добавлен `bind_param(ParamId)` (переопределён в размерных
  ограничениях); `Registry::builtin()` поддерживает `Horizontal`/`Vertical` и 3D-виды
  (`Coincident3`, `Distance3`, `Angle3`, `Parallel3`, `Perpendicular3`, `Concentric3`,
  `Symmetric3`, `Tangent3`). `Distance3`/`Angle3` реализуют `dimension()`,
  `Distance2`/`Parallel2` — `degeneracy()`.
- `ogcs_math::Quat::from_matrix(Mat3)` (алгоритм Шеппарда на `libm::sqrt`).
- `ogcs_model::Model`: транзакции (`begin`/`commit`/`rollback`), события
  (`drain_events`/`push_event`), статусы (`set_statuses`), `add_entity(kind, params)`,
  `add_constraint(kind, entities, values)`, `add_sketch(origin, x, y)`,
  `add_body(Transform3)`, `attach`, `add_mate(kind, bodies, values)`, `bind_param`,
  `entity_kind`, `entity_params`, `entity_status`, `point_position`,
  `constraint_value`, `plane_basis`, `scale_lengths(k)`, `reorder_constraints(&[ConstraintId])`.
  Объектные методы переименованы в `add_entity_obj`/`add_constraint_obj`.
- `ogcs_solver`: `Settings: Default` (профиль `Precise`), `SolveResult::{dof, conflicts,
  explanation}`, `Engine::solve(&mut Model, &Budget)` (снимок → стадии → `commit` →
  статусы → событие `Solved`), `Engine::solve_snapshot(snap, cs, budget)` (прежний
  `solve`), `Engine::cancel`, `Engine::{dof, conflicts, redundant, free_motions, explain,
  suggestions}`. Пустая модель решается в `Solved` с пустым DOF.
- Исправлено ослабление допусков Interactive: `Tolerances::loosened(LOOSE_FACTOR)`
  вместо `for_scale(scale * LOOSE_FACTOR)` (тест `interactive_loosens_tolerances`).
- `ogcs_analysis::DofReport`: `Clone + Debug`; `ogcs_diagnostics::Report: Default`;
  `ogcs_diagnostics::decode_dump(&[u8]) -> Result<FailureDump>`; `FailureDump` хранит
  `model_bin`, `change_set_bin`, `settings_bin`, `log`, `version`, `error`.
- `ogcs_drag`: `DragTarget: Default`; `DragSession::{new, move_to, finish}` — фасад,
  лениво готовящий `DragState` на первом кадре; `DragSession::begin/update/end` сохранены
  для внутренних тестов.
- `ogcs_kinematics::MotionStudy`, `ogcs_drag` используют `Engine::solve_snapshot`.
- `ogcs_serde`: DTO поддерживает `Horizontal`, `Vertical` и 3D-виды ограничений.
- `ogcs_api`: `Session::from_model(Model) -> Session`, `Session::{last_result,
  into_last_result}`, совместимый слой `add_point`/`add_line`/`add_distance`/
  `add_horizontal`/`fix`/`drag_update`, `to_json`/`from_json` (feature `serde`).
- `ogcs_gen`: `add_constraint` принимает `&[f64]`, направления — `EntityKind::Direction3`
  (локальная карта углов), `to_json(&model, false)`.
- `ogcs_viewer`: декомпозиция строится через `ogcs_decompose::structural_decompose`;
  `IterationLog::entries` — поле; журнал итераций и жёсткие кластеры в `SolveReport` и
  `Decomposition` не входят, поэтому таблицы сходимости и кластеров пусты.
- `ogcs_py`: `build.rs` добавляет каталог `LIBPL` интерпретатора в путь линкера, если в
  нём есть `libpython*.so` (сборка на дистрибутивах без `python3-dev`); в тестах —
  `Python::initialize()`.
