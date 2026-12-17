# ARCHITECTURE.md — архитектура OGCS

Open Geometry Constraint Solver. Решатель геометрических ограничений для встраивания в САПР.

## 1. Принципы

Три вида нагрузки: интерактив (< 16 мс на кадр, включая перетаскивание),
большие модели (тысячи сущностей, сотни тел), плохо поставленные задачи
(противоречивые, избыточные, вырожденные, недоопределённые).

1. **Сначала декомпозиция, потом численные методы.** Большую систему целиком
   не решаем. Граф разбивается на минимальные подзадачи; разрешимые «циркулем
   и линейкой» решаются в замкнутой форме, численно — только неприводимые блоки.
2. **Лестница стратегий.** На блок:传播 → аналитика → Ньютон → Dogleg/LM →
   LM с перезапуском → гомотопия → отказ блока с диагностикой. Переход автоматический.
3. **Инкрементальность.** Пересчитывается только затронутое. Кэшируются символьные
   анализы, декомпозиция, планы, разреженные структуры.
4. **Предсказуемость.** Побитово одинаковый результат при любом числе потоков.
   Ветвь решения сохраняется — геометрия не «перескакивает».
5. **Никаких паник.** Типизированные ошибки, `catch_unwind` на FFI, бюджет
   и отмена у каждой операции.
6. **Разделение данных и алгоритмов.** Арены и SoA; алгоритмы через тонкие
   абстракции; горячие циклы без аллокаций.
7. **Расширяемость.** Новые сущности и ограничения — через реестр, ядро не меняется.

## 2. Слои

| Ур. | Назначение | Крейты |
|---|---|---|
| 8 | Внешние интерфейсы | `ogcs-ffi-c`, `ogcs-py`, `ogcs-wasm`, `ogcs-testkit`, `tools/*` |
| 7 | Публичный API (SemVer) | `ogcs-api` |
| 6 | Оркестрация | `ogcs-solver`, `ogcs-drag`, `ogcs-kinematics` |
| 5 | Исполнение | `ogcs-analytic`, `ogcs-numeric`, `ogcs-branch` |
| 4 | Анализ и планирование | `ogcs-graph`, `ogcs-decompose`, `ogcs-analysis`, `ogcs-planner` |
| 3 | Предметная модель | `ogcs-model`, `ogcs-constraints`, `ogcs-expr` |
| 2 | Геометрия | `ogcs-geometry` |
| 1 | Математический фундамент | `ogcs-math`, `ogcs-sparse`, `ogcs-autodiff` |
| 0 | Ядро (`no_std + alloc`) | `ogcs-core` |

Сквозные: `ogcs-diagnostics` (доступен всем уровням), `ogcs-serde` (уровни 3+).

## 3. Граф зависимостей

Стрелка = «зависит от».

```mermaid
flowchart TB
    core["ogcs-core"]
    math["ogcs-math"] --> core
    sparse["ogcs-sparse"] --> math
    autodiff["ogcs-autodiff"] --> sparse
    geometry["ogcs-geometry"] --> math
    expr["ogcs-expr"] --> math
    constraints["ogcs-constraints"] --> geometry
    constraints --> autodiff
    constraints --> expr
    model["ogcs-model"] --> constraints
    graph["ogcs-graph"] --> core
    decompose["ogcs-decompose"] --> graph
    decompose --> model
    analysis["ogcs-analysis"] --> decompose
    analysis --> sparse
    planner["ogcs-planner"] --> analysis
    analytic["ogcs-analytic"] --> constraints
    analytic --> decompose
    numeric["ogcs-numeric"] --> sparse
    numeric --> constraints
    branch["ogcs-branch"] --> geometry
    branch --> analytic
    solver["ogcs-solver"] --> planner
    solver --> analytic
    solver --> numeric
    solver --> branch
    solver --> diag
    drag["ogcs-drag"] --> solver
    kin["ogcs-kinematics"] --> solver
    diag["ogcs-diagnostics"] --> core
    serde["ogcs-serde"] --> model
    api["ogcs-api"] --> solver
    api --> drag
    api --> kin
    api --> serde
    api --> diag
    ffi["ogcs-ffi-c"] --> api
    py["ogcs-py"] --> api
    wasm["ogcs-wasm"] --> api
    tools["tools/*"] --> api
    testkit["ogcs-testkit"] --> api
```

Разрешено: строго вниз **плюс** этот белый список внутриуровневых рёбер.

| Ребро |
|---|
| `sparse → math`, `autodiff → sparse` |
| `constraints → expr`, `model → constraints` |
| `decompose → graph`, `analysis → decompose`, `planner → analysis` |
| `branch → analytic` |
| `drag → solver`, `kinematics → solver` |

Запрещено: любое ребро вверх; любое ребро вне списка и не строго вниз;
**любая зависимость крейта от `ogcs-testkit`, включая dev-dependencies**.

## 4. Карта владельцев типов и ключевые контракты

| Тип | Владелец | Потребители |
|---|---|---|
| `Scalar`, `Id`, `Arena`, `Tolerances`, `Error`, `Budget`, `Clock`, `DetMap`, `BitSet` | `ogcs-core` | все |
| `VarLayout`, `ResidualBlock`, `ResidualModel`, `JacobianBlock` | `ogcs-autodiff` | geometry, constraints, numeric |
| `Entity`, `ParamLayout`, `CurveEval`, `SurfaceEval`, `BBox` | `ogcs-geometry` | constraints, model, branch, analytic |
| `Program`, `ParamTable` | `ogcs-expr` | constraints, model, kinematics |
| `Constraint`, `EvalCtx`, `AnalyticPattern`, `TangentSide`, `Value`, `Bound`, `Inequality`, `Degeneracy` | `ogcs-constraints` | model, decompose, analytic, numeric, planner |
| `Model`, `Snapshot`, `ChangeSet`, `Assembly`, `Journal` | `ogcs-model` | decompose, serde, solver |
| `Bipartite`, `Matching`, `DmDecomposition`, `Btf` | `ogcs-graph` | decompose, analysis |
| `Subsystem`, `Decomposition`, `RigidCluster` | `ogcs-decompose` | analysis, planner, analytic, solver |
| `Analysis`, `DofReport`, `ConflictReport`, `Explanation` | `ogcs-analysis` | planner, solver, api |
| `Method`, `Scope`, `Step`, `Plan`, `BlockInfo` | `ogcs-planner` | solver |
| `BranchSet`, `AnalyticInvocation` | `ogcs-analytic` | branch, solver |
| `Problem`, `Workspace`, `SolveStats`, `Weights`, `RestartPolicy` | `ogcs-numeric` | solver, drag |
| `BranchSignature`, `Flip`, `BranchHint` | `ogcs-branch` | solver, kinematics |
| `Settings`, `SolveResult`, `BlockResult`, `Engine`, `Caches` | `ogcs-solver` | drag, kinematics, api |
| `Metrics`, `IterationLog`, `Report`, `FailureDump` | `ogcs-diagnostics` | solver, api, tools |
| `SolveReport`, `PlaneRef`, handles, `EntityFactory` | `ogcs-api` | привязки |

Правила: `numeric::SolveStats` **без** поля `method` — метод пишет
`solver::BlockResult::method`; `diagnostics::block_span` принимает `&'static str`;
`diagnostics` не знает `Model`/`SolveResult` — только байты и сводки.

Ключевые межкрейтовые трейты (заморожены):

```rust
// ogcs-core
pub trait Scalar: Copy + PartialOrd + Send + Sync {
    fn from_f64(v: f64) -> Self; fn to_f64(self) -> f64;
    fn zero() -> Self; fn one() -> Self;
    fn abs(self) -> Self; fn sqrt(self) -> Self;
    fn sin(self) -> Self; fn cos(self) -> Self; fn atan2(self, x: Self) -> Self;
    fn min(self, o: Self) -> Self; fn max(self, o: Self) -> Self;
    fn is_finite(self) -> bool;
}
pub trait Clock { fn now_micros(&self) -> u64 }

// ogcs-autodiff — тонкие абстракции для нижних уровней
pub struct JacobianBlock { pub row0: usize, pub vars: SmallVec<VarId, 8>,
                          pub values: SmallVec<f64, 32> }
pub trait VarLayout { fn index_of(&self, v: VarId) -> usize;
                      fn entity_range(&self, e: EntityId) -> Range<usize>; }
pub trait ResidualBlock { fn vars(&self) -> &[VarId];
                          fn jacobian(&self, x: &[f64], out: &mut JacobianBlock) -> Result<()>; }
pub trait ResidualModel { fn n_vars(&self) -> usize; fn n_residuals(&self) -> usize;
                          fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()>; }

// ogcs-geometry
pub trait Entity: Send + Sync {
    fn kind(&self) -> EntityKind; fn param_count(&self) -> usize; fn dof(&self) -> usize;
    fn internal_residuals(&self, p: &[f64], r: &mut [f64]) -> usize;
    fn normalize(&self, p: &mut [f64]); fn bbox(&self, p: &[f64]) -> BBox;
    fn as_any(&self) -> &dyn Any;
}

// ogcs-constraints
pub struct EvalCtx<'a> { pub x: &'a [f64], pub layout: &'a ParamLayout,
                        pub tol: &'a Tolerances, pub scale: f64 }
pub trait Constraint: Send + Sync {
    fn kind(&self) -> ConstraintKind; fn arity(&self) -> usize; fn entities(&self) -> &[EntityId];
    fn residual_count(&self) -> usize;
    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()>;
    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()>;
    fn dof_removed(&self) -> usize; fn scale(&self, ctx: &EvalCtx) -> f64;
    fn degeneracy(&self, ctx: &EvalCtx) -> Option<Degeneracy>;
    fn analytic_hint(&self) -> Option<AnalyticPattern>;
    fn is_driven(&self) -> bool { false }
}

// ogcs-numeric
pub trait Problem: ResidualModel {
    fn jacobian(&self, x: &[f64], j: &mut Coo) -> Result<()>;
    fn pattern(&self) -> &Pattern;
    fn bounds(&self) -> Option<&Bounds> { None }
    fn weights(&self) -> Option<&Weights> { None }
}

// ogcs-solver
pub trait Stage { fn name(&self) -> &'static str;
                  fn run(&self, ctx: &mut SolveCtx) -> Result<StageOutcome>; }
```

Реализации: `ParamLayout` → `VarLayout`; `Constraint` → `ResidualBlock`;
`Problem` → `ResidualModel`. Полные контракты — в `docs/modules/ogcs-<крейт>.md`.

## 5. Структура репозитория

```
open-geometry-constraint-solver/
├── Cargo.toml                 # workspace, общие версии, профили
├── rust-toolchain.toml        # фиксированная версия компилятора
├── rustfmt.toml / clippy.toml # стиль, запрет unwrap/expect
├── deny.toml                  # лицензии, уязвимости, дубликаты
├── AGENTS.md ARCHITECTURE.md MATH.md ENGINEERING.md DECISIONS.md
├── README.md CHANGELOG.md LICENSE
├── docs/
│   ├── modules/               # по файлу на крейт: назначение, граф, дерево, контракты
│   ├── adr/ algorithms/ constraints-catalog/ entities-catalog/
│   ├── numerics/ integration-guide/
├── crates/                    # 25 крейтов, см. §6
├── tools/                     # ogcs-cli, ogcs-viewer, ogcs-replay, ogcs-gen
├── tests/                     # integration, regression, metamorphic, determinism
├── corpus/                    # sketches-2d, assemblies-3d, pathological, golden
├── benches/  fuzz/  examples/
├── AGENTS.md ARCHITECTURE.md MATH.md ENGINEERING.md DECISIONS.md
├── README.md CHANGELOG.md
├── LICENSE                       # полный текст лицензии MIT
```

## 6. Крейты

| Крейт | Ур. | Назначение |
|---|---|---|
| `ogcs-core` | 0 | ID с поколениями, арены, допуски, единицы, ошибки, статусы, бюджеты, детерминизм |
| `ogcs-math` | 1 | малые матрицы, преобразования, Lie, плотные разложения, полиномы, точные предикаты, интервалы |
| `ogcs-sparse` | 1 | COO/CSR/CSC, упорядочения, разреженные факторизации, итерационные методы, ранг, кэш символьного анализа |
| `ogcs-autodiff` | 1 | дуальные/hyperdual, лента, сборка якобиана, раскраска CPR, FD-сверка |
| `ogcs-geometry` | 2 | сущности 2D/3D, параметризации и DOF, запросы, нормализация, габариты |
| `ogcs-expr` | 3 | лексер/парсер, размерности, символьное дифференцирование, байткод, топосортировка, таблицы параметров |
| `ogcs-constraints` | 3 | каталог ограничений: невязки, якобианы, DOF, вырождения, реестр |
| `ogcs-model` | 3 | арены и SoA, транзакции, change_set, журнал, CoW-снимки, валидация, события |
| `ogcs-graph` | 4 | двудольный граф, паросочетания, компоненты, SCC, DM, BTF — без геометрии |
| `ogcs-decompose` | 4 | структурная и геометрическая декомпозиция, жёсткие кластеры, шаблоны, кэш |
| `ogcs-analysis` | 4 | DOF, ранг, избыточность, MUS, вырождения, свободные движения, объяснения |
| `ogcs-planner` | 4 | DAG шагов, выбор метода, стоимость, волны, кэш плана, перепланирование |
| `ogcs-analytic` | 5 | замкнутые формы 2D/3D, сопоставление шаблонов, перечисление ветвей |
| `ogcs-numeric` | 5 | Ньютон, GN, LM, Dogleg, minimum-norm, квазиньютон, неравенства, гомотопия |
| `ogcs-branch` | 5 | подпись конфигурации, ориентации, хиральность, близость, детектор переворота |
| `ogcs-solver` | 6 | конвейер 9 стадий, инкрементальность, лестница стратегий, параллелизм, частичный результат |
| `ogcs-drag` | 6 | сессия перетаскивания, редуцированная подсистема, веса, предиктор, бюджет кадра |
| `ogcs-kinematics` | 6 | механизмы, приводы, движение, скорости, особые положения, трассы |
| `ogcs-diagnostics` | скв. | трассировка, метрики, профайлер, дампы, история итераций, отчёт |
| `ogcs-serde` | скв. | JSON/binary, схема, версионирование, миграции, журналы |
| `ogcs-api` | 7 | сессия, построители, дескрипторы, транзакции, запросы, drag, механизмы, расширения |
| `ogcs-ffi-c` | 8 | C ABI, `catch_unwind`, коды ошибок, `ogcs.h` |
| `ogcs-py` | 8 | PyO3, освобождение GIL |
| `ogcs-wasm` | 8 | wasm-bindgen, без `parallel` |
| `ogcs-testkit` | 8 | генераторы proptest, фикстуры, оракул, метаморфика, эталоны |

## 7. Конвейер решения (9 стадий)

```mermaid
flowchart TD
    A["api: Session::solve()"] --> B["model: CoW-снимок"]
    B --> S1["1 Prepare<br/>валидация · NaN · выражения · масштаб · допуски"]
    S1 --> S2{"2 Incremental diff<br/>change_set пуст?"}
    S2 -- "да" --> HIT["результат из кэша"] --> S9
    S2 -- "нет" --> S3["3 Analyze<br/>двудольный граф · паросочетание · DM"]
    S3 --> OV["переопределённая часть → conflict / redundancy"]
    S3 --> UN["недоопределённая часть → minimum-norm"]
    S3 --> S4["4 Decompose<br/>BTF · кластеры · эскизы · тела"]
    OV --> S4
    UN --> S4
    S4 --> S5["5 Plan<br/>метод на блок → DAG → волны"]
    S5 --> S6["6 Execute<br/>лестница стратегий"]
    S6 --> S7{"7 Verify<br/>немасштаб. невязки в допуске?<br/>подпись ветви совпала?"}
    S7 -- "нет" --> FB["эскалация / откат блока"] --> S6
    S7 -- "да" --> S8["8 Commit<br/>атомарная запись"]
    S8 --> S9["9 Report<br/>статусы · DOF · конфликты · метрики"]
    S6 -. "отказ блока" .-> PART["частичный результат: решённое применить,<br/>проблемное изолировать"] --> S9
    S6 -. "сбой" .-> DUMP["дамп → ogcs-replay → регрессионный тест"]
```

## 8. Лестница стратегий на блок

```mermaid
flowchart TD
    B["Subsystem"] --> P["1 Propagate"]
    P -->|всё разрешено| OK["Verify → Commit"]
    P -->|остаток| AN["2 Analytic + выбор ветви"]
    AN -->|нет шаблона / вырождение| NT["3 Newton, тёплый старт"]
    NT -->|стагнация / плохая обусловленность| DG["4 Dogleg / LM"]
    DG -->|застревание| LM2["5 LM + restart + возмущение, RRQR"]
    LM2 -->|большое изменение размера| HM["6 Гомотопия"]
    HM -->|отказ| FAIL["7 Изоляция блока + диагностика"]
    NT -->|успех| OK
    DG -->|успех| OK
    LM2 -->|успех| OK
    HM -->|успех| OK
    FAIL --> PR["PartiallySolved + MUS"]
    OK -.->|бюджет исчерпан| PR
```

## 9. Кэши и инкрементальность

| Кэш | Ключ | Инвалидация |
|---|---|---|
| Декомпозиция | хеш структуры компоненты | добавление/удаление сущностей и ограничений |
| План | хеш структуры блока | смена типа/размера блока |
| Символьная факторизация | `Pattern::hash` | изменение **структуры** якобиана, не значений |
| Паросочетание | инкрементальные augmenting paths | локальные правки графа |
| Топосортировка выражений | граф зависимостей параметров | правка выражения |
| Масштаб модели | bbox | существенное изменение габаритов |

Именно поэтому перетаскивание стоит 1–3 итерации Ньютона: структура неизменна,
меняются только значения → выполняется лишь численная факторизация.

## 10. Параллелизм и детерминизм

Схема «один писатель — много читателей»: решатель на CoW-снимке, UI не блокируется.
Параллелятся независимые компоненты связности, затем блоки одной волны DAG,
для очень больших блоков — сборка якобиана. Слияние результатов строго по ID
блоков. Ассоциативные контейнеры детерминированы, сортировки стабильны, seed фиксирован.
Многопоточность — feature `parallel`; для WASM отключена.

## 11. Feature-флаги

| Флаг | Что включает |
|---|---|
| `parallel` | rayon |
| `simd` | векторизация малых матриц |
| `serde` | сериализация |
| `tracing` | подробная трассировка (в релизе выключена) |
| `kinematics` | модуль механизмов |
| `expr` | выражения и параметры |
| `nurbs` | сплайновая геометрия |
| `debug-checks` | FD-сверка якобианов, интервальная верификация |

## 12. Стабильность

| Проблема | Механизм |
|---|---|
| Разные масштабы | допуски относительно габаритов, масштабирование переменных и невязок |
| Почти-сингулярный якобиан | LM / доверительная область, RRQR вместо LU, регуляризация |
| Перескок ветви | подпись конфигурации, проверка после решения, откат |
| Большие изменения размеров | гомотопия, разбиение на шаги |
| Противоречия | DM + MUS, решение остального |
| Избыточность | обнаружение по рангу, исключение с предупреждением |
| Вырождения | детекторы в ограничениях, устойчивые формы невязок |
| Разрывы углов | `atan2`, нормализация разностей |
| Дрейф нормировки | касательное пространство (Lie), ренормализация |
| Бесконечные итерации | бюджеты, детектор стагнации, отмена |
| Паники и переполнение стека | итеративные алгоритмы, `catch_unwind`, запрет `unwrap` |
| Недетерминизм | детерминированные контейнеры, фиксированный порядок слияния |
| Частичный отказ | независимые блоки применяются, проблемный изолируется |

## 13. Скорость

| Механизм | Эффект |
|---|---|
| Декомпозиция на блоки | вместо N×N — много малых, сложность близка к линейной |
| Аналитические решатели | типовые случаи за микросекунды |
| Инкрементальность и кэши | пересчёт только изменённого |
| Кэш символьной факторизации | при перетаскивании только численная фаза |
| Ручные якобианы + раскраска | минимальная стоимость производных |
| SoA, арены | локальность кэша |
| Буферы `Workspace` | ноль аллокаций в горячем цикле |
| Малые матрицы на стеке + SIMD | быстрые блоки 2–6 |
| Параллельные волны | независимые компоненты и блоки |
| Тёплый старт и предиктор | 1–3 итерации в интерактиве |
| Профиль Interactive | ослабленные допуски при перетаскивании, доводка при отпускании |

## 14. Порядок реализации

```mermaid
flowchart LR
    F["1 Фундамент<br/>core · math · sparse · autodiff · testkit"]
    M["2 2D MVP<br/>geometry/d2 · constraints · model · LM · api"]
    D["3 Декомпозиция<br/>graph · decompose · planner · solver"]
    A["4 Диагностика<br/>analysis · branch"]
    S["5 Скорость<br/>analytic · кэши · parallel · drag"]
    T["6 3D<br/>geometry/d3 · mates · bodies · workplane"]
    E["7 Расширения<br/>expr · inequality · homotopy · nurbs · kinematics"]
    I["8 Интеграция<br/>ffi-c · py · wasm · tools · docs"]
    F --> M --> D --> A --> S --> T --> E --> I
```

Каждый этап даёт работающий решатель; следующий ускоряет или расширяет,
не ломая публичный API.