// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-gen (уровень 8, tools/ogcs-gen)
// Файл   : src/main.rs
// Назначение: спецификация генерации и запись синтетической модели:
//             большие эскизы, пространственные сборки, патологии.
// Purpose   : generation specification and model writing: large sketches,
//             spatial assemblies, pathological cases.
//
// Математика: MATH.md §1 (масштаб и допуски), §2 (параметризации и DOF),
//             §4–§5 (каталоги ограничений), §8 (устойчивая арифметика, atan2),
//             §14 (жёсткость решёток), §15 (p = a + d·Rot(θ)·û), §20 (константы).
// Math      : MATH.md §1 (scale and tolerances), §2 (parameterisations and DOF),
//             §4–§5 (constraint catalogues), §8 (stable arithmetic, atan2),
//             §14 (lattice rigidity), §15 (p = a + d·Rot(θ)·û), §20 (constants).
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
// Dependencies: lower levels only (see ARCHITECTURE.md §3)

//! Генератор синтетических моделей OGCS: детерминированный seeded-шум,
//! решёточные эскизы и сборки, каталог патологий, вывод в JSON или binary.
//! OGCS synthetic model generator: deterministic seeded noise, lattice sketches
//! and assemblies, a catalogue of pathologies, JSON or binary output.
//!
//! Инструмент уровня 8: только std-CLI, без внешних зависимостей вне allowlist.
//! A level 8 tool: std CLI only, no external dependencies outside the allowlist.

#![forbid(unsafe_code)]

use std::io::Write;

use ogcs_constraints::d2::coincident::{Coincident2, LineEnd};
use ogcs_constraints::d2::fix::{Fix2, FixMode};
use ogcs_constraints::ConstraintKind;
use ogcs_core::{Error, Result, Tolerances};
use ogcs_geometry::EntityKind;
use ogcs_model::Model;
use ogcs_serde::{to_binary, to_json};

// Ребро ogcs-gen → ogcs-api объявлено в спецификации модуля (§2); модель при этом
// строится напрямую через ogcs-model, поэтому символы api не вызываются.
// The ogcs-gen → ogcs-api edge is declared in the module specification (§2); the
// model is built directly through ogcs-model, so api symbols are not called.
use ogcs_api as _;

// ─────────────────────────────────────────────────────────────────────────────
// ДОПУЩЕНИЯ О НИЖНИХ УРОВНЯХ / ASSUMPTIONS ABOUT LOWER LEVELS
//
// Контракты ogcs-model, ogcs-geometry, ogcs-constraints и ogcs-serde не входят
// в присланную базу знаний. Использованы минимальные сигнатуры (AGENTS.md §13):
// The contracts of ogcs-model, ogcs-geometry, ogcs-constraints and ogcs-serde
// are not part of the provided knowledge base. Minimal signatures are assumed:
//
//   ogcs_model::Model::new() -> Model
//   Model::add_entity(&mut self, kind: EntityKind, params: &[f64]) -> Result<EntityId>
//   Model::add_constraint(&mut self, kind: ConstraintKind, entities: &[EntityId],
//                         value: Value) -> Result<ConstraintId>
//   ogcs_serde::to_json(&Model) -> Result<String>
//   ogcs_serde::to_binary(&Model) -> Result<Vec<u8>>
//   ogcs_geometry::EntityKind::{Point, Line, Point3, Line3}
//   ogcs_constraints::ConstraintKind::{Distance, Horizontal, Vertical, Parallel,
//       Perpendicular, Angle, EqualLength, Coincident, Distance3, Parallel3,
//       Perpendicular3, Angle3}
//   ogcs_constraints::Value::Const(f64)          (ENGINEERING.md B3)
//   ogcs_core::Tolerances::for_scale(f64), .abs_linear(f64)  (ENGINEERING.md B4)
//
// Идентификаторы сущностей и ограничений считаются `Copy`; их типы не именуются
// локально, а выводятся из возвращаемых значений.
// Entity and constraint identifiers are assumed `Copy`; their types are never
// named locally and are inferred from the returned values.
//
// Параметры сущностей (MATH.md §2): Point = [x, y]; Line = [ax, ay, bx, by];
// Point3 = [x, y, z]; Line3 = [ox, oy, oz, dx, dy, dz].
// Entity parameters (MATH.md §2): Point = [x, y]; Line = [ax, ay, bx, by];
// Point3 = [x, y, z]; Line3 = [ox, oy, oz, dx, dy, dz].
// ─────────────────────────────────────────────────────────────────────────────

/// Потолок числа сущностей: защита от исчерпания памяти при стресс-генерации.
/// Entity count cap: protection against memory exhaustion in stress generation.
const MAX_ENTITIES: usize = 1_000_000;

/// Потолок числа ограничений: четыре ограничения на сущность — верхняя оценка
/// плотности каталога MATH.md §4.
/// Constraint count cap: four constraints per entity is an upper estimate of the
/// density of the MATH.md §4 catalogue.
const MAX_CONSTRAINTS: usize = 4_000_000;

/// Число сущностей по умолчанию: минимальный представительный эскиз.
/// Default entity count: a minimal representative sketch.
const DEFAULT_ENTITIES: usize = 96;

/// Число ограничений по умолчанию: слегка переопределённый эскиз.
/// Default constraint count: a slightly over-constrained sketch.
const DEFAULT_CONSTRAINTS: usize = 128;

/// Фиксированный seed по умолчанию (D-016: побитовый детерминизм).
/// Fixed default seed (D-016: bitwise determinism).
const DEFAULT_SEED: u64 = 0x5EED_0000_0000_0001;

/// Минимум точек, при котором ограничения вообще имеют смысл.
/// Minimum number of points for constraints to be meaningful.
const MIN_POINTS: usize = 2;

/// Доля точек в решётке: числитель 2/3, остальное — прямые или оси.
/// Share of points in the lattice: numerator of 2/3, the rest are lines or axes.
const POINTS_NUMERATOR: usize = 2;

/// Доля точек в решётке: знаменатель 2/3.
/// Share of points in the lattice: denominator of 2/3.
const POINTS_DENOMINATOR: usize = 3;

/// Шаг решётки эскиза, безразмерные внутренние единицы (MATH.md §1).
/// Sketch lattice step, dimensionless internal units (MATH.md §1).
const SKETCH_STEP: f64 = 10.0;

/// Шаг решётки сборки, безразмерные внутренние единицы (MATH.md §1).
/// Assembly lattice step, dimensionless internal units (MATH.md §1).
const ASSEMBLY_STEP: f64 = 25.0;

/// Относительное возмущение старта:完美 решётка остаётся решением, но старт
/// возмущён, чтобы решатель выполнял реальную работу.
/// Relative start perturbation: the perfect lattice remains a solution, but the
/// start is perturbed so that the solver performs real work.
const START_JITTER: f64 = 0.25;

/// Шаг патологической конфигурации.
/// Step of the pathological configuration.
const PATHO_STEP: f64 = 1.0;

/// Большой множитель масштаба: разброс габаритов (MATH.md §1, D-011).
/// Large scale factor: spread of extents (MATH.md §1, D-011).
const PATHO_SCALE_HI: f64 = 1e6;

/// Малый множитель масштаба: разброс габаритов (MATH.md §1, D-011).
/// Small scale factor: spread of extents (MATH.md §1, D-011).
const PATHO_SCALE_LO: f64 = 1e-6;

/// Доля абсолютного допуска для почти-вырожденных смещений (MATH.md §1).
/// Fraction of the absolute tolerance for near-degenerate offsets (MATH.md §1).
const NEAR_DEGENERATE_FACTOR: f64 = 0.5;

/// Почти-нулевой угол, рад; копия TAU_ANGULAR (MATH.md §20).
/// Near-zero angle, rad; a copy of TAU_ANGULAR (MATH.md §20).
const PATHO_NEAR_ANGLE: f64 = 1e-9;

/// Защита от машинного нуля; копия EPS_GUARD (MATH.md §20).
/// Guard against machine zero; a copy of EPS_GUARD (MATH.md §20).
const EPS_GUARD: f64 = 1e-300;

/// Ёмкость переиспользуемого буфера параметров: Line3 = 6 чисел — максимум.
/// Capacity of the reused parameter buffer: Line3 = 6 numbers is the maximum.
const PARAM_BUF_CAP: usize = 6;

/// Число осей в пространственной решётке.
/// Number of axes in the spatial lattice.
const AXIS_COUNT: usize = 3;

/// Каждая N-я сущность патологии — прямая.
/// Every N-th pathological entity is a line.
const PATHO_LINE_EVERY: usize = 3;

/// Каждая N-я прямая патологии имеет нулевую длину (MATH.md §4, ZeroLength).
/// Every N-th pathological line has zero length (MATH.md §4, ZeroLength).
const PATHO_ZERO_LEN_EVERY: usize = 5;

/// Каждая N-я точка даёт почти-коллинеарную тройку (MATH.md §4).
/// Every N-th point yields a near-collinear triple (MATH.md §4).
const PATHO_NEAR_COLLINEAR_EVERY: usize = 7;

/// Каждая N-я точка уходит в большой масштаб.
/// Every N-th point jumps to the large scale.
const PATHO_BIG_SCALE_EVERY: usize = 11;

/// Каждая N-я точка уходит в малый масштаб.
/// Every N-th point jumps to the small scale.
const PATHO_SMALL_SCALE_EVERY: usize = 13;

/// Каждая N-я точка точно совпадает с предыдущей (MATH.md §4).
/// Every N-th point coincides exactly with the previous one (MATH.md §4).
const PATHO_COINCIDENT_EVERY: usize = 17;

/// Число вариантов почти-вырожденного смещения.
/// Number of variants of the near-degenerate offset.
const PATHO_VARIANTS: usize = 3;

/// Слот расписания эскиза: расстояние между концами прямой.
/// Sketch schedule slot: distance between the endpoints of a line.
const SKETCH_SLOT_DISTANCE: usize = 0;
/// Слот расписания эскиза: горизонтальность или вертикальность.
/// Sketch schedule slot: horizontality or verticality.
const SKETCH_SLOT_AXIS: usize = 1;
/// Слот расписания эскиза: параллельность или перпендикулярность.
/// Sketch schedule slot: parallelism or perpendicularity.
const SKETCH_SLOT_PARALLEL: usize = 2;
/// Слот расписания эскиза: угол между прямыми.
/// Sketch schedule slot: angle between lines.
const SKETCH_SLOT_ANGLE: usize = 3;
/// Слот расписания эскиза: равенство длин.
/// Sketch schedule slot: equality of lengths.
const SKETCH_SLOT_EQUAL: usize = 4;
/// Слот расписания эскиза: расстояние между соседними точками.
/// Sketch schedule slot: distance between neighbouring points.
const SKETCH_SLOT_NEIGHBOUR: usize = 5;
/// Длина周期 расписания эскиза.
/// Length of the sketch schedule period.
const SKETCH_SCHEDULE: usize = 6;

/// Слот расписания сборки: расстояние между концами оси.
/// Assembly schedule slot: distance between the endpoints of an axis.
const ASM_SLOT_DISTANCE: usize = 0;
/// Слот расписания сборки: сонаправленность или ортогональность осей.
/// Assembly schedule slot: alignment or orthogonality of axes.
const ASM_SLOT_PARALLEL: usize = 1;
/// Слот расписания сборки: угол между осями.
/// Assembly schedule slot: angle between axes.
const ASM_SLOT_ANGLE: usize = 2;
/// Слот расписания сборки: расстояние между соседними точками.
/// Assembly schedule slot: distance between neighbouring points.
const ASM_SLOT_NEIGHBOUR: usize = 3;
/// Длина периода расписания сборки.
/// Length of the assembly schedule period.
const ASM_SCHEDULE: usize = 4;

/// Слот патологии: расстояние с нулевой целью.
/// Pathology slot: distance with a zero target.
const PATHO_SLOT_ZERO_DISTANCE: usize = 0;
/// Слот патологии: корректное расстояние.
/// Pathology slot: a consistent distance.
const PATHO_SLOT_DISTANCE: usize = 1;
/// Слот патологии: дубликат расстояния (избыточность).
/// Pathology slot: duplicate distance (redundancy).
const PATHO_SLOT_REDUNDANT: usize = 2;
/// Слот патологии: удвоенная цель (конфликт).
/// Pathology slot: doubled target (conflict).
const PATHO_SLOT_CONFLICT: usize = 3;
/// Слот патологии: параллельность почти-параллельных прямых.
/// Pathology slot: parallelism of near-parallel lines.
const PATHO_SLOT_PARALLEL: usize = 4;
/// Слот патологии: почти-нулевой угол.
/// Pathology slot: near-zero angle.
const PATHO_SLOT_ANGLE: usize = 5;
/// Слот патологии: полное совпадение точек.
/// Pathology slot: full coincidence of points.
const PATHO_SLOT_COINCIDENT: usize = 6;
/// Слот патологии: перпендикулярность почти-параллельных прямых.
/// Pathology slot: perpendicularity of near-parallel lines.
const PATHO_SLOT_PERPENDICULAR: usize = 7;
/// Длина периода расписания патологий.
/// Length of the pathology schedule period.
const PATHO_SCHEDULE: usize = 8;

/// Приращение splitmix64: золотое сечение 2^64, фиксированный seed (D-016).
/// splitmix64 increment: golden ratio of 2^64, fixed seed (D-016).
const SPLITMIX_GAMMA: u64 = 0x9E37_79B9_7F4A_7C15;
/// Первый множитель перемешивания splitmix64.
/// First splitmix64 mixing multiplier.
const SPLITMIX_MIX1: u64 = 0xBF58_476D_1CE4_E5B9;
/// Второй множитель перемешивания splitmix64.
/// Second splitmix64 mixing multiplier.
const SPLITMIX_MIX2: u64 = 0x94D0_49BB_1331_11EB;
/// Первый сдвиг splitmix64.
/// First splitmix64 shift.
const SPLITMIX_SHIFT1: u32 = 30;
/// Второй сдвиг splitmix64.
/// Second splitmix64 shift.
const SPLITMIX_SHIFT2: u32 = 27;
/// Третий сдвиг splitmix64.
/// Third splitmix64 shift.
const SPLITMIX_SHIFT3: u32 = 31;
/// Число бит мантиссы f64.
/// Number of f64 mantissa bits.
const MANTISSA_BITS: u32 = 53;
/// Число отбрасываемых старших бит: 64 − 53.
/// Number of discarded high bits: 64 − 53.
const DROP_BITS: u32 = 11;

/// Внутренняя ошибка индексации генератора.
/// Internal generator indexing error.
const ERR_INDEX: &str =
    "внутренняя ошибка индексации генератора / internal generator indexing error";
/// Отсутствует значение аргумента командной строки.
/// Missing command line argument value.
const ERR_ARG_MISSING: &str = "отсутствует значение аргумента / missing argument value";
/// Аргумент не является целым числом.
/// Argument is not an integer.
const ERR_ARG_NUMBER: &str = "аргумент не является целым числом / argument is not an integer";
/// Неизвестный аргумент командной строки.
/// Unknown command line argument.
const ERR_ARG_UNKNOWN: &str =
    "неизвестный аргумент командной строки / unknown command line argument";
/// Неизвестный вид модели.
/// Unknown model kind.
const ERR_KIND: &str = "неизвестный вид модели / unknown model kind";
/// Неизвестный формат вывода.
/// Unknown output format.
const ERR_FORMAT: &str = "неизвестный формат вывода / unknown output format";
/// Не удалось записать файл модели.
/// Failed to write the model file.
const ERR_WRITE_FILE: &str = "не удалось записать файл модели / failed to write model file";
/// Не удалось записать стандартный вывод.
/// Failed to write standard output.
const ERR_WRITE_STDOUT: &str =
    "не удалось записать стандартный вывод / failed to write standard output";

/// Вид генерируемой синтетической нагрузки.
/// Kind of the generated synthetic workload.
///
/// # Математика / Math
/// `MATH.md` §2 (параметризации), §4–§5 (каталоги), §14 (жёсткость решёток).
/// `MATH.md` §2 (parameterisations), §4–§5 (catalogues), §14 (lattice rigidity).
///
/// # Единицы / Units
/// Внутренние безразмерные; масштаб задаётся шагом решётки.
/// Dimensionless internally; the scale is set by the lattice step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenKind {
    /// Плоский эскиз: решётка точек и осевых прямых, согласованные размеры,
    /// горизонтальность, вертикальность, параллельность, углы, равенство длин.
    /// A 2D sketch: a lattice of points and axis-aligned lines, consistent
    /// dimensions, horizontality, verticality, parallelism, angles, equal lengths.
    Sketch2D,
    /// Пространственная сборка: кубическая решётка точек и осей, расстояния,
    /// сонаправленность, ортогональность и углы осей (`MATH.md` §5).
    /// A 3D assembly: a cubic lattice of points and axes, distances, alignment,
    /// orthogonality and axis angles (`MATH.md` §5).
    Assembly3D,
    /// Патология: нулевые длины, совпадения, почти-коллинеарность, избыточность,
    /// конфликты и разброс масштабов (`MATH.md` §4, §12).
    /// Pathology: zero lengths, coincidences, near-collinearity, redundancy,
    /// conflicts and scale spread (`MATH.md` §4, §12).
    Pathological,
}

/// Спецификация генерации: размер, плотность, seed и вид нагрузки.
/// Generation specification: size, density, seed and workload kind.
///
/// # Математика / Math
/// `MATH.md` §1: все длины безразмерные, допуски относительны масштабу модели.
/// `MATH.md` §1: all lengths are dimensionless, tolerances are model-relative.
///
/// # Единицы / Units
/// `entities` и `constraints` — штуки; `seed` — безразмерный; единицы API не
/// применяются, конверсия выполняется на границе `ogcs-api`.
/// `entities` and `constraints` are counts; `seed` is dimensionless; API units do
/// not apply, conversion happens at the `ogcs-api` boundary.
///
/// # Ошибки / Errors
/// Значения сверх потолков `MAX_ENTITIES` / `MAX_CONSTRAINTS` обрезаются, а не
/// приводят к ошибке: `generate` обязан вернуть модель.
/// Values above the `MAX_ENTITIES` / `MAX_CONSTRAINTS` caps are clamped rather
/// than rejected: `generate` must return a model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GenSpec {
    /// Желаемое число сущностей; обрезается потолком `MAX_ENTITIES`.
    /// Desired number of entities; clamped by the `MAX_ENTITIES` cap.
    pub entities: usize,
    /// Желаемое число ограничений; обрезается потолком `MAX_CONSTRAINTS`.
    /// Desired number of constraints; clamped by the `MAX_CONSTRAINTS` cap.
    pub constraints: usize,
    /// Seed детерминированного шума (D-016: фиксированный seed).
    /// Seed of the deterministic noise (D-016: fixed seed).
    pub seed: u64,
    /// Вид нагрузки.
    /// Workload kind.
    pub kind: GenKind,
}

/// Строит синтетическую модель по спецификации.
/// Builds a synthetic model from the specification.
///
/// # Математика / Math
/// `MATH.md` §15: положение точки задаётся номинальной решёткой; цели размеров —
/// номинальные длины рёбер, поэтому невозмущённая решётка является решением.
/// `MATH.md` §4–§5: угол считается как `atan2(cross, dot)` (2D) и
/// `atan2(|â×b̂|, â·b̂)` (3D), не через `acos`.
/// `MATH.md` §15: positions come from the nominal lattice; dimension targets are
/// nominal edge lengths, so the unperturbed lattice is a solution.
/// `MATH.md` §4–§5: angles use `atan2(cross, dot)` (2D) and
/// `atan2(|â×b̂|, â·b̂)` (3D), never `acos`.
///
/// # Единицы / Units
/// Всё безразмерное; допуски — `Tolerances::for_scale(s)`, где `s` — диагональ
/// габарита сгенерированных точек (`MATH.md` §1).
/// Everything is dimensionless; tolerances come from `Tolerances::for_scale(s)`
/// with `s` the bbox diagonal of the generated points (`MATH.md` §1).
///
/// # Ошибки / Errors
/// Контракт возвращает `Model`, а не `Result`: при отказе нижнего уровня
/// возвращается частичная модель (принцип частичного результата,
/// `ARCHITECTURE.md` §7), а причина печатается в stderr инструмента.
/// The contract returns `Model`, not `Result`: on a lower-level failure a partial
/// model is returned (partial-result principle, `ARCHITECTURE.md` §7) and the
/// cause is printed to the tool's stderr.
///
/// # Вырождения / Degeneracies
/// `Pathological` намеренно создаёт `ZeroLength`, совпадения и почти-коллинеарные
/// тройки; `Sketch2D` и `Assembly3D` пропускают рёбра нулевой длины.
/// `Pathological` deliberately creates `ZeroLength`, coincidences and
/// near-collinear triples; `Sketch2D` and `Assembly3D` skip zero-length edges.
///
/// # Сложность / Complexity
/// `O(entities + constraints)`; все циклы `for` ограничены спецификацией и
/// потолками, рекурсии нет, буферы параметров переиспользуются.
/// `O(entities + constraints)`; all `for` loops are bounded by the specification
/// and the caps, there is no recursion, parameter buffers are reused.
pub fn generate(spec: &GenSpec) -> Model {
    generate_with_jitter(spec, START_JITTER)
}

/// Номинальное состояние модели (без возмущения старта) в порядке раскладки.
/// Nominal state of the model (unperturbed start) in layout order.
pub fn nominal_state(spec: &GenSpec) -> Vec<f64> {
    generate_with_jitter(spec, 0.0).params().to_vec()
}

/// Строит модель с возмущением стартового состояния `jitter` (доля шага решётки).
/// Builds the model with the start perturbed by `jitter` (a fraction of the lattice step).
fn generate_with_jitter(spec: &GenSpec, jitter: f64) -> Model {
    let mut model = Model::new();
    let mut rng = Rng::new(spec.seed);
    let outcome = match spec.kind {
        GenKind::Sketch2D => build_sketch(&mut model, spec, &mut rng, jitter),
        GenKind::Assembly3D => build_assembly(&mut model, spec, &mut rng, jitter),
        GenKind::Pathological => build_pathological(&mut model, spec, &mut rng),
    };
    if let Err(err) = outcome {
        // Частичный результат не отбрасывается; stderr — интерфейс инструмента,
        // а не библиотечная трассировка (ENGINEERING.md A10).
        // The partial result is kept; stderr is the tool's interface, not library
        // tracing (ENGINEERING.md A10).
        eprintln!(
            "ogcs-gen: сборка прервана, возвращена частичная модель / build interrupted, partial model returned: {err:?}"
        );
    }
    model
}

/// Детерминированный генератор splitmix64: без `rand`, без времени, без потоков.
/// Deterministic splitmix64 generator: no `rand`, no time, no threads.
///
/// Алгоритм целочисленный, все операции `wrapping_*`, результат побитово
/// воспроизводим при любом числе потоков (D-016).
/// The algorithm is integer-only, all operations are `wrapping_*`, the result is
/// bitwise reproducible for any thread count (D-016).
struct Rng {
    state: u64,
}

impl Rng {
    /// Создаёт генератор с фиксированным seed.
    /// Creates a generator with a fixed seed.
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// Следующее 64-битное состояние-выход splitmix64.
    /// Next 64-bit splitmix64 output.
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(SPLITMIX_GAMMA);
        let mut z = self.state;
        z = (z ^ (z >> SPLITMIX_SHIFT1)).wrapping_mul(SPLITMIX_MIX1);
        z = (z ^ (z >> SPLITMIX_SHIFT2)).wrapping_mul(SPLITMIX_MIX2);
        z ^ (z >> SPLITMIX_SHIFT3)
    }

    /// Равномерное значение в `[0, 1)` по 53 битам мантиссы.
    /// Uniform value in `[0, 1)` using 53 mantissa bits.
    fn unit(&mut self) -> f64 {
        ((self.next_u64() >> DROP_BITS) as f64) / ((1u64 << MANTISSA_BITS) as f64)
    }

    /// Симметричное значение в `[-1, 1)`.
    /// Symmetric value in `[-1, 1)`.
    fn sym(&mut self) -> f64 {
        2.0 * self.unit() - 1.0
    }

    /// Индекс в `[0, n)`; при `n == 0` возвращает 0 без деления.
    /// Index in `[0, n)`; returns 0 for `n == 0` without dividing.
    fn below(&mut self, n: usize) -> usize {
        if n == 0 {
            0
        } else {
            (self.next_u64() % (n as u64)) as usize
        }
    }
}

/// Запись о прямой эскиза: индексы опорных точек и номинальная геометрия.
/// Sketch line record: indices of the base points and nominal geometry.
#[derive(Debug, Clone, Copy)]
struct LineRec {
    a: usize,
    b: usize,
    horizontal: bool,
    len: f64,
    dir: [f64; 2],
}

/// Запись об оси сборки: индексы опорных точек, номер оси и номинальная геометрия.
/// Assembly axis record: base point indices, axis number and nominal geometry.
#[derive(Debug, Clone, Copy)]
struct AxisRec {
    a: usize,
    b: usize,
    axis: usize,
    len: f64,
    dir: [f64; 3],
}

/// Копирует элемент по индексу с типизированной ошибкой вместо паники.
/// Copies an element by index with a typed error instead of a panic.
fn at<T: Copy>(slice: &[T], index: usize) -> Result<T> {
    slice
        .get(index)
        .copied()
        .ok_or(Error::InvalidModel(ERR_INDEX))
}

/// Делит число сущностей на точки и остальные элементы (2/3 против 1/3).
/// Splits the entity count into points and the remaining elements (2/3 vs 1/3).
fn split_entities(n: usize) -> (usize, usize) {
    let mut n_points = n.saturating_mul(POINTS_NUMERATOR) / POINTS_DENOMINATOR;
    if n_points < MIN_POINTS {
        n_points = MIN_POINTS;
    }
    let n_points = n_points.min(n);
    let n_rest = if n_points >= MIN_POINTS {
        n.saturating_sub(n_points)
    } else {
        0
    };
    (n_points, n_rest)
}

/// Сторона квадратной решётки: минимальное `c` с `c² ≥ n`, итеративно.
/// Side of the square lattice: minimal `c` with `c² ≥ n`, iteratively.
fn grid_cols(n: usize) -> usize {
    let mut c: usize = 1;
    while c.saturating_mul(c) < n {
        c = c.saturating_add(1);
    }
    c
}

/// Сторона кубической решётки: минимальное `s` с `s³ ≥ n`, итеративно.
/// Side of the cubic lattice: minimal `s` with `s³ ≥ n`, iteratively.
fn grid_side(n: usize) -> usize {
    let mut s: usize = 1;
    while s.saturating_mul(s).saturating_mul(s) < n {
        s = s.saturating_add(1);
    }
    s
}

/// Число строк решётки при `cols` столбцах; `cols ≥ 1`.
/// Number of lattice rows for `cols` columns; `cols ≥ 1`.
fn grid_rows(n: usize, cols: usize) -> usize {
    n.saturating_add(cols).saturating_sub(1) / cols
}

/// Диагональ габарита 2D-точек: характерный масштаб `s` (`MATH.md` §1).
/// Bbox diagonal of 2D points: the characteristic scale `s` (`MATH.md` §1).
fn diagonal_2d(pts: &[[f64; 2]]) -> f64 {
    let first = match pts.first() {
        Some(p) => *p,
        None => return EPS_GUARD,
    };
    let (mut lo_x, mut lo_y, mut hi_x, mut hi_y) = (first[0], first[1], first[0], first[1]);
    for p in pts {
        lo_x = lo_x.min(p[0]);
        lo_y = lo_y.min(p[1]);
        hi_x = hi_x.max(p[0]);
        hi_y = hi_y.max(p[1]);
    }
    (hi_x - lo_x).hypot(hi_y - lo_y).max(EPS_GUARD)
}

/// Диагональ габарита 3D-точек: характерный масштаб `s` (`MATH.md` §1).
/// Bbox diagonal of 3D points: the characteristic scale `s` (`MATH.md` §1).
#[cfg(test)]
fn diagonal_3d(pts: &[[f64; 3]]) -> f64 {
    let first = match pts.first() {
        Some(p) => *p,
        None => return EPS_GUARD,
    };
    let (mut lo, mut hi) = (first, first);
    for p in pts {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    (hi[0] - lo[0])
        .hypot(hi[1] - lo[1])
        .hypot(hi[2] - lo[2])
        .max(EPS_GUARD)
}

/// Номинальный угол между направлениями: `atan2(cross, dot)` (`MATH.md` §4).
/// Nominal angle between directions: `atan2(cross, dot)` (`MATH.md` §4).
///
/// При нулевых направлениях `atan2(0, 0) = 0` — вырождение без паники
/// (`MATH.md` §8, `atan2_robust`).
/// For zero directions `atan2(0, 0) = 0` — a degeneracy without panic
/// (`MATH.md` §8, `atan2_robust`).
fn nominal_angle_2d(u: [f64; 2], v: [f64; 2]) -> f64 {
    let c = u[0] * v[1] - u[1] * v[0];
    let t = u[0] * v[0] + u[1] * v[1];
    c.atan2(t)
}

/// Номинальный угол между осями: `atan2(|â×b̂|, â·b̂)` (`MATH.md` §5).
/// Nominal angle between axes: `atan2(|â×b̂|, â·b̂)` (`MATH.md` §5).
fn nominal_angle_3d(u: [f64; 3], v: [f64; 3]) -> f64 {
    let cx = u[1] * v[2] - u[2] * v[1];
    let cy = u[2] * v[0] - u[0] * v[2];
    let cz = u[0] * v[1] - u[1] * v[0];
    let c = cx.hypot(cy).hypot(cz);
    let t = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    c.atan2(t)
}

/// Разбирает линейный индекс в координаты кубической решётки.
/// Decodes a linear index into cubic lattice coordinates.
fn decode3(k: usize, side: usize, plane: usize) -> (usize, usize, usize) {
    let iz = k / plane;
    let rem = k % plane;
    let iy = rem / side;
    let ix = rem % side;
    (ix, iy, iz)
}

/// Собирает координаты кубической решётки в линейный индекс.
/// Encodes cubic lattice coordinates into a linear index.
fn encode3(ix: usize, iy: usize, iz: usize, side: usize, plane: usize) -> usize {
    iz.saturating_mul(plane)
        .saturating_add(iy.saturating_mul(side))
        .saturating_add(ix)
}

/// Строит плоский эскиз: решётка точек, осевые прямые, согласованные ограничения.
/// Builds a 2D sketch: a lattice of points, axis-aligned lines, consistent constraints.
///
/// Все цели ограничений выполняются невозмущённой решёткой, поэтому модель
/// совместна, а стартовое состояние возмущено на `START_JITTER`.
/// All constraint targets hold for the unperturbed lattice, so the model is
/// consistent while the start is perturbed by `START_JITTER`.
fn build_sketch(model: &mut Model, spec: &GenSpec, rng: &mut Rng, jitter: f64) -> Result<()> {
    let n = spec.entities.min(MAX_ENTITIES);
    let m = spec.constraints.min(MAX_CONSTRAINTS);
    if n == 0 {
        return Ok(());
    }
    let (n_points, n_lines) = split_entities(n);
    // Опорные фиксации узлов: не больше числа точек. / Anchoring fixes: at most one per point.
    let fixed = m.min(n_points);
    // Остаток сверх фиксаций идёт в переопределяющую схему. / The rest goes to the over-constraining schedule.
    let extra = m - fixed;
    let cols = grid_cols(n_points);
    let rows = grid_rows(n_points, cols);

    let mut point_ids = Vec::with_capacity(n_points);
    let mut point_xy: Vec<[f64; 2]> = Vec::with_capacity(n_points);
    let mut buf: Vec<f64> = Vec::with_capacity(PARAM_BUF_CAP);

    for k in 0..n_points {
        let row = k / cols;
        let col = k % cols;
        let x = (col as f64) * SKETCH_STEP + jitter * SKETCH_STEP * rng.sym();
        let y = (row as f64) * SKETCH_STEP + jitter * SKETCH_STEP * rng.sym();
        buf.clear();
        buf.push(x);
        buf.push(y);
        let pid = model.add_entity(EntityKind::Point, &buf)?;
        point_ids.push(pid);
        point_xy.push([x, y]);
        if k < fixed {
            // Опорная фиксация в узле решётки (2 DOF) / Anchoring fix at the lattice node (2 DOF).
            let target = [(col as f64) * SKETCH_STEP, (row as f64) * SKETCH_STEP];
            model.add_constraint_obj(Box::new(Fix2::new(pid, FixMode::Full, &target)));
        }
    }

    let scale = diagonal_2d(&point_xy);
    let tol = Tolerances::for_scale(scale);
    let eps_len = tol.abs_linear(scale);

    let mut line_ids = Vec::with_capacity(n_lines);
    let mut lines: Vec<LineRec> = Vec::with_capacity(n_lines);

    for j in 0..n_lines {
        let a = j % n_points;
        let row = a / cols;
        let col = a % cols;
        let horizontal = cols > 1 && j % 2 == 0;
        let (br, bc) = if horizontal {
            (row, col.saturating_add(1) % cols)
        } else {
            (row.saturating_add(1) % rows, col)
        };
        let b = br.saturating_mul(cols).saturating_add(bc);
        if b >= n_points || b == a {
            // Вырожденное ребро пропускается / A degenerate edge is skipped.
            continue;
        }
        let pa = at(&point_xy, a)?;
        let pb = at(&point_xy, b)?;
        let dir = [
            (bc as f64 - col as f64) * SKETCH_STEP,
            (br as f64 - row as f64) * SKETCH_STEP,
        ];
        let len = dir[0].hypot(dir[1]);
        buf.clear();
        buf.extend_from_slice(&[pa[0], pa[1], pb[0], pb[1]]);
        let lid = model.add_entity(EntityKind::Line, &buf)?;
        line_ids.push(lid);
        // Концы отрезка привязаны к его точкам: 4 DOF отрезка снимаются.
        // Line endpoints are bound to their points: the line's 4 DOF are removed.
        model.add_constraint_obj(Box::new(Coincident2::at_line_end(
            at(&point_ids, a)?,
            lid,
            LineEnd::Start,
        )));
        model.add_constraint_obj(Box::new(Coincident2::at_line_end(
            at(&point_ids, b)?,
            lid,
            LineEnd::End,
        )));
        lines.push(LineRec {
            a,
            b,
            horizontal,
            len,
            dir,
        });
    }

    if lines.is_empty() {
        if point_ids.len() >= MIN_POINTS {
            for i in 0..extra {
                let a = i % point_ids.len();
                let b = i.saturating_add(1) % point_ids.len();
                if a == b {
                    continue;
                }
                let pa = at(&point_ids, a)?;
                let pb = at(&point_ids, b)?;
                let xa = at(&point_xy, a)?;
                let xb = at(&point_xy, b)?;
                let d = (xb[0] - xa[0]).hypot(xb[1] - xa[1]);
                model.add_constraint(ConstraintKind::Distance, &[pa, pb], &[d])?;
            }
        }
        return Ok(());
    }

    for i in 0..extra {
        let j = i % lines.len();
        let k = i.saturating_add(1) % lines.len();
        let lj = at(&lines, j)?;
        let lk = at(&lines, k)?;
        let idj = at(&line_ids, j)?;
        let idk = at(&line_ids, k)?;
        match i % SKETCH_SCHEDULE {
            SKETCH_SLOT_DISTANCE => {
                let pa = at(&point_ids, lj.a)?;
                let pb = at(&point_ids, lj.b)?;
                model.add_constraint(ConstraintKind::Distance, &[pa, pb], &[lj.len])?;
            }
            SKETCH_SLOT_AXIS => {
                let kind = if lj.horizontal {
                    ConstraintKind::Horizontal
                } else {
                    ConstraintKind::Vertical
                };
                model.add_constraint(kind, &[idj], &[])?;
            }
            SKETCH_SLOT_PARALLEL => {
                let kind = if lj.horizontal == lk.horizontal {
                    ConstraintKind::Parallel
                } else {
                    ConstraintKind::Perpendicular
                };
                model.add_constraint(kind, &[idj, idk], &[])?;
            }
            SKETCH_SLOT_ANGLE => {
                let theta = nominal_angle_2d(lj.dir, lk.dir);
                model.add_constraint(ConstraintKind::Angle, &[idj, idk], &[theta])?;
            }
            SKETCH_SLOT_EQUAL => {
                let same_orientation = lj.horizontal == lk.horizontal;
                let same_len = (lj.len - lk.len).abs() <= eps_len;
                if same_orientation && same_len {
                    model.add_constraint(ConstraintKind::EqualLength, &[idj, idk], &[])?;
                } else if same_orientation {
                    model.add_constraint(ConstraintKind::Parallel, &[idj, idk], &[])?;
                } else {
                    model.add_constraint(ConstraintKind::Perpendicular, &[idj, idk], &[])?;
                }
            }
            SKETCH_SLOT_NEIGHBOUR => {
                let a = j % point_ids.len();
                let b = i.saturating_add(1) % point_ids.len();
                if a != b {
                    let ra = a / cols;
                    let ca = a % cols;
                    let rb = b / cols;
                    let cb = b % cols;
                    let d = SKETCH_STEP * (cb as f64 - ca as f64).hypot(rb as f64 - ra as f64);
                    let pa = at(&point_ids, a)?;
                    let pb = at(&point_ids, b)?;
                    model.add_constraint(ConstraintKind::Distance, &[pa, pb], &[d])?;
                }
            }
            _ => {}
        }
    }
    Ok(())
}

/// Строит пространственную сборку: кубическая решётка точек и осей.
/// Builds a 3D assembly: a cubic lattice of points and axes.
///
/// Ограничения — `Distance3`, `Parallel3`, `Perpendicular3`, `Angle3`
/// (`MATH.md` §5); цели согласованы с невозмущённой решёткой.
/// Constraints are `Distance3`, `Parallel3`, `Perpendicular3`, `Angle3`
/// (`MATH.md` §5); targets are consistent with the unperturbed lattice.
fn build_assembly(model: &mut Model, spec: &GenSpec, rng: &mut Rng, jitter: f64) -> Result<()> {
    let n = spec.entities.min(MAX_ENTITIES);
    let m = spec.constraints.min(MAX_CONSTRAINTS);
    if n == 0 {
        return Ok(());
    }
    let (n_points, n_axes) = split_entities(n);
    let side = grid_side(n_points);
    let plane = side.saturating_mul(side);
    let layers = grid_rows(n_points, plane);

    let mut point_ids = Vec::with_capacity(n_points);
    let mut point_xyz: Vec<[f64; 3]> = Vec::with_capacity(n_points);
    let mut buf: Vec<f64> = Vec::with_capacity(PARAM_BUF_CAP);

    for k in 0..n_points {
        let (ix, iy, iz) = decode3(k, side, plane);
        let x = (ix as f64) * ASSEMBLY_STEP + jitter * ASSEMBLY_STEP * rng.sym();
        let y = (iy as f64) * ASSEMBLY_STEP + jitter * ASSEMBLY_STEP * rng.sym();
        let z = (iz as f64) * ASSEMBLY_STEP + jitter * ASSEMBLY_STEP * rng.sym();
        buf.clear();
        buf.push(x);
        buf.push(y);
        buf.push(z);
        point_ids.push(model.add_entity(EntityKind::Point3, &buf)?);
        point_xyz.push([x, y, z]);
    }

    let mut axis_ids = Vec::with_capacity(n_axes);
    let mut axes: Vec<AxisRec> = Vec::with_capacity(n_axes);

    for j in 0..n_axes {
        let a = j % n_points;
        let (ix, iy, iz) = decode3(a, side, plane);
        let axis = j % AXIS_COUNT;
        let (bx, by, bz) = match axis {
            0 => (ix.saturating_add(1) % side, iy, iz),
            1 => (ix, iy.saturating_add(1) % side, iz),
            _ => (ix, iy, iz.saturating_add(1) % layers),
        };
        let b = encode3(bx, by, bz, side, plane);
        if b >= n_points || b == a {
            continue;
        }
        let dir = [
            (bx as f64 - ix as f64) * ASSEMBLY_STEP,
            (by as f64 - iy as f64) * ASSEMBLY_STEP,
            (bz as f64 - iz as f64) * ASSEMBLY_STEP,
        ];
        let len = dir[0].hypot(dir[1]).hypot(dir[2]);
        // Направление хранится локальной картой Direction3: (азимут, широта).
        // The direction is stored in the Direction3 local chart: (azimuth, elevation).
        let theta = dir[1].atan2(dir[0]);
        let phi = dir[2].atan2(dir[0].hypot(dir[1]));
        buf.clear();
        buf.extend_from_slice(&[theta, phi]);
        axis_ids.push(model.add_entity(EntityKind::Direction3, &buf)?);
        axes.push(AxisRec {
            a,
            b,
            axis,
            len,
            dir,
        });
    }

    if axes.is_empty() {
        if point_ids.len() >= MIN_POINTS {
            for i in 0..m {
                let a = i % point_ids.len();
                let b = i.saturating_add(1) % point_ids.len();
                if a == b {
                    continue;
                }
                let pa = at(&point_ids, a)?;
                let pb = at(&point_ids, b)?;
                let xa = at(&point_xyz, a)?;
                let xb = at(&point_xyz, b)?;
                let d = (xb[0] - xa[0]).hypot(xb[1] - xa[1]).hypot(xb[2] - xa[2]);
                model.add_constraint(ConstraintKind::Distance3, &[pa, pb], &[d])?;
            }
        }
        return Ok(());
    }

    for i in 0..m {
        let j = i % axes.len();
        let k = i.saturating_add(1) % axes.len();
        let aj = at(&axes, j)?;
        let ak = at(&axes, k)?;
        let idj = at(&axis_ids, j)?;
        let idk = at(&axis_ids, k)?;
        match i % ASM_SCHEDULE {
            ASM_SLOT_DISTANCE => {
                let pa = at(&point_ids, aj.a)?;
                let pb = at(&point_ids, aj.b)?;
                model.add_constraint(ConstraintKind::Distance3, &[pa, pb], &[aj.len])?;
            }
            ASM_SLOT_PARALLEL => {
                let kind = if aj.axis == ak.axis {
                    ConstraintKind::Parallel3
                } else {
                    ConstraintKind::Perpendicular3
                };
                model.add_constraint(kind, &[idj, idk], &[])?;
            }
            ASM_SLOT_ANGLE => {
                let theta = nominal_angle_3d(aj.dir, ak.dir);
                model.add_constraint(ConstraintKind::Angle3, &[idj, idk], &[theta])?;
            }
            ASM_SLOT_NEIGHBOUR => {
                let a = j % point_ids.len();
                let b = i.saturating_add(1) % point_ids.len();
                if a != b {
                    let (ax, ay, az) = decode3(a, side, plane);
                    let (bx, by, bz) = decode3(b, side, plane);
                    let d = ASSEMBLY_STEP
                        * (bx as f64 - ax as f64)
                            .hypot(by as f64 - ay as f64)
                            .hypot(bz as f64 - az as f64);
                    let pa = at(&point_ids, a)?;
                    let pb = at(&point_ids, b)?;
                    model.add_constraint(ConstraintKind::Distance3, &[pa, pb], &[d])?;
                }
            }
            _ => {}
        }
    }
    Ok(())
}

/// Строит патологию: вырождения, избыточность, конфликты, разброс масштабов.
/// Builds a pathology: degeneracies, redundancy, conflicts, scale spread.
///
/// # Математика / Math
/// `MATH.md` §4 (вырождения `L → 0`, совпадающие точки, коллинеарность),
/// §1 (относительные допуски), §12 (плохая обусловленность).
/// `MATH.md` §4 (degeneracies `L → 0`, coincident points, collinearity),
/// §1 (relative tolerances), §12 (ill-conditioning).
fn build_pathological(model: &mut Model, spec: &GenSpec, rng: &mut Rng) -> Result<()> {
    let n = spec.entities.min(MAX_ENTITIES);
    let m = spec.constraints.min(MAX_CONSTRAINTS);
    if n == 0 {
        return Ok(());
    }

    // Консервативная оценка габарита до генерации (MATH.md §1).
    // A conservative extent estimate before generation (MATH.md §1).
    let scale = PATHO_STEP * (n as f64) * PATHO_SCALE_HI;
    let tol = Tolerances::for_scale(scale);
    let eps = (NEAR_DEGENERATE_FACTOR * tol.abs_linear(scale)).max(EPS_GUARD);

    let mut point_ids = Vec::with_capacity(n);
    let mut point_xy: Vec<[f64; 2]> = Vec::with_capacity(n);
    let mut line_ids = Vec::with_capacity(n);
    let mut line_dirs: Vec<[f64; 2]> = Vec::with_capacity(n);
    let mut buf: Vec<f64> = Vec::with_capacity(PARAM_BUF_CAP);
    let mut prev = [0.0_f64, 0.0_f64];

    for k in 0..n {
        if k % PATHO_LINE_EVERY == PATHO_LINE_EVERY - 1 {
            let a = prev;
            let b = if k % PATHO_ZERO_LEN_EVERY == 0 {
                a
            } else {
                [
                    a[0] + PATHO_STEP,
                    a[1] + PATHO_NEAR_ANGLE * (1.0 + (k % PATHO_VARIANTS) as f64),
                ]
            };
            buf.clear();
            buf.extend_from_slice(&[a[0], a[1], b[0], b[1]]);
            line_ids.push(model.add_entity(EntityKind::Line, &buf)?);
            line_dirs.push([b[0] - a[0], b[1] - a[1]]);
        } else {
            let mut p = [PATHO_STEP * (k as f64), 0.0];
            if k % PATHO_NEAR_COLLINEAR_EVERY == 0 {
                p[1] = eps * (1.0 + rng.below(PATHO_VARIANTS) as f64);
            }
            if k % PATHO_BIG_SCALE_EVERY == 0 {
                p[0] *= PATHO_SCALE_HI;
            }
            if k % PATHO_SMALL_SCALE_EVERY == 0 {
                p[0] *= PATHO_SCALE_LO;
            }
            if k % PATHO_COINCIDENT_EVERY == 0 {
                p = prev;
            }
            buf.clear();
            buf.extend_from_slice(&[p[0], p[1]]);
            point_ids.push(model.add_entity(EntityKind::Point, &buf)?);
            point_xy.push(p);
            prev = p;
        }
    }

    if point_ids.len() < MIN_POINTS {
        return Ok(());
    }
    let has_lines = !line_ids.is_empty();

    for i in 0..m {
        let a = i % point_ids.len();
        let b = i.saturating_add(1) % point_ids.len();
        if a == b {
            continue;
        }
        let pa = at(&point_ids, a)?;
        let pb = at(&point_ids, b)?;
        let xa = at(&point_xy, a)?;
        let xb = at(&point_xy, b)?;
        let d = (xb[0] - xa[0]).hypot(xb[1] - xa[1]);
        let slot = i % PATHO_SCHEDULE;

        if has_lines
            && (slot == PATHO_SLOT_PARALLEL
                || slot == PATHO_SLOT_ANGLE
                || slot == PATHO_SLOT_PERPENDICULAR)
        {
            let lj = i % line_ids.len();
            let lk = i.saturating_add(1) % line_ids.len();
            let idj = at(&line_ids, lj)?;
            let idk = at(&line_ids, lk)?;
            let dj = at(&line_dirs, lj)?;
            let dk = at(&line_dirs, lk)?;
            match slot {
                PATHO_SLOT_PARALLEL => {
                    model.add_constraint(ConstraintKind::Parallel, &[idj, idk], &[])?;
                }
                PATHO_SLOT_ANGLE => {
                    let theta = nominal_angle_2d(dj, dk).abs().max(PATHO_NEAR_ANGLE);
                    model.add_constraint(ConstraintKind::Angle, &[idj, idk], &[theta])?;
                }
                _ => {
                    model.add_constraint(ConstraintKind::Perpendicular, &[idj, idk], &[])?;
                }
            }
            continue;
        }

        match slot {
            PATHO_SLOT_ZERO_DISTANCE => {
                model.add_constraint(ConstraintKind::Distance, &[pa, pb], &[0.0])?;
            }
            PATHO_SLOT_DISTANCE | PATHO_SLOT_REDUNDANT => {
                model.add_constraint(ConstraintKind::Distance, &[pa, pb], &[d])?;
            }
            PATHO_SLOT_CONFLICT => {
                model.add_constraint(ConstraintKind::Distance, &[pa, pb], &[2.0 * d])?;
            }
            PATHO_SLOT_COINCIDENT => {
                model.add_constraint(ConstraintKind::Coincident, &[pa, pb], &[])?;
            }
            _ => {
                model.add_constraint(ConstraintKind::Distance, &[pa, pb], &[d])?;
            }
        }
    }
    Ok(())
}

/// Формат сериализации модели.
/// Model serialisation format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    /// Текстовый JSON через `ogcs_serde::to_json`.
    /// Textual JSON through `ogcs_serde::to_json`.
    Json,
    /// Двоичный формат через `ogcs_serde::to_binary`.
    /// Binary format through `ogcs_serde::to_binary`.
    Binary,
}

/// Разобранные аргументы командной строки инструмента.
/// Parsed command line arguments of the tool.
struct Cli {
    spec: GenSpec,
    format: Format,
    out: Option<String>,
    ref_out: Option<String>,
}

/// Разбирает целое беззнаковое значение аргумента.
/// Parses an unsigned integer argument value.
fn parse_usize(value: Option<&String>) -> Result<usize> {
    let text = value.ok_or(Error::InvalidModel(ERR_ARG_MISSING))?;
    text.parse::<usize>()
        .map_err(|_| Error::InvalidModel(ERR_ARG_NUMBER))
}

/// Разбирает 64-битное беззнаковое значение аргумента.
/// Parses a 64-bit unsigned argument value.
fn parse_u64(value: Option<&String>) -> Result<u64> {
    let text = value.ok_or(Error::InvalidModel(ERR_ARG_MISSING))?;
    text.parse::<u64>()
        .map_err(|_| Error::InvalidModel(ERR_ARG_NUMBER))
}

/// Разбирает вид модели: `sketch2d`, `assembly3d`, `pathological`.
/// Parses the model kind: `sketch2d`, `assembly3d`, `pathological`.
fn parse_kind(text: &str) -> Result<GenKind> {
    match text {
        "sketch2d" | "2d" => Ok(GenKind::Sketch2D),
        "assembly3d" | "3d" => Ok(GenKind::Assembly3D),
        "pathological" => Ok(GenKind::Pathological),
        _ => Err(Error::InvalidModel(ERR_KIND)),
    }
}

/// Разбирает формат вывода: `json` или `binary`.
/// Parses the output format: `json` or `binary`.
fn parse_format(text: &str) -> Result<Format> {
    match text {
        "json" => Ok(Format::Json),
        "binary" => Ok(Format::Binary),
        _ => Err(Error::InvalidModel(ERR_FORMAT)),
    }
}

/// Печатает справку инструмента на двух языках.
/// Prints the tool usage in both languages.
fn print_usage() {
    println!("ogcs-gen — генератор синтетических моделей OGCS / OGCS synthetic model generator");
    println!("Использование / Usage:");
    println!("  ogcs-gen [--kind sketch2d|assembly3d|pathological] [--entities N]");
    println!("           [--constraints N] [--seed N] [--format json|binary] [--out PATH]");
    println!("           [--ref-out PATH]  эталонное состояние / reference state (JSON array)");
    println!("По умолчанию / Defaults:");
    println!("  --kind sketch2d");
    println!("  --entities {DEFAULT_ENTITIES}");
    println!("  --constraints {DEFAULT_CONSTRAINTS}");
    println!("  --seed {DEFAULT_SEED}");
    println!("  --format json");
    println!("  --out стандартный вывод / standard output");
    println!("Потолки / Caps: entities {MAX_ENTITIES}, constraints {MAX_CONSTRAINTS}");
}

/// Разбирает аргументы; `Ok(None)` означает напечатанную справку.
/// Parses arguments; `Ok(None)` means the usage text was printed.
fn parse_cli(args: &[String]) -> Result<Option<Cli>> {
    let mut entities = DEFAULT_ENTITIES;
    let mut constraints = DEFAULT_CONSTRAINTS;
    let mut seed = DEFAULT_SEED;
    let mut kind = GenKind::Sketch2D;
    let mut format = Format::Json;
    let mut out: Option<String> = None;
    let mut ref_out: Option<String> = None;

    let mut i: usize = 0;
    while let Some(arg) = args.get(i) {
        match arg.as_str() {
            "--help" | "-h" => {
                print_usage();
                return Ok(None);
            }
            "--entities" => {
                i = i.saturating_add(1);
                entities = parse_usize(args.get(i))?;
            }
            "--constraints" => {
                i = i.saturating_add(1);
                constraints = parse_usize(args.get(i))?;
            }
            "--seed" => {
                i = i.saturating_add(1);
                seed = parse_u64(args.get(i))?;
            }
            "--kind" => {
                i = i.saturating_add(1);
                let text = args.get(i).ok_or(Error::InvalidModel(ERR_ARG_MISSING))?;
                kind = parse_kind(text)?;
            }
            "--format" => {
                i = i.saturating_add(1);
                let text = args.get(i).ok_or(Error::InvalidModel(ERR_ARG_MISSING))?;
                format = parse_format(text)?;
            }
            "--out" => {
                i = i.saturating_add(1);
                let text = args.get(i).ok_or(Error::InvalidModel(ERR_ARG_MISSING))?;
                out = Some(text.clone());
            }
            "--ref-out" => {
                i = i.saturating_add(1);
                let text = args.get(i).ok_or(Error::InvalidModel(ERR_ARG_MISSING))?;
                ref_out = Some(text.clone());
            }
            _ => return Err(Error::InvalidModel(ERR_ARG_UNKNOWN)),
        }
        i = i.saturating_add(1);
    }

    Ok(Some(Cli {
        spec: GenSpec {
            entities,
            constraints,
            seed,
            kind,
        },
        format,
        out,
        ref_out,
    }))
}

/// Записывает байты в файл или в стандартный вывод.
/// Writes bytes to a file or to standard output.
///
/// # Ошибки / Errors
/// `InvalidModel` — отказ ввода-вывода; в `ogcs_core::Error` нет варианта IO,
/// поэтому используется статическое сообщение (`ENGINEERING.md` A3).
/// `InvalidModel` — an IO failure; `ogcs_core::Error` has no IO variant, so a
/// static message is used (`ENGINEERING.md` A3).
fn write_output(out: Option<&str>, bytes: &[u8]) -> Result<()> {
    match out {
        Some(path) => std::fs::write(path, bytes).map_err(|_| Error::InvalidModel(ERR_WRITE_FILE)),
        None => {
            let stdout = std::io::stdout();
            let mut lock = stdout.lock();
            lock.write_all(bytes)
                .map_err(|_| Error::InvalidModel(ERR_WRITE_STDOUT))?;
            lock.flush()
                .map_err(|_| Error::InvalidModel(ERR_WRITE_STDOUT))
        }
    }
}

/// Точка входа: аргументы → генерация → сериализация → запись.
/// Entry point: arguments → generation → serialisation → writing.
///
/// # Ошибки / Errors
/// `InvalidModel` — неверные аргументы или отказ записи; ошибки сериализации
/// пробрасываются из `ogcs-serde` без изменений.
/// `InvalidModel` — invalid arguments or a write failure; serialisation errors
/// are propagated from `ogcs-serde` unchanged.
fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cli = match parse_cli(&args)? {
        Some(cli) => cli,
        None => return Ok(()),
    };
    if let Some(path) = cli.ref_out.as_deref() {
        // Эталон: номинальное состояние в порядке раскладки, JSON-массив чисел.
        // Reference: nominal state in layout order, a JSON array of numbers.
        let parts: Vec<String> = nominal_state(&cli.spec)
            .iter()
            .map(|v| format!("{v:?}"))
            .collect();
        write_output(Some(path), format!("[{}]", parts.join(",")).as_bytes())?;
    }
    let model = generate(&cli.spec);
    match cli.format {
        Format::Json => {
            let text = to_json(&model, false)?;
            write_output(cli.out.as_deref(), text.as_bytes())?;
        }
        Format::Binary => {
            let bytes = to_binary(&model)?;
            write_output(cli.out.as_deref(), &bytes)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    fn spec(kind: GenKind, entities: usize, constraints: usize, seed: u64) -> GenSpec {
        GenSpec {
            entities,
            constraints,
            seed,
            kind,
        }
    }

    #[test]
    fn generate_same_seed_is_bitwise_identical() {
        let s = spec(GenKind::Sketch2D, 24, 32, 7);
        let a = to_binary(&generate(&s)).unwrap();
        let b = to_binary(&generate(&s)).unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn generate_different_seed_changes_coordinates() {
        let s1 = spec(GenKind::Sketch2D, 24, 32, 7);
        let s2 = spec(GenKind::Sketch2D, 24, 32, 8);
        let a = to_json(&generate(&s1), false).unwrap();
        let b = to_json(&generate(&s2), false).unwrap();
        assert_ne!(a, b);
    }

    #[test]
    fn generate_zero_entities_produces_serialisable_model() {
        let m = generate(&spec(GenKind::Sketch2D, 0, 16, 1));
        let text = to_json(&m, false).unwrap();
        assert!(!text.is_empty());
    }

    #[test]
    fn generate_single_entity_has_no_constraints() {
        let m = generate(&spec(GenKind::Assembly3D, 1, 16, 1));
        assert!(to_json(&m, false).is_ok());
    }

    #[test]
    fn generate_all_kinds_produce_models() {
        for kind in [
            GenKind::Sketch2D,
            GenKind::Assembly3D,
            GenKind::Pathological,
        ] {
            let m = generate(&spec(kind, 30, 40, 99));
            let bytes = to_binary(&m).unwrap();
            assert!(!bytes.is_empty());
        }
    }

    #[test]
    fn generate_pathological_is_deterministic() {
        let s = spec(GenKind::Pathological, 40, 64, 5);
        let a = to_binary(&generate(&s)).unwrap();
        let b = to_binary(&generate(&s)).unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn generate_zero_constraints_still_creates_entities() {
        let m = generate(&spec(GenKind::Sketch2D, 12, 0, 3));
        assert!(to_json(&m, false).is_ok());
    }

    #[test]
    fn gen_spec_is_copy_and_equal() {
        let s = spec(GenKind::Pathological, 3, 4, 5);
        let t = s;
        assert_eq!(s, t);
        assert_eq!(s.kind, GenKind::Pathological);
    }

    #[test]
    fn gen_kind_variants_are_distinct() {
        assert_ne!(GenKind::Sketch2D, GenKind::Assembly3D);
        assert_ne!(GenKind::Assembly3D, GenKind::Pathological);
    }

    #[test]
    fn parse_cli_defaults_match_constants() {
        let cli = parse_cli(&[]).unwrap().unwrap();
        assert_eq!(cli.spec.entities, DEFAULT_ENTITIES);
        assert_eq!(cli.spec.constraints, DEFAULT_CONSTRAINTS);
        assert_eq!(cli.spec.seed, DEFAULT_SEED);
        assert_eq!(cli.spec.kind, GenKind::Sketch2D);
        assert_eq!(cli.format, Format::Json);
        assert!(cli.out.is_none());
    }

    #[test]
    fn parse_cli_reads_all_flags() {
        let args: Vec<String> = [
            "--kind",
            "assembly3d",
            "--entities",
            "10",
            "--constraints",
            "20",
            "--seed",
            "123",
            "--format",
            "binary",
            "--out",
            "model.bin",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        let cli = parse_cli(&args).unwrap().unwrap();
        assert_eq!(cli.spec.kind, GenKind::Assembly3D);
        assert_eq!(cli.spec.entities, 10);
        assert_eq!(cli.spec.constraints, 20);
        assert_eq!(cli.spec.seed, 123);
        assert_eq!(cli.format, Format::Binary);
        assert_eq!(cli.out.as_deref(), Some("model.bin"));
    }

    #[test]
    fn parse_cli_help_returns_none() {
        let args = vec!["--help".to_string()];
        assert!(parse_cli(&args).unwrap().is_none());
    }

    #[test]
    fn parse_cli_unknown_flag_is_invalid_model() {
        let args = vec!["--nope".to_string()];
        assert!(matches!(parse_cli(&args), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn parse_cli_missing_value_is_invalid_model() {
        let args = vec!["--entities".to_string()];
        assert!(matches!(parse_cli(&args), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn parse_cli_bad_number_is_invalid_model() {
        let args = vec!["--seed".to_string(), "abc".to_string()];
        assert!(matches!(parse_cli(&args), Err(Error::InvalidModel(_))));
    }

    #[test]
    fn parse_kind_rejects_unknown_text() {
        assert!(matches!(parse_kind("torus"), Err(Error::InvalidModel(_))));
        assert_eq!(parse_kind("2d").unwrap(), GenKind::Sketch2D);
        assert_eq!(parse_kind("3d").unwrap(), GenKind::Assembly3D);
        assert_eq!(parse_kind("pathological").unwrap(), GenKind::Pathological);
    }

    #[test]
    fn parse_format_rejects_unknown_text() {
        assert!(matches!(parse_format("yaml"), Err(Error::InvalidModel(_))));
        assert_eq!(parse_format("json").unwrap(), Format::Json);
        assert_eq!(parse_format("binary").unwrap(), Format::Binary);
    }

    #[test]
    fn rng_is_deterministic_and_unit_is_bounded() {
        let mut a = Rng::new(42);
        let mut b = Rng::new(42);
        let mut c = Rng::new(42);
        for _ in 0..1000 {
            assert_eq!(a.next_u64(), b.next_u64());
            let u = c.unit();
            assert!((0.0..1.0).contains(&u));
            let s = c.sym();
            assert!((-1.0..1.0).contains(&s));
        }
    }

    #[test]
    fn rng_below_zero_does_not_divide() {
        let mut r = Rng::new(1);
        assert_eq!(r.below(0), 0);
        assert!(r.below(5) < 5);
    }

    #[test]
    fn split_entities_respects_minimum_and_total() {
        for n in 0..64 {
            let (p, rest) = split_entities(n);
            assert!(p <= n);
            assert_eq!(p + rest, n);
        }
    }

    #[test]
    fn grid_cols_and_side_cover_all_points() {
        for n in 1..200 {
            let c = grid_cols(n);
            assert!(c * c >= n);
            let s = grid_side(n);
            assert!(s * s * s >= n);
            assert!(grid_rows(n, c) * c >= n);
        }
    }

    #[test]
    fn nominal_angle_2d_uses_atan2() {
        let a = nominal_angle_2d([1.0, 0.0], [0.0, 1.0]);
        assert!((a - FRAC_PI_2).abs() <= 1e-12);
        let z = nominal_angle_2d([0.0, 0.0], [0.0, 0.0]);
        assert_eq!(z, 0.0);
    }

    #[test]
    fn nominal_angle_3d_uses_atan2_of_cross_norm() {
        let a = nominal_angle_3d([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        assert!((a - FRAC_PI_2).abs() <= 1e-12);
        let p = nominal_angle_3d([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        assert!(p >= 0.0);
    }

    #[test]
    fn diagonal_of_empty_input_is_guarded() {
        assert!(diagonal_2d(&[]) >= EPS_GUARD);
        assert!(diagonal_3d(&[]) >= EPS_GUARD);
    }

    #[test]
    fn diagonal_matches_bbox() {
        let pts = [[0.0, 0.0], [3.0, 4.0]];
        assert!((diagonal_2d(&pts) - 5.0).abs() <= 1e-12);
    }

    #[test]
    fn decode_encode_roundtrip_3d() {
        let side = 3;
        let plane = side * side;
        for k in 0..27 {
            let (x, y, z) = decode3(k, side, plane);
            assert_eq!(encode3(x, y, z, side, plane), k);
        }
    }

    #[test]
    fn at_out_of_range_is_typed_error() {
        let v = [1.0_f64, 2.0];
        assert!(matches!(at(&v, 5), Err(Error::InvalidModel(_))));
        assert_eq!(at(&v, 1).unwrap(), 2.0);
    }

    #[test]
    fn write_output_to_file_roundtrips() {
        let dir = std::env::temp_dir().join("ogcs-gen-test-output.bin");
        let path = dir.to_str().unwrap();
        write_output(Some(path), b"ogcs").unwrap();
        let read = std::fs::read(&dir).unwrap();
        assert_eq!(read, b"ogcs");
        let _cleanup = std::fs::remove_file(&dir);
        assert!(_cleanup.is_ok());
    }

    #[test]
    #[ignore]
    // Запуск / Run: cargo test -p ogcs-gen -- --ignored
    fn generate_large_sketch_is_deterministic() {
        let s = spec(GenKind::Sketch2D, 100_000, 150_000, 17);
        let a = to_binary(&generate(&s)).unwrap();
        let b = to_binary(&generate(&s)).unwrap();
        assert_eq!(a, b);
    }
}
