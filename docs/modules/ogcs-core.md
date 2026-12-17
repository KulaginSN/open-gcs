# ogcs-core — ядро

Уровень 0. Совместим с `no_std` + `alloc`.

## 1. Назначение

Общий словарь всего проекта: типизированные идентификаторы, арены, допуски, единицы,
ошибки, статусы, бюджеты, детерминированные контейнеры. Решает задачу единого
«языка» для всех крейтов: любой модуль говорит об одних и тех же ID, допускаx и ошибках.

Ключевое решение: все допуски задаются относительно характерного размера модели
(вычисляется по габаритам) — главный источник стабильности и в микрометрах, и в километрах.

## 2. Граф зависимостей

**Крейт независим**: зависимостей от других крейтов проекта нет.
Внешние зависимости: `alloc`, `thiserror` (`error.rs`), `smallvec` (`small.rs`).
Пунктир — «используется из».

```mermaid
flowchart TB
    core["ogcs-core<br/>no_std + alloc"]
    core -.-> thiserror["thiserror"]
    core -.-> smallvec["smallvec"]

    math["ogcs-math"] -.-> core
    gs-graph["ogcs-graph"] -.-> core
    diag["ogcs-diagnostics"] -.-> core
    etc["…все остальные крейты (транзитивно)"] -.-> core
```

## 3. Структура

```
ogcs-core/src/
├── lib.rs
├── scalar.rs          # трейт Scalar: f64, дуальные числа, интервалы
├── id.rs              # EntityId, ConstraintId, VarId, ParamId, BodyId с поколениями
├── arena.rs           # slot-map арены
├── tolerance.rs       # Tolerances, привязка к масштабу модели
├── units.rs           # единицы длины/угла
├── error.rs           # иерархия ошибок, коды для FFI
├── status.rs          # SolveStatus, EntityStatus
├── budget.rs          # бюджеты и CancellationToken
├── determinism.rs     # детерминированные контейнеры, стабильная сортировка
├── bitset.rs          # компактные множества
├── small.rs           # inline-хранилища
└── config.rs          # глобальные флаги
```

## 4. Контракты файлов

```rust
// ── scalar.rs — обобщение над f64 / дуальными / интервалами ────────────────
pub trait Scalar: Copy + PartialOrd + Send + Sync {
    fn from_f64(v: f64) -> Self;
    fn to_f64(self) -> f64;
    fn zero() -> Self; fn one() -> Self;
    fn abs(self) -> Self; fn sqrt(self) -> Self;
    fn sin(self) -> Self; fn cos(self) -> Self; fn atan2(self, x: Self) -> Self;
    fn min(self, o: Self) -> Self; fn max(self, o: Self) -> Self;
    fn is_finite(self) -> bool;
}
impl Scalar for f64 { /* ... */ }

// ── id.rs — типизированные ID с поколением ────────────────────────────────
pub struct EntityTag; pub struct ConstraintTag; pub struct VarTag;
pub struct ParamTag;  pub struct BodyTag;

pub struct Id<T> { idx: u32, gen: u32, _t: PhantomData<T> }
impl<T> Id<T> { pub fn index(self) -> usize; pub fn generation(self) -> u32; }
pub type EntityId     = Id<EntityTag>;
pub type ConstraintId = Id<ConstraintTag>;
pub type VarId        = Id<VarTag>;
pub type ParamId      = Id<ParamTag>;
pub type BodyId       = Id<BodyTag>;

// ── arena.rs — slot-map: O(1) вставка/удаление, стабильные ID ─────────────
pub struct Arena<T> { slots: Vec<Slot<T>>, free: Vec<u32>, len: u32 }
impl<T> Arena<T> {
    pub fn insert(&mut self, value: T) -> Id<T>;
    pub fn remove(&mut self, id: Id<T>) -> Option<T>;
    pub fn get(&self, id: Id<T>) -> Option<&T>;
    pub fn get_mut(&mut self, id: Id<T>) -> Option<&mut T>;
    pub fn contains(&self, id: Id<T>) -> bool;      // проверка поколения
    pub fn iter(&self) -> impl Iterator<Item = (Id<T>, &T)>;
    pub fn len(&self) -> usize;
}

// ── tolerance.rs — допуски относительно характерного размера ─────────────
pub struct Tolerances {
    pub linear: f64, pub angular: f64, pub relative: f64,
    pub residual: f64, pub rank: f64,
}
impl Tolerances {
    pub fn for_scale(scale: f64) -> Self;
    pub fn abs_linear(&self, scale: f64) -> f64;
    pub fn abs_residual(&self, scale: f64) -> f64;
    pub fn loosened(&self, k: f64) -> Self;         // профиль Interactive
}

// ── units.rs — единицы; внутри всё безразмерное ───────────────────────────
pub enum LengthUnit { Mm, Cm, M, Inch, Foot }
pub enum AngleUnit { Rad, Deg }
pub struct Length(f64); pub struct Angle(f64);
impl Length { pub fn to_internal(self, u: LengthUnit) -> f64;
              pub fn from_internal(v: f64, u: LengthUnit) -> Self; }

// ── error.rs — типизированные ошибки + коды для FFI ───────────────────────
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("invalid model: {0}")]            InvalidModel(&'static str),
    #[error("dangling ref {entity:?}")]       DanglingRef { entity: EntityId },
    #[error("unit mismatch")]                 UnitMismatch,
    #[error("budget exceeded")]               BudgetExceeded,
    #[error("cancelled")]                     Cancelled,
    #[error("numerical failure in block {block}: {reason}")]
    Numerical { block: u32, reason: &'static str },
    #[error("expression cycle: {0:?}")]       ExprCycle(Vec<ParamId>),
}
pub type Result<T> = core::result::Result<T, Error>;
#[repr(i32)] pub enum ErrorCode { Ok = 0, InvalidModel = 1, Numerical = 2, Timeout = 3, Panic = 99 }
impl Error { pub fn code(&self) -> ErrorCode; }

// ── status.rs ─────────────────────────────────────────────────────────────
pub enum SolveStatus { Solved, PartiallySolved, Underconstrained, Overconstrained,
                       Conflicting, Diverged, Timeout, Cancelled, Invalid }
pub enum EntityStatus { WellDefined, UnderDefined, OverDefined, Conflicting, Fixed, Driven }

// ── budget.rs — дедлайн, лимиты, отмена ───────────────────────────────────
pub trait Clock { fn now_micros(&self) -> u64 }      // абстракция ради no_std
pub struct Budget { pub deadline_us: Option<u64>, pub max_iters: u32, pub max_memory: usize }
impl Budget {
    pub fn interactive() -> Self;                    // ≈16 мс
    pub fn precise() -> Self;
    pub fn check(&self, clock: &dyn Clock, iters: u32) -> Result<()>;
    pub fn remaining_us(&self, clock: &dyn Clock) -> u64;
}
pub struct CancellationToken(Arc<AtomicBool>);
impl CancellationToken { pub fn cancel(&self); pub fn is_cancelled(&self) -> bool;
                       pub fn child(&self) -> Self; }

// ── determinism.rs ────────────────────────────────────────────────────────
pub type DetMap<K, V> = BTreeMap<K, V>;
pub const FIXED_SEED: u64 = 0x9E37_79B9_7F4A_7C15;
pub fn stable_sort_by<T>(v: &mut [T], key: impl Fn(&T) -> u64);
pub fn hash_bytes(b: &[u8]) -> u64;

// ── bitset.rs ─────────────────────────────────────────────────────────────
pub struct BitSet { words: Vec<u64>, len: usize }
impl BitSet {
    pub fn insert(&mut self, i: usize) -> bool;
    pub fn remove(&mut self, i: usize) -> bool;
    pub fn contains(&self, i: usize) -> bool;
    pub fn union_with(&mut self, o: &BitSet);
    pub fn iter(&self) -> impl Iterator<Item = usize> + '_;
}

// ── small.rs ──────────────────────────────────────────────────────────────
pub type SmallVec<T, const N: usize> = smallvec::SmallVec<[T; N]>;
pub type Ids = SmallVec<EntityId, 8>;

// ── config.rs ─────────────────────────────────────────────────────────────
pub enum CheckLevel { None, Fast, Full }
pub struct Config { pub threads: usize, pub checks: CheckLevel, pub debug: bool }
```