# ogcs-autodiff — дифференцирование

Уровень 1.

## 1. Назначение

Точные производные без ручного вывода для каждого ограничения и проверка ручных
производных. Прямой режим (дуальные числа на стеке), вторые производные (hyperdual),
обратный режим (лента) для пользовательских выражений, сборка разреженного якобиана
и раскраска для его сжатия.

Встроенные ограничения имеют ручные аналитические производные — самый быстрый путь.
Автодифференцирование — для пользовательских уравнений, редких ограничений
и перекрёстной проверки в тестах.

## 2. Граф зависимостей

```mermaid
flowchart TB
    ad["ogcs-autodiff"] --> sparse["ogcs-sparse"] --> math["ogcs-math"] --> core["ogcs-core"]

    constraints["ogcs-constraints"] -.-> ad
```

## 3. Структура

```
ogcs-autodiff/src/
├── lib.rs
├── dual.rs
├── hyperdual.rs
├── tape.rs
├── jacobian.rs
├── coloring.rs
└── fd_check.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{EntityId, VarId, Result, Scalar, SmallVec};
use ogcs_sparse::{Coo, Csr, Pattern};

// ── dual.rs — прямой режим, фиксированная ширина, на стеке ────────────────
pub struct Dual<const N: usize> { pub v: f64, pub d: [f64; N] }
impl<const N: usize> Dual<N> { pub fn var(v: f64, i: usize) -> Self;
                              pub fn constant(v: f64) -> Self; }
impl<const N: usize> Scalar for Dual<N> { /* правила дифференцирования */ }

// ── hyperdual.rs — вторые производные ─────────────────────────────────────
pub struct HyperDual { pub v: f64, pub d1: f64, pub d2: f64, pub d12: f64 }
impl HyperDual { pub fn var(v: f64) -> Self; pub fn second(&self) -> f64; }
impl Scalar for HyperDual { /* ... */ }

// ── tape.rs — обратный режим для выражений пользователя ───────────────────
pub struct Tape { nodes: Vec<Node>, vars: usize }
impl Tape {
    pub fn var(&mut self, v: f64) -> VarRef;
    pub fn add(&mut self, a: VarRef, b: VarRef) -> VarRef;   // mul, div, sin, cos…
    pub fn eval(&self, out: &mut [f64]);
    pub fn reverse(&self, seed: f64, grad: &mut [f64]);
    pub fn clear(&mut self);
}

// ── jacobian.rs — сборка разреженного якобиана блока ─────────────────────
// Тонкие абстракции: реализуются верхними уровнями
// (ParamLayout → VarLayout, Constraint → ResidualBlock).
pub struct JacobianBlock { pub row0: usize, pub vars: SmallVec<VarId, 8>,
                          pub values: SmallVec<f64, 32> }
pub trait VarLayout { fn index_of(&self, v: VarId) -> usize;
                      fn entity_range(&self, e: EntityId) -> Range<usize>; }
pub trait ResidualBlock { fn vars(&self) -> &[VarId];
                          fn jacobian(&self, x: &[f64], out: &mut JacobianBlock) -> Result<()>; }

pub struct JacobianBuilder<'a> { coo: &'a mut Coo, layout: &'a dyn VarLayout }
impl<'a> JacobianBuilder<'a> {
    pub fn new(coo: &'a mut Coo, layout: &'a dyn VarLayout) -> Self;
    pub fn add_block(&mut self, row0: usize, vars: &[VarId], values: &[f64]);
}
pub fn assemble(blocks: &[&dyn ResidualBlock], x: &[f64],
                layout: &dyn VarLayout, out: &mut Coo) -> Result<()>;

// ── coloring.rs — Curtis–Powell–Reid, сжатие якобиана ─────────────────────
pub struct Coloring { pub groups: Vec<Vec<usize>>, pub n_colors: usize }
pub fn cpr_coloring(p: &Pattern) -> Coloring;
pub fn compressed_jacobian(f: &dyn Fn(&[f64], &mut [f64]), c: &Coloring,
                           x: &[f64], out: &mut Coo);

// ── fd_check.rs — сверка ручных производных конечными разностями ──────────
// ResidualModel реализует ogcs_numeric::Problem.
pub trait ResidualModel { fn n_vars(&self) -> usize; fn n_residuals(&self) -> usize;
                          fn residuals(&self, x: &[f64], r: &mut [f64]) -> Result<()>; }
pub struct JacobianReport { pub max_abs_err: f64, pub max_rel_err: f64,
                           pub worst: (usize, usize), pub ok: bool }
pub fn check_jacobian(m: &dyn ResidualModel, x: &[f64], j: &Csr, h: f64) -> JacobianReport;
```