# ogcs-sparse — разреженная линейная алгебра

Уровень 1.

## 1. Назначение

Якобианы больших блоков сильно разрежены — от этого крейта прямо зависит скорость.
Хранение (COO/CSR/CSC), переупорядочения, разреженные факторизации, итерационные
методы, численный ранг и нуль-пространство.

Ключевое решение: символьный анализ (упорядочение и структура фактора) выполняется
один раз на структуру блока. При перетаскивании меняются только значения, поэтому
выполняется лишь численная факторизация.

## 2. Граф зависимостей

```mermaid
flowchart TB
    sparse["ogcs-sparse"] --> math["ogcs-math"] --> core["ogcs-core"]

    autodiff["ogcs-autodiff"] -.-> sparse
    analysis["ogcs-analysis"] -.-> sparse
    numeric["ogcs-numeric"] -.-> sparse
```

## 3. Структура

```
ogcs-sparse/src/
├── lib.rs
├── triplet.rs
├── csr.rs / csc.rs
├── pattern.rs
├── ordering/
│   ├── amd.rs
│   ├── colamd.rs
│   ├── rcm.rs
│   └── nested_dissection.rs
├── factor/
│   ├── sparse_cholesky.rs
│   ├── sparse_qr.rs
│   └── sparse_lu.rs
├── iterative/
│   ├── cg.rs
│   ├── lsqr.rs / lsmr.rs
│   └── precond.rs
├── rank.rs
├── nullspace.rs
└── symbolic_cache.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{DetMap, Result};
use ogcs_math::DenseMat;

// ── triplet.rs — COO, сборка якобиана ─────────────────────────────────────
pub struct Coo { pub rows: Vec<u32>, pub cols: Vec<u32>, pub vals: Vec<f64> }
impl Coo { pub fn push(&mut self, r: usize, c: usize, v: f64);
           pub fn to_csr(&self) -> Csr;               // суммирует дубликаты
           pub fn clear(&mut self); }

// ── csr.rs / csc.rs ───────────────────────────────────────────────────────
pub struct Csr { pub row_ptr: Vec<u32>, pub col_idx: Vec<u32>, pub vals: Vec<f64> }
impl Csr { pub fn spmv(&self, x: &[f64], y: &mut [f64]);
           pub fn rows(&self) -> usize; pub fn cols(&self) -> usize; pub fn nnz(&self) -> usize;
           pub fn transpose(&self) -> Csc;
           pub fn scale_rows(&mut self, d: &[f64]); pub fn scale_cols(&mut self, d: &[f64]); }
pub struct Csc { /* ... */ }

// ── pattern.rs — символьная структура + хеш для кэша ──────────────────────
pub struct Pattern { pub row_ptr: Vec<u32>, pub col_idx: Vec<u32> }
impl Pattern { pub fn of(csr: &Csr) -> Self;
               pub fn hash(&self) -> u64;
               pub fn jtj_pattern(&self) -> Pattern; }

// ── ordering/{amd,colamd,rcm,nested_dissection}.rs ────────────────────────
pub struct Perm { pub p: Vec<u32>, pub pinv: Vec<u32> }
pub fn amd(p: &Pattern) -> Perm;                       // для Холецкого
pub fn colamd(p: &Pattern) -> Perm;                    // для QR / нормальных уравнений
pub fn rcm(p: &Pattern) -> Perm;
pub fn nested_dissection(p: &Pattern) -> Perm;

// ── factor/sparse_cholesky.rs — суперузловой, для JᵀJ + λD ────────────────
pub struct SymbolicChol { perm: Perm, etree: Vec<u32>, col_ptr: Vec<u32> }
pub struct NumericChol { values: Vec<f64> }
pub fn symbolic(p: &Pattern) -> Result<SymbolicChol>;  // ОДИН раз на структуру
impl SymbolicChol { pub fn factor(&self, a: &Csr, damping: f64) -> Result<NumericChol>; }
impl NumericChol { pub fn solve(&self, b: &mut [f64]);
                   pub fn diag(&self) -> &[f64]; }     // масштабирование Марквардта

// ── factor/sparse_qr.rs — многофронтальный, ранг-определяющий ─────────────
pub struct SparseQr { /* ... */ }
impl SparseQr { pub fn symbolic(p: &Pattern) -> Result<Self>;
                pub fn factor(&mut self, a: &Csr) -> Result<()>;
                pub fn rank(&self, tol: f64) -> usize;
                pub fn solve_min_norm(&self, b: &[f64], x: &mut [f64]) -> Result<()>; }

// ── factor/sparse_lu.rs ───────────────────────────────────────────────────
pub struct SparseLu { /* ... */ }
impl SparseLu { pub fn factor(p: &Pattern, a: &Csr) -> Result<Self>;
                pub fn solve(&self, b: &mut [f64]) -> Result<()>; }

// ── iterative/{cg,lsqr,lsmr}.rs ───────────────────────────────────────────
pub trait LinearOperator { fn apply(&self, x: &[f64], y: &mut [f64]);
                           fn dims(&self) -> (usize, usize); }
pub struct IterOptions { pub tol: f64, pub max_iter: u32 }
pub struct IterStats { pub iters: u32, pub residual: f64, pub converged: bool }
pub fn cg(op: &dyn LinearOperator, b: &[f64], x: &mut [f64],
          pre: &dyn Precond, opt: &IterOptions) -> IterStats;
pub fn lsqr(op: &dyn LinearOperator, b: &[f64], x: &mut [f64], opt: &IterOptions) -> IterStats;
pub fn lsmr(op: &dyn LinearOperator, b: &[f64], x: &mut [f64], opt: &IterOptions) -> IterStats;

// ── iterative/precond.rs ──────────────────────────────────────────────────
pub trait Precond { fn apply(&self, r: &[f64], z: &mut [f64]); }
pub struct JacobiPrecond { pub inv_diag: Vec<f64> }
pub struct ICholPrecond { /* неполный Холецкий */ }
pub struct BlockPrecond { /* блочный */ }

// ── rank.rs ───────────────────────────────────────────────────────────────
pub fn numerical_rank(qr: &SparseQr, tol: f64) -> usize;
pub fn condition_estimate(qr: &SparseQr) -> f64;

// ── nullspace.rs — базис свободных движений ───────────────────────────────
pub fn nullspace_basis(j: &Csr, tol: f64, out: &mut DenseMat) -> Result<usize>;

// ── symbolic_cache.rs ─────────────────────────────────────────────────────
pub struct SymbolicCache { map: DetMap<u64, Arc<SymbolicChol>>, hits: u64, misses: u64 }
impl SymbolicCache {
    pub fn get_or_build(&mut self, p: &Pattern,
                        build: impl FnOnce() -> Result<SymbolicChol>) -> Result<Arc<SymbolicChol>>;
    pub fn invalidate(&mut self, hash: u64);
    pub fn hit_rate(&self) -> f64;
}
```