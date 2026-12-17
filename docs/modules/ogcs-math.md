# ogcs-math — плотная линейная алгебра и устойчивая арифметика

Уровень 1.

## 1. Назначение

Малые матрицы фиксированного размера (2×2…6×6, на стеке и с SIMD), преобразования,
плотные разложения для небольших блоков и численно устойчивые примитивы.
Решает задачу «дешёвой и надёжной» математики: горячие циклы на блоках 2–6,
корни полиномов без катастрофического сокращения, точные предикаты ориентации,
повороты без gimbal lock.

Повороты в 3D хранятся как кватернионы, приращения в решателе берутся в касательном
пространстве (3 параметра через `lie.rs`).

## 2. Граф зависимостей

Сплошная стрелка — «зависит от», пунктир — «используется из».

```mermaid
flowchart TB
    math["ogcs-math"] --> core["ogcs-core"]
    math -.-> simd["core::simd (feature = simd)"]

    sparse["ogcs-sparse"] -.-> math
    geometry["ogcs-geometry"] -.-> math
    expr["ogcs-expr"] -.-> math
```

## 3. Структура

```
ogcs-math/src/
├── lib.rs
├── vector/            # vec2.rs, vec3.rs, vec4.rs, vecn.rs
├── matrix/            # mat2.rs, mat3.rs, mat4.rs, dense.rs
├── transform/
│   ├── rotation2d.rs
│   ├── quaternion.rs
│   ├── lie.rs
│   ├── transform2d.rs
│   └── transform3d.rs
├── decomposition/
│   ├── lu.rs
│   ├── qr.rs
│   ├── cholesky.rs
│   ├── svd.rs
│   └── eigen_sym.rs
├── polynomial/
│   ├── quadratic.rs
│   ├── cubic.rs
│   ├── quartic.rs
│   └── companion.rs
├── robust/
│   ├── summation.rs
│   ├── predicates.rs
│   └── angles.rs
├── interval.rs
├── scaling.rs
└── simd.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{Result, Scalar, SmallVec};

// ── vector/vec2.rs, vec3.rs, vec4.rs — малые векторы на стеке ─────────────
#[derive(Clone, Copy, Default)] pub struct Vec2 { pub x: f64, pub y: f64 }
impl Vec2 {
    pub fn dot(self, o: Self) -> f64;  pub fn cross(self, o: Self) -> f64;
    pub fn norm(self) -> f64;          pub fn normalized(self) -> Option<Self>;
    pub fn perp(self) -> Self;         pub fn angle(self) -> f64;
}
pub struct Vec3 { pub x: f64, pub y: f64, pub z: f64 }
impl Vec3 { pub fn dot(self, o: Self) -> f64; pub fn cross(self, o: Self) -> Self;
            pub fn norm(self) -> f64; pub fn normalized(self) -> Option<Self>; }
pub struct Vec4 { /* ... */ }

// ── vector/vecn.rs — динамический вектор для блоков ───────────────────────
pub struct VecN(pub Vec<f64>);
impl VecN { pub fn axpy(&mut self, a: f64, x: &VecN); pub fn dot(&self, o: &VecN) -> f64; }

// ── matrix/mat2.rs, mat3.rs, mat4.rs — фикс. размер, SIMD ─────────────────
pub struct Mat2 { pub m: [[f64; 2]; 2] }
impl Mat2 { pub fn det(self) -> f64; pub fn inverse(self) -> Option<Self>;
            pub fn solve(self, b: Vec2) -> Option<Vec2>; }
pub struct Mat3 { /* ... */ }  pub struct Mat4 { /* ... */ }

// ── matrix/dense.rs — динамическая плотная матрица ────────────────────────
pub struct DenseMat { rows: usize, cols: usize, data: Vec<f64> }
impl DenseMat {
    pub fn get(&self, r: usize, c: usize) -> f64;
    pub fn set(&mut self, r: usize, c: usize, v: f64);
    pub fn mul_vec(&self, x: &[f64], y: &mut [f64]);
    pub fn jtj(&self, out: &mut DenseMat);
}

// ── transform/rotation2d.rs — угол как (cos, sin) ─────────────────────────
pub struct Rot2 { pub cos: f64, pub sin: f64 }
impl Rot2 { pub fn from_angle(a: f64) -> Self; pub fn angle(self) -> f64;
            pub fn apply(self, v: Vec2) -> Vec2; pub fn compose(self, o: Self) -> Self; }

// ── transform/quaternion.rs ───────────────────────────────────────────────
pub struct Quat { pub w: f64, pub x: f64, pub y: f64, pub z: f64 }
impl Quat {
    pub fn identity() -> Self;
    pub fn from_axis_angle(axis: Vec3, a: f64) -> Self;
    pub fn normalize(self) -> Self;
    pub fn rotate(self, v: Vec3) -> Vec3;
    pub fn slerp(a: Self, b: Self, t: f64) -> Self;
    pub fn to_matrix(self) -> Mat3;
}

// ── transform/lie.rs — SO(3)/SE(3), касательное пространство ──────────────
pub fn exp_so3(w: Vec3) -> Quat;
pub fn log_so3(q: Quat) -> Vec3;
pub fn exp_se3(xi: &[f64; 6]) -> Transform3;
pub fn log_se3(t: &Transform3) -> [f64; 6];
pub fn jacobian_exp_so3(w: Vec3) -> Mat3;

// ── transform/transform2d.rs, transform3d.rs ──────────────────────────────
pub struct Transform2 { pub rot: Rot2, pub trans: Vec2 }
pub struct Transform3 { pub rot: Quat, pub trans: Vec3 }
impl Transform3 { pub fn apply_point(&self, p: Vec3) -> Vec3;
                  pub fn apply_dir(&self, d: Vec3) -> Vec3;
                  pub fn inverse(&self) -> Self;
                  pub fn compose(&self, o: &Self) -> Self; }

// ── decomposition/lu.rs ───────────────────────────────────────────────────
pub struct Lu { lu: DenseMat, piv: Vec<usize> }
impl Lu { pub fn factor(a: &DenseMat) -> Result<Self>;
          pub fn solve(&self, b: &mut [f64]) -> Result<()>;
          pub fn det(&self) -> f64; }

// ── decomposition/qr.rs — Хаусхолдер + RRQR ───────────────────────────────
pub struct Qr { pub q: DenseMat, pub r: DenseMat, pub perm: Vec<usize>, pub rank: usize }
impl Qr {
    pub fn factor(a: &DenseMat) -> Result<Self>;
    pub fn rank_revealing(a: &DenseMat, tol: f64) -> Result<Self>;
    pub fn solve_least_squares(&self, b: &[f64], x: &mut [f64]) -> Result<()>;
    pub fn nullspace(&self, tol: f64) -> DenseMat;
}

// ── decomposition/cholesky.rs ─────────────────────────────────────────────
pub struct Cholesky { l: DenseMat }
impl Cholesky { pub fn factor(a: &DenseMat) -> Result<Self>;
                pub fn solve(&self, b: &mut [f64]) -> Result<()>; }
pub struct Ldl { /* ... */ }

// ── decomposition/svd.rs ──────────────────────────────────────────────────
pub struct Svd { pub u: DenseMat, pub s: Vec<f64>, pub vt: DenseMat }
pub fn svd_small(a: &DenseMat) -> Result<Svd>;
impl Svd { pub fn rank(&self, tol: f64) -> usize;
           pub fn condition(&self) -> f64;
           pub fn nullspace(&self, tol: f64) -> DenseMat;
           pub fn pseudo_inverse(&self, tol: f64) -> DenseMat; }

// ── decomposition/eigen_sym.rs ────────────────────────────────────────────
pub fn jacobi_eigen(a: &DenseMat) -> Result<(Vec<f64>, DenseMat)>;

// ── polynomial/quadratic.rs ───────────────────────────────────────────────
pub struct Roots { pub real: SmallVec<f64, 4> }
pub fn quadratic(a: f64, b: f64, c: f64) -> Roots;   // q = −½(b + sign(b)·√D)
// ── polynomial/cubic.rs, quartic.rs, companion.rs ─────────────────────────
pub fn cubic(a: f64, b: f64, c: f64, d: f64) -> Roots;
pub fn quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> Roots;
pub fn companion_roots(coeffs: &[f64]) -> Result<Roots>;

// ── robust/summation.rs ───────────────────────────────────────────────────
pub struct NeumaierSum { sum: f64, c: f64 }
impl NeumaierSum { pub fn add(&mut self, x: f64); pub fn total(&self) -> f64; }
pub fn compensated_sum(xs: &[f64]) -> f64;

// ── robust/predicates.rs — адаптивные точные предикаты ────────────────────
pub enum Sign { Neg, Zero, Pos }
pub fn orient2d(a: Vec2, b: Vec2, c: Vec2) -> f64;
pub fn orient2d_sign(a: Vec2, b: Vec2, c: Vec2) -> Sign;
pub fn orient3d(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> f64;
pub fn incircle(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> f64;

// ── robust/angles.rs ──────────────────────────────────────────────────────
pub fn wrap_pi(a: f64) -> f64;
pub fn angle_diff(a: f64, b: f64) -> f64;           // в (−π, π]
pub fn atan2_robust(y: f64, x: f64) -> f64;

// ── interval.rs ───────────────────────────────────────────────────────────
pub struct Interval { pub lo: f64, pub hi: f64 }
impl Interval { pub fn contains_zero(&self) -> bool; pub fn width(&self) -> f64;
                pub fn sqrt(self) -> Self; pub fn sin(self) -> Self; /* + − × ÷ */ }
impl Scalar for Interval { /* ... */ }

// ── scaling.rs — эквилибрация плотных матриц ──────────────────────────────
// Разреженный вариант — Csr::scale_rows / scale_cols в ogcs-sparse.
pub fn equilibrate(j: &DenseMat) -> (Vec<f64>, Vec<f64>);   // Dr, Dc
pub fn column_norms(j: &DenseMat) -> Vec<f64>;

// ── simd.rs ───────────────────────────────────────────────────────────────
pub type F64x4 = core::simd::f64x4;
pub fn dot4(a: F64x4, b: F64x4) -> f64;
pub fn mul_add4(a: F64x4, b: F64x4, c: F64x4) -> F64x4;
```