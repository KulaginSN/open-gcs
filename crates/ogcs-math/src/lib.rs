// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/lib.rs
// Назначение: корень крейта — объявления модулей дерева и реэкспорты.
// Purpose   : crate root — module tree declarations and re-exports.
//
// Математика: MATH.md §7–§9, §18, §20 — состав модулей
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

//! Плотная линейная алгебра и устойчивая арифметика OGCS.
//! Dense linear algebra and robust arithmetic for OGCS.
//!
//! Малые матрицы на стеке, плотные разложения для блоков, устойчивые корни
//! полиномов, точные предикаты ориентации, повороты без gimbal lock, интервалы.
//! Stack-allocated small matrices, dense decompositions for blocks, stable
//! polynomial roots, exact orientation predicates, gimbal-lock-free rotations,
//! intervals.
//!
//! # Математика / Math
//! `MATH.md` §7 (SO(3)/SE(3)), §8 (устойчивая арифметика), §9 (разложения),
//! §18 (интервалы), §20 (константы).
//! `MATH.md` §7 (SO(3)/SE(3)), §8 (robust arithmetic), §9 (decompositions),
//! §18 (intervals), §20 (constants).
//!
//! # Детерминизм / Determinism
//! Фиксированные порядки суммирования и обхода; SIMD не меняет результат побитово.
//! Fixed summation and traversal orders; SIMD does not change results bitwise.

#![no_std]
#![forbid(unsafe_code)]
#![cfg_attr(feature = "simd", feature(portable_simd))]
#![warn(missing_docs)]

extern crate alloc;

// Тестовая обвязка требует std; библиотечная сборка std не подключает.
// The test harness requires std; the library build never links std.
#[cfg(test)]
extern crate std;

/// Векторы: малые на стеке и динамический для блоков.
/// Vectors: small stack ones and a dynamic one for blocks.
pub mod vector {
    /// Вектор плоскости. / Plane vector.
    #[path = "vec2.rs"]
    pub mod vec2;
    /// Вектор пространства. / Space vector.
    #[path = "vec3.rs"]
    pub mod vec3;
    /// Четрёхкомпонентный вектор. / Four-component vector.
    #[path = "vec4.rs"]
    pub mod vec4;
    /// Динамический вектор. / Dynamic vector.
    #[path = "vecn.rs"]
    pub mod vecn;
}

/// Матрицы: фиксированные размеры и динамическая плотная.
/// Matrices: fixed sizes and a dynamic dense one.
pub mod matrix {
    /// Динамическая плотная матрица. / Dynamic dense matrix.
    #[path = "dense.rs"]
    pub mod dense;
    /// Матрица 2×2. / 2×2 matrix.
    #[path = "mat2.rs"]
    pub mod mat2;
    /// Матрица 3×3. / 3×3 matrix.
    #[path = "mat3.rs"]
    pub mod mat3;
    /// Матрица 4×4. / 4×4 matrix.
    #[path = "mat4.rs"]
    pub mod mat4;
}

/// Преобразования: повороты, кватернионы, группы Ли.
/// Transforms: rotations, quaternions, Lie groups.
pub mod transform {
    /// SO(3)/SE(3) и касательное пространство. / SO(3)/SE(3) and tangent space.
    #[path = "lie.rs"]
    pub mod lie;
    /// Кватернионы Гамильтона. / Hamilton quaternions.
    #[path = "quaternion.rs"]
    pub mod quaternion;
    /// Поворот плоскости как (cos, sin). / Plane rotation as (cos, sin).
    #[path = "rotation2d.rs"]
    pub mod rotation2d;
    /// Жёсткое преобразование плоскости. / Rigid plane transform.
    #[path = "transform2d.rs"]
    pub mod transform2d;
    /// Жёсткое преобразование пространства. / Rigid space transform.
    #[path = "transform3d.rs"]
    pub mod transform3d;
}

/// Плотные разложения малых блоков. / Dense decompositions of small blocks.
pub mod decomposition {
    /// Холецкий и LDL. / Cholesky and LDL.
    #[path = "cholesky.rs"]
    pub mod cholesky;
    /// Симметричная задача на собственные значения. / Symmetric eigenproblem.
    #[path = "eigen_sym.rs"]
    pub mod eigen_sym;
    /// LU с частичным выбором ведущего. / LU with partial pivoting.
    #[path = "lu.rs"]
    pub mod lu;
    /// QR Хаусхолдера и RRQR. / Householder QR and RRQR.
    #[path = "qr.rs"]
    pub mod qr;
    /// SVD односторонним Якоби. / One-sided Jacobi SVD.
    #[path = "svd.rs"]
    pub mod svd;
}

/// Корни полиномов без катастрофического сокращения.
/// Polynomial roots without catastrophic cancellation.
pub mod polynomial {
    /// Корни через сопровождающую матрицу. / Roots via the companion matrix.
    #[path = "companion.rs"]
    pub mod companion;
    /// Кубическое уравнение. / Cubic equation.
    #[path = "cubic.rs"]
    pub mod cubic;
    /// Квадратное уравнение и тип корней. / Quadratic equation and the roots type.
    #[path = "quadratic.rs"]
    pub mod quadratic;
    /// Квартика по Феррари. / Ferrari quartic.
    #[path = "quartic.rs"]
    pub mod quartic;
}

/// Устойчивые примитивы: суммирование, предикаты, углы.
/// Robust primitives: summation, predicates, angles.
pub mod robust {
    /// Нормализация углов. / Angle normalisation.
    #[path = "angles.rs"]
    pub mod angles;
    /// Точные геометрические предикаты. / Exact geometric predicates.
    #[path = "predicates.rs"]
    pub mod predicates;
    /// Компенсированное суммирование. / Compensated summation.
    #[path = "summation.rs"]
    pub mod summation;
}

/// Интервальная арифметика с округлением наружу.
/// Interval arithmetic with outward rounding.
pub mod interval;
/// Эквилибрация плотных матриц. / Equilibration of dense matrices.
pub mod scaling;
/// SIMD-примитивы (feature `simd`). / SIMD primitives (feature `simd`).
pub mod simd;

pub use decomposition::{
    cholesky::{Cholesky, Ldl},
    eigen_sym::jacobi_eigen,
    lu::Lu,
    qr::Qr,
    svd::{svd_small, Svd},
};
pub use interval::Interval;
pub use matrix::{dense::DenseMat, mat2::Mat2, mat3::Mat3, mat4::Mat4};
pub use polynomial::{
    companion::companion_roots, cubic::cubic, quadratic::quadratic, quadratic::Roots,
    quartic::quartic,
};
pub use robust::{
    angles::{angle_diff, atan2_robust, wrap_pi},
    predicates::{incircle, orient2d, orient2d_sign, orient3d, orient3d_sign, Sign},
    summation::{compensated_sum, NeumaierSum},
};
pub use scaling::{column_norms, equilibrate};
pub use simd::{dot4, mul_add4, F64x4};
pub use transform::{
    lie::{exp_se3, exp_so3, jacobian_exp_so3, log_se3, log_so3},
    quaternion::Quat,
    rotation2d::Rot2,
    transform2d::Transform2,
    transform3d::Transform3,
};
pub use vector::{vec2::Vec2, vec3::Vec3, vec4::Vec4, vecn::VecN};
