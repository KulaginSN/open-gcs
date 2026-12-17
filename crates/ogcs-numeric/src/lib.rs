// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/lib.rs
// Назначение: объявления модулей и реэкспорты публичного контракта численных решателей.
// Purpose   : module declarations and re-exports of the numerical solver public contract.
//
// Математика: MATH.md §12 (нелинейные методы), §9–§10 (линейная алгебра), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Численные решатели неприводимых блоков: Ньютон, Гаусс–Ньютон, Левенберг–Марквардт
//! (основной метод), Dogleg, минимальное изменение, квазиньютон, неравенства,
//! приоритеты и гомотопия.
//! Numerical solvers for irreducible blocks: Newton, Gauss–Newton, Levenberg–Marquardt
//! (the primary method), Dogleg, minimum-norm change, quasi-Newton, inequalities,
//! priorities and homotopy.
//!
//! Инварианты: ноль аллокаций в итерациях (буферы `Workspace` и приватные `Scratch`),
//! проверка бюджета каждые `BUDGET_CHECK_EVERY` итераций, лучший частичный шаг со
//! статусом `Timeout`, детерминированные обходы и seeded-случайность, отсутствие паник.
//! Invariants: zero allocations inside iterations (`Workspace` and private `Scratch`
//! buffers), a budget check every `BUDGET_CHECK_EVERY` iterations, the best partial step
//! with `Timeout` status, deterministic traversals and seeded randomness, no panics.
//!
//! # Математика / Math
//! `MATH.md` §12.1–§12.12 — методы, сходимость, стагнация; §9–§10 — линейные решатели;
//! §20 — именованные константы.
//! `MATH.md` §12.1–§12.12 — methods, convergence, stagnation; §9–§10 — linear solvers;
//! §20 — named constants.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

/// Общие типы задачи блока. / Shared block problem types.
pub mod problem;
/// Рабочие буферы и сборка якобиана. / Work buffers and Jacobian assembly.
pub mod workspace;

/// Критерии сходимости. / Convergence criteria.
pub mod convergence;
/// Поиск по прямой (Армихо, Вольфе). / Line search (Armijo, Wolfe).
pub mod line_search;
/// Линейные решатели шага. / Linear step solvers.
pub mod linear;
/// Минимальная норма изменения. / Minimum-norm change.
pub mod minimum_norm;
/// Перезапуски с возмущением. / Perturbed restarts.
pub mod restart;
/// Масштабирование переменных. / Variable scaling.
pub mod scaling;
/// Детектор стагнации. / Stagnation detector.
pub mod stagnation;

/// Группа Ньютона. / The Newton group.
pub mod newton {
    #![allow(clippy::module_inception)]
    //! Ньютон и демпфированный Ньютон. / Newton and damped Newton.
    /// Демпфированный Ньютон. / Damped Newton.
    #[path = "damped.rs"]
    pub mod damped;
    /// Метод Ньютона. / Newton's method.
    #[path = "newton.rs"]
    pub mod newton;
}

/// Группа методов наименьших квадратов. / The least-squares group.
pub mod least_squares {
    //! Гаусс–Ньютон, LM, Dogleg, доверительная область.
    //! Gauss–Newton, LM, Dogleg, trust region.
    /// Dogleg. / Dogleg.
    #[path = "dogleg.rs"]
    pub mod dogleg;
    /// Гаусс–Ньютон. / Gauss–Newton.
    #[path = "gauss_newton.rs"]
    pub mod gauss_newton;
    /// Левенберг–Марквардт. / Levenberg–Marquardt.
    #[path = "levenberg_marquardt.rs"]
    pub mod levenberg_marquardt;
    /// Доверительная область. / Trust region.
    #[path = "trust_region.rs"]
    pub mod trust_region;
}

/// Квазиньютоновские методы. / Quasi-Newton methods.
pub mod quasi_newton {
    //! BFGS и L-BFGS. / BFGS and L-BFGS.
    /// BFGS. / BFGS.
    #[path = "bfgs.rs"]
    pub mod bfgs;
    /// L-BFGS. / L-BFGS.
    #[path = "lbfgs.rs"]
    pub mod lbfgs;
}

/// Ограничения-неравенства и приоритеты. / Inequality constraints and priorities.
pub mod constrained {
    //! Активный набор, расширенный лагранжиан, лексикографика.
    //! Active set, augmented Lagrangian, lexicographic ordering.
    /// Активный набор. / Active set.
    #[path = "active_set.rs"]
    pub mod active_set;
    /// Расширенный лагранжиан. / Augmented Lagrangian.
    #[path = "augmented_lagrangian.rs"]
    pub mod augmented_lagrangian;
    /// Лексикографические приоритеты. / Lexicographic priorities.
    #[path = "priorities.rs"]
    pub mod priorities;
}

/// Гомотопия и продолжение по параметру. / Homotopy and parameter continuation.
pub mod homotopy {
    //! Продолжение и отслеживание пути. / Continuation and path tracking.
    /// Продолжение по параметру. / Parameter continuation.
    #[path = "continuation.rs"]
    pub mod continuation;
    /// Отслеживание пути. / Path tracking.
    #[path = "path_tracking.rs"]
    pub mod path_tracking;
}

pub use constrained::active_set::{active_set_solve, ActiveSet};
pub use constrained::augmented_lagrangian::{augmented_lagrangian, AlOptions};
pub use constrained::priorities::{lexicographic, PriorityKind, PriorityLevel};
pub use convergence::{check_convergence, Converged, Criteria, IterState};
pub use homotopy::continuation::{continuation, HomotopyOptions};
pub use homotopy::path_tracking::PathTracker;
pub use least_squares::dogleg::dogleg;
pub use least_squares::gauss_newton::gauss_newton;
pub use least_squares::levenberg_marquardt::{levenberg_marquardt, LmOptions};
pub use least_squares::trust_region::TrustRegion;
pub use line_search::{armijo_backtracking, wolfe};
pub use linear::{
    choose_linear_solver, solve_step, DenseKind, LinearSolver, StepInfo, SymbolicCache,
};
pub use minimum_norm::minimum_norm_change;
pub use newton::damped::damped_newton;
pub use newton::newton::{newton, NewtonOptions};
pub use problem::{Bounds, Problem, SolveStats, Weights};
pub use quasi_newton::bfgs::bfgs;
pub use quasi_newton::lbfgs::lbfgs;
pub use restart::{perturbed_restart, RestartPolicy};
pub use scaling::{compute_scaling, Scaling};
pub use stagnation::{Stagnation, StagnationDetector};
pub use workspace::Workspace;
