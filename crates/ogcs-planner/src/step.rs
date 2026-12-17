// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-planner (уровень 4)
// Файл   : src/step.rs
// Назначение: типы шага плана и метода решения, структурные теги для хеша плана.
// Purpose   : plan step and solution method types, structural tags for the plan hash.
//
// Математика: MATH.md §12.1–§12.9 (методы блока), §15 (аналитические шаблоны)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: ConstraintId: Clone + Hash, AnalyticPattern и Transform3: Clone + Debug —
//            минимальные свойства типов-владельцев, нужные для Clone/Debug/хеша шага.
// Assumption: ConstraintId: Clone + Hash, AnalyticPattern and Transform3: Clone + Debug —
//             minimal properties of the owning types required by step Clone/Debug/hash.

use core::hash::{Hash, Hasher};

use ogcs_constraints::AnalyticPattern;
use ogcs_core::ConstraintId;
use ogcs_math::Transform3;

/// Метод решения неприводимого блока; порядок объявления задаёт детерминированный порядок.
/// Solution method for an irreducible block; declaration order defines a deterministic order.
///
/// # Математика / Math
/// `MATH.md` §12.1 (Newton), §12.4 (Dogleg), §12.3 (LM), §12.6 (minimum-norm),
/// §12.7 (L-BFGS), §12.8 (active set), §12.9 (гомотопия / homotopy).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Method {
    /// Ньютон: только квадратные хорошо обусловленные блоки (`MATH.md` §12.1).
    /// Newton: square well-conditioned blocks only (`MATH.md` §12.1).
    Newton,
    /// Dogleg в доверительной области (`MATH.md` §12.4–§12.5).
    /// Dogleg within a trust region (`MATH.md` §12.4–§12.5).
    Dogleg,
    /// Левенберг–Марквардт — основной метод (`MATH.md` §12.3, D-012).
    /// Levenberg–Marquardt — the primary method (`MATH.md` §12.3, D-012).
    LevenbergMarquardt,
    /// Взвешенная задача минимального изменения (`MATH.md` §12.6).
    /// Weighted minimum-change problem (`MATH.md` §12.6).
    MinimumNorm,
    /// Квазиньютоновский L-BFGS для больших разреженных блоков (`MATH.md` §12.7).
    /// Quasi-Newton L-BFGS for large sparse blocks (`MATH.md` §12.7).
    Lbfgs,
    /// Активный набор для неравенств и приоритетов (`MATH.md` §12.8).
    /// Active set for inequalities and priorities (`MATH.md` §12.8).
    ActiveSet,
    /// Гомотопия — последняя ступень лестницы (`MATH.md` §12.9, D-012).
    /// Homotopy — the last rung of the ladder (`MATH.md` §12.9, D-012).
    Homotopy,
}

/// Область проверки после исполнения шагов. / Scope of the verification after step execution.
///
/// # Математика / Math
/// `MATH.md` §1: проверка сходимости в немасштабированных величинах.
/// `MATH.md` §1: convergence is checked in unscaled quantities.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Scope {
    /// Вся модель целиком (только невязки, не решение). / The whole model (residuals only, no solve).
    All,
    /// Один блок декомпозиции по индексу. / A single decomposition block by index.
    Block(u32),
}

/// Шаг исполняемого плана. / A step of the executable plan.
///
/// # Математика / Math
/// `MATH.md` §15 (аналитика), §12 (численные методы), §14 (жёсткие кластеры).
/// `MATH.md` §15 (analytics), §12 (numerical methods), §14 (rigid clusters).
///
/// # Единицы / Units
/// Индексы блоков безразмерны; transform — во внутренних единицах модели.
/// Block indices are dimensionless; the transform uses internal model units.
#[derive(Clone, Debug)]
pub enum Step {
    /// Подстановка: уравнения, разрешаемые распространением известных значений.
    /// Propagation: equations resolved by propagating known values.
    Propagate {
        /// Идентификаторы уравнений в порядке исполнения. / Equation ids in execution order.
        eqs: Vec<ConstraintId>,
    },
    /// Замкнутое решение подсистемы по аналитическому шаблону.
    /// Closed-form solution of a subsystem by an analytic pattern.
    Analytic {
        /// Индекс подсистемы декомпозиции. / Decomposition subsystem index.
        sub: u32,
        /// Сопоставленный шаблон (владелец — ogcs-constraints). / Matched pattern (owned by ogcs-constraints).
        pattern: AnalyticPattern,
    },
    /// Жёсткое размещение кластера целиком. / Rigid placement of a whole cluster.
    RigidPlacement {
        /// Индекс жёсткого кластера. / Rigid cluster index.
        cluster: u32,
        /// Преобразование размещения (Kabsch/Horn, `MATH.md` §15). / Placement transform (Kabsch/Horn, `MATH.md` §15).
        transform: Transform3,
    },
    /// Численное решение блока с лестницей запасных методов.
    /// Numerical block solve with a ladder of fallback methods.
    NumericBlock {
        /// Индекс подсистемы декомпозиции. / Decomposition subsystem index.
        sub: u32,
        /// Основной метод. / The primary method.
        method: Method,
        /// Запасные методы в порядке эскалации; гомотопия — последняя.
        /// Fallback methods in escalation order; homotopy is last.
        fallbacks: Vec<Method>,
    },
    /// Проверка невязок и подписи ветви. / Verification of residuals and branch signature.
    Verify {
        /// Область проверки. / Verification scope.
        scope: Scope,
    },
}

/// Структурный тег шага распространения. / Structural tag of the propagation step.
pub(crate) const TAG_PROPAGATE: u64 = 1;
/// Структурный тег аналитического шага. / Structural tag of the analytic step.
pub(crate) const TAG_ANALYTIC: u64 = 2;
/// Структурный тег жёсткого размещения. / Structural tag of the rigid placement step.
pub(crate) const TAG_RIGID: u64 = 3;
/// Структурный тег численного блока. / Structural tag of the numeric block step.
pub(crate) const TAG_NUMERIC: u64 = 4;
/// Структурный тег проверки. / Structural tag of the verification step.
pub(crate) const TAG_VERIFY: u64 = 5;

/// Тег области «вся модель». / Tag of the "whole model" scope.
pub(crate) const SCOPE_ALL: u64 = 1;
/// Тег области «один блок». / Tag of the "single block" scope.
pub(crate) const SCOPE_BLOCK: u64 = 2;

/// Код метода Ньютона. / Code of the Newton method.
pub(crate) const METHOD_CODE_NEWTON: u64 = 1;
/// Код метода Dogleg. / Code of the Dogleg method.
pub(crate) const METHOD_CODE_DOGLEG: u64 = 2;
/// Код метода Левенберга–Марквардта. / Code of the Levenberg–Marquardt method.
pub(crate) const METHOD_CODE_LM: u64 = 3;
/// Код метода минимального изменения. / Code of the minimum-norm method.
pub(crate) const METHOD_CODE_MIN_NORM: u64 = 4;
/// Код метода L-BFGS. / Code of the L-BFGS method.
pub(crate) const METHOD_CODE_LBFGS: u64 = 5;
/// Код метода активного набора. / Code of the active-set method.
pub(crate) const METHOD_CODE_ACTIVE_SET: u64 = 6;
/// Код гомотопии. / Code of the homotopy method.
pub(crate) const METHOD_CODE_HOMOTOPY: u64 = 7;

/// Стабильный структурный код метода (не зависит от порядка объявления в памяти).
/// Stable structural code of a method (independent of in-memory layout).
pub(crate) fn method_code(m: Method) -> u64 {
    match m {
        Method::Newton => METHOD_CODE_NEWTON,
        Method::Dogleg => METHOD_CODE_DOGLEG,
        Method::LevenbergMarquardt => METHOD_CODE_LM,
        Method::MinimumNorm => METHOD_CODE_MIN_NORM,
        Method::Lbfgs => METHOD_CODE_LBFGS,
        Method::ActiveSet => METHOD_CODE_ACTIVE_SET,
        Method::Homotopy => METHOD_CODE_HOMOTOPY,
    }
}

/// Стабильный структурный код области проверки. / Stable structural code of a verification scope.
pub(crate) fn scope_code(s: Scope) -> u64 {
    match s {
        Scope::All => SCOPE_ALL,
        Scope::Block(_) => SCOPE_BLOCK,
    }
}

/// Индекс подсистемы, к которой привязан шаг, если он есть.
/// Index of the subsystem the step is bound to, if any.
pub(crate) fn block_of(step: &Step) -> Option<u32> {
    match step {
        Step::Analytic { sub, .. } | Step::NumericBlock { sub, .. } => Some(*sub),
        _ => None,
    }
}

/// Структурный хеш шага: только вид, индексы и методы, без числовых значений.
/// Structural hash of a step: kind, indices and methods only, without numeric values.
///
/// Математика: `MATH.md` §10 — ключ кэша по структуре, не по значениям.
/// Math: `MATH.md` §10 — the cache key is the structure, not the values.
///
/// Замечание: `Transform3` — значение размещения, в структурный хеш не входит;
/// у `AnalyticPattern` учитывается только дискриминант (вариант шаблона).
/// Note: `Transform3` is a placement value and is excluded from the structural hash;
/// for `AnalyticPattern` only the discriminant (pattern variant) is taken into account.
pub(crate) fn hash_step<H: Hasher>(step: &Step, state: &mut H) {
    match step {
        Step::Propagate { eqs } => {
            state.write_u64(TAG_PROPAGATE);
            state.write_usize(eqs.len());
            for id in eqs.iter() {
                id.hash(state);
            }
        }
        Step::Analytic { sub, pattern } => {
            state.write_u64(TAG_ANALYTIC);
            state.write_u32(*sub);
            core::mem::discriminant(pattern).hash(state);
        }
        Step::RigidPlacement { cluster, .. } => {
            state.write_u64(TAG_RIGID);
            state.write_u32(*cluster);
        }
        Step::NumericBlock {
            sub,
            method,
            fallbacks,
        } => {
            state.write_u64(TAG_NUMERIC);
            state.write_u32(*sub);
            state.write_u64(method_code(*method));
            state.write_usize(fallbacks.len());
            for m in fallbacks.iter() {
                state.write_u64(method_code(*m));
            }
        }
        Step::Verify { scope } => {
            state.write_u64(TAG_VERIFY);
            state.write_u64(scope_code(*scope));
            if let Scope::Block(b) = scope {
                state.write_u32(*b);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plan::Fnv1a64;

    // Локальный хелпер: структурный хеш шага. / Local helper: structural hash of a step.
    fn sh(s: &Step) -> u64 {
        let mut h = Fnv1a64::default();
        hash_step(s, &mut h);
        h.finish()
    }

    fn numeric(sub: u32, m: Method, fb: Vec<Method>) -> Step {
        Step::NumericBlock {
            sub,
            method: m,
            fallbacks: fb,
        }
    }

    #[test]
    fn method_order_follows_declaration() {
        assert!(Method::Newton < Method::Dogleg);
        assert!(Method::Dogleg < Method::LevenbergMarquardt);
        assert!(Method::LevenbergMarquardt < Method::Homotopy);
    }

    #[test]
    fn method_codes_are_distinct() {
        let all = [
            Method::Newton,
            Method::Dogleg,
            Method::LevenbergMarquardt,
            Method::MinimumNorm,
            Method::Lbfgs,
            Method::ActiveSet,
            Method::Homotopy,
        ];
        let mut codes: Vec<u64> = all.iter().map(|&m| method_code(m)).collect();
        codes.sort_unstable();
        codes.dedup();
        assert_eq!(codes.len(), all.len());
    }

    #[test]
    fn scope_codes_distinguish_all_and_block() {
        assert_ne!(scope_code(Scope::All), scope_code(Scope::Block(0)));
    }

    #[test]
    fn hash_step_changes_with_method() {
        let a = numeric(0, Method::Newton, vec![Method::Homotopy]);
        let b = numeric(0, Method::Dogleg, vec![Method::Homotopy]);
        assert_ne!(sh(&a), sh(&b));
    }

    #[test]
    fn hash_step_changes_with_subsystem_index() {
        let a = numeric(0, Method::Newton, vec![Method::Homotopy]);
        let b = numeric(1, Method::Newton, vec![Method::Homotopy]);
        assert_ne!(sh(&a), sh(&b));
    }

    #[test]
    fn hash_step_changes_with_fallback_order() {
        let a = numeric(
            0,
            Method::Newton,
            vec![Method::Dogleg, Method::LevenbergMarquardt],
        );
        let b = numeric(
            0,
            Method::Newton,
            vec![Method::LevenbergMarquardt, Method::Dogleg],
        );
        assert_ne!(sh(&a), sh(&b));
    }

    #[test]
    fn hash_step_is_stable_for_equal_steps() {
        let a = numeric(3, Method::LevenbergMarquardt, vec![Method::Homotopy]);
        let b = a.clone();
        assert_eq!(sh(&a), sh(&b));
    }

    #[test]
    fn hash_step_distinguishes_verify_scopes() {
        let a = Step::Verify { scope: Scope::All };
        let b = Step::Verify {
            scope: Scope::Block(2),
        };
        let c = Step::Verify {
            scope: Scope::Block(3),
        };
        assert_ne!(sh(&a), sh(&b));
        assert_ne!(sh(&b), sh(&c));
    }

    #[test]
    fn hash_step_of_empty_propagate_is_stable() {
        let a = Step::Propagate { eqs: Vec::new() };
        let b = Step::Propagate { eqs: Vec::new() };
        assert_eq!(sh(&a), sh(&b));
    }

    #[test]
    fn block_of_returns_subsystem_for_block_steps() {
        assert_eq!(
            block_of(&numeric(7, Method::Newton, Vec::new())),
            Some(7)
        );
        assert_eq!(
            block_of(&Step::Verify { scope: Scope::All }),
            None
        );
        assert_eq!(block_of(&Step::Propagate { eqs: Vec::new() }), None);
    }
}
