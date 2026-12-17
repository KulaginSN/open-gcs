// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/tolerance.rs
// Назначение: допуски, привязанные к характерному масштабу модели.
// Purpose   : tolerances bound to the characteristic model scale.
//
// Математика: MATH.md §1 (ε_lin = τ_lin·s, ε_res = τ_res·s, ε_ang, ε_rank), §20 (константы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0.

/// Относительный линейный допуск τ_lin (`MATH.md` §20).
/// Relative linear tolerance τ_lin (`MATH.md` §20).
pub const TAU_LINEAR: f64 = 1.0e-10;

/// Угловой допуск τ_ang, рад — абсолютный (`MATH.md` §20).
/// Angular tolerance τ_ang, rad — absolute (`MATH.md` §20).
pub const TAU_ANGULAR: f64 = 1.0e-9;

/// Относительный критерий сходимости τ_rel (`MATH.md` §20).
/// Relative convergence criterion τ_rel (`MATH.md` §20).
pub const TAU_RELATIVE: f64 = 1.0e-12;

/// Относительный допуск невязки τ_res (`MATH.md` §20).
/// Relative residual tolerance τ_res (`MATH.md` §20).
pub const TAU_RESIDUAL: f64 = 1.0e-9;

/// Порог численного ранга τ_rank относительно σ_max (`MATH.md` §20).
/// Numerical rank threshold τ_rank relative to σ_max (`MATH.md` §20).
pub const TAU_RANK: f64 = 1.0e-12;

/// Множитель ослабления допусков профиля Interactive (`MATH.md` §20, D-011).
/// Loosening factor of the Interactive profile (`MATH.md` §20, D-011).
pub const LOOSE_FACTOR: f64 = 100.0;

/// Защита от деления на машинный ноль (`MATH.md` §20).
/// Guard against division by machine zero (`MATH.md` §20).
pub const EPS_GUARD: f64 = 1.0e-300;

/// Масштаб по умолчанию для невалидных габаритов (пустая модель).
/// Default scale for invalid extents (empty model).
const UNIT_SCALE: f64 = 1.0;

/// Минимальный множитель ослабления: допуски нельзя ужесточать.
/// Minimum loosening factor: tolerances must never tighten.
const MIN_LOOSE: f64 = 1.0;

/// Приводит масштаб к безопасному положительному значению.
/// Clamps the scale to a safe positive value.
fn effective_scale(scale: f64) -> f64 {
    if !scale.is_finite() || scale <= 0.0 {
        return UNIT_SCALE;
    }
    if scale < EPS_GUARD {
        return EPS_GUARD;
    }
    scale
}

/// Набор относительных допусков; абсолютные пороги — через масштаб модели.
/// Set of relative tolerances; absolute thresholds are derived via the model scale.
///
/// # Математика / Math
/// `MATH.md` §1: `ε_lin = τ_lin·s`, `ε_res = τ_res·s`, `ε_ang = τ_ang`,
/// `ε_rank = τ_rank·σ_max`. Проверка сходимости — в немасштабированных величинах.
/// `MATH.md` §1: `ε_lin = τ_lin·s`, `ε_res = τ_res·s`, `ε_ang = τ_ang`,
/// `ε_rank = τ_rank·σ_max`. Convergence is checked in unscaled units.
///
/// # Единицы / Units
/// Поля безразмерные (кроме `angular` — радианы); `s` — во внутренних единицах длины.
/// Fields are dimensionless (except `angular` — radians); `s` is in internal length units.
///
/// # Ошибки / Errors
/// Паник нет: невалидный масштаб заменяется на 1.0.
/// No panics: an invalid scale is replaced by 1.0.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tolerances {
    /// Относительный линейный допуск τ_lin. / Relative linear tolerance τ_lin.
    pub linear: f64,
    /// Угловой допуск, рад (абсолютный). / Angular tolerance, rad (absolute).
    pub angular: f64,
    /// Относительный критерий сходимости. / Relative convergence criterion.
    pub relative: f64,
    /// Относительный допуск невязки. / Relative residual tolerance.
    pub residual: f64,
    /// Порог ранга относительно σ_max. / Rank threshold relative to σ_max.
    pub rank: f64,
}

impl Tolerances {
    /// Базовый (Precise) набор допусков для модели масштаба `scale`.
    /// Base (Precise) tolerance set for a model of scale `scale`.
    ///
    /// # Математика / Math
    /// `MATH.md` §1, §20: поля хранят относительные τ, поэтому не зависят от `s`;
    /// масштаб проверяется и используется в `abs_linear`/`abs_residual`.
    /// `MATH.md` §1, §20: fields store relative τ, hence are independent of `s`;
    /// the scale is validated and used in `abs_linear`/`abs_residual`.
    pub fn for_scale(scale: f64) -> Self {
        let s = effective_scale(scale);
        debug_assert!(s > 0.0, "масштаб положителен / scale is positive");
        Self {
            linear: TAU_LINEAR,
            angular: TAU_ANGULAR,
            relative: TAU_RELATIVE,
            residual: TAU_RESIDUAL,
            rank: TAU_RANK,
        }
    }

    /// Абсолютный линейный допуск: `ε_lin = τ_lin·s`.
    /// Absolute linear tolerance: `ε_lin = τ_lin·s`.
    pub fn abs_linear(&self, scale: f64) -> f64 {
        self.linear * effective_scale(scale)
    }

    /// Абсолютный допуск невязки: `ε_res = τ_res·s`.
    /// Absolute residual tolerance: `ε_res = τ_res·s`.
    pub fn abs_residual(&self, scale: f64) -> f64 {
        self.residual * effective_scale(scale)
    }

    /// Относительный порог ранга `τ_rank` (доля `σ_max`).
    /// The relative rank threshold `τ_rank` (a fraction of `σ_max`).
    ///
    /// # Математика / Math
    /// `MATH.md` §1, §20: `ε_rank = τ_rank·σ_max`; `σ_max` задаёт вызывающий.
    /// `MATH.md` §1, §20: `ε_rank = τ_rank·σ_max`; the caller supplies `σ_max`.
    pub fn rank_threshold(&self) -> f64 {
        self.rank
    }

    /// Профиль Interactive: `linear` и `residual` умножаются на `k ≥ 1`.
    /// Interactive profile: `linear` and `residual` are multiplied by `k ≥ 1`.
    ///
    /// # Математика / Math
    /// `MATH.md` §1, D-011: ослабляются только τ_lin и τ_res; τ_ang, τ_rel, τ_rank
    /// не меняются. Доводка выполняется при отпускании.
    /// `MATH.md` §1, D-011: only τ_lin and τ_res are loosened; τ_ang, τ_rel, τ_rank
    /// stay unchanged. Refinement happens on release.
    pub fn loosened(&self, k: f64) -> Self {
        let f = if k.is_finite() && k > MIN_LOOSE {
            k
        } else {
            MIN_LOOSE
        };
        Self {
            linear: self.linear * f,
            angular: self.angular,
            relative: self.relative,
            residual: self.residual * f,
            rank: self.rank,
        }
    }
}

impl Default for Tolerances {
    /// Базовый набор при единичном масштабе. / Base set at unit scale.
    fn default() -> Self {
        Self::for_scale(UNIT_SCALE)
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Tolerances, EPS_GUARD, LOOSE_FACTOR, TAU_ANGULAR, TAU_LINEAR, TAU_RANK, TAU_RELATIVE,
        TAU_RESIDUAL,
    };
    use proptest::prelude::*;

    #[test]
    fn for_scale_uses_math_constants() {
        let t = Tolerances::for_scale(100.0);
        assert_eq!(t.linear, TAU_LINEAR);
        assert_eq!(t.angular, TAU_ANGULAR);
        assert_eq!(t.relative, TAU_RELATIVE);
        assert_eq!(t.residual, TAU_RESIDUAL);
        assert_eq!(t.rank, TAU_RANK);
    }

    #[test]
    fn abs_linear_scales_with_model() {
        let t = Tolerances::for_scale(1.0);
        let a = t.abs_linear(1.0);
        let b = t.abs_linear(1000.0);
        assert!(b > a);
        assert!((b - 1000.0 * a).abs() <= TAU_RELATIVE * (1.0 + b));
    }

    #[test]
    fn abs_residual_scales_with_model() {
        let t = Tolerances::for_scale(1.0);
        let s = 250.0;
        let expected = TAU_RESIDUAL * s;
        assert!((t.abs_residual(s) - expected).abs() <= TAU_RELATIVE * (1.0 + expected));
    }

    #[test]
    fn invalid_scale_falls_back_to_unit() {
        let t = Tolerances::for_scale(1.0);
        for bad in [0.0f64, -5.0, f64::NAN, f64::INFINITY] {
            assert!((t.abs_linear(bad) - TAU_LINEAR).abs() <= TAU_RELATIVE);
        }
        assert!(t.abs_linear(EPS_GUARD * 0.5) > 0.0);
    }

    #[test]
    fn loosened_multiplies_linear_and_residual_only() {
        let t = Tolerances::for_scale(1.0);
        let l = t.loosened(LOOSE_FACTOR);
        assert!((l.linear - TAU_LINEAR * LOOSE_FACTOR).abs() <= TAU_RELATIVE);
        assert!((l.residual - TAU_RESIDUAL * LOOSE_FACTOR).abs() <= TAU_RELATIVE);
        assert_eq!(l.angular, t.angular);
        assert_eq!(l.relative, t.relative);
        assert_eq!(l.rank, t.rank);
    }

    #[test]
    fn loosened_never_tightens() {
        let t = Tolerances::for_scale(1.0);
        for k in [0.5f64, 0.0, -3.0, f64::NAN, f64::INFINITY] {
            let l = t.loosened(k);
            assert_eq!(l.linear, t.linear);
            assert_eq!(l.residual, t.residual);
        }
    }

    #[test]
    fn default_matches_unit_scale() {
        assert_eq!(Tolerances::default(), Tolerances::for_scale(1.0));
    }

    proptest! {
        #[test]
        fn abs_tolerances_are_monotone_in_scale(a in 1.0e-6f64..1.0e3, b in 1.0e-6f64..1.0e3) {
            let t = Tolerances::for_scale(1.0);
            let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
            prop_assert!(t.abs_linear(lo) <= t.abs_linear(hi));
            prop_assert!(t.abs_residual(lo) <= t.abs_residual(hi));
        }
    }
}
