// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/settings.rs
// Назначение: профили решения и допуски, привязанные к масштабу модели.
// Purpose   : solution profiles and tolerances tied to the model scale.
//
// Математика: MATH.md §1 (ε = τ·s, ослабление Interactive), §20 (LOOSE_FACTOR)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Ослабление: Interactive применяет `Tolerances::loosened(LOOSE_FACTOR)` (§1, D-011).
// Loosening: Interactive applies `Tolerances::loosened(LOOSE_FACTOR)` (§1, D-011).

use ogcs_core::Tolerances;

/// Ослабление допусков в интерактиве. / Tolerance loosening in interactive mode.
/// `MATH.md` §20: `LOOSE_FACTOR = 100`.
pub(crate) const LOOSE_FACTOR: f64 = 100.0;

/// Перезапуски профиля Interactive. / Restarts of the Interactive profile.
/// Параметр профиля (не допуск): интерактив ограничен кадром 16 мс (§19).
/// Profile parameter (not a tolerance): interactive is bounded by a 16 ms frame (§19).
const RESTARTS_INTERACTIVE: u8 = 1;

/// Перезапуски профиля Precise. / Restarts of the Precise profile.
/// Параметр профиля: базовый баланс точности и времени.
/// Profile parameter: the baseline accuracy/time trade-off.
const RESTARTS_PRECISE: u8 = 2;

/// Перезапуски профиля Robust. / Restarts of the Robust profile.
/// Параметр профиля: «базовые допуски + больше перезапусков» (§1).
/// Profile parameter: "base tolerances + more restarts" (§1).
const RESTARTS_ROBUST: u8 = 5;

/// Профиль решения. / Solution profile.
///
/// # Математика / Math
/// `MATH.md` §1: Interactive ослабляет `τ_lin`, `τ_res` множителем `LOOSE_FACTOR`;
/// Precise — базовые значения; Robust — базовые плюс больше перезапусков.
/// `MATH.md` §1: Interactive loosens `τ_lin`, `τ_res` by `LOOSE_FACTOR`; Precise uses
/// the base values; Robust uses the base values plus more restarts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Profile {
    /// Интерактив: быстро, ослабленные допуски. / Interactive: fast, loosened tolerances.
    Interactive,
    /// Точный расчёт. / Precise computation.
    Precise,
    /// Устойчивый расчёт трудных задач. / Robust computation of hard problems.
    Robust,
}

/// Настройки решателя. / Solver settings.
///
/// # Единицы / Units
/// `tolerances` относительны; абсолютные значения вычисляются от масштаба модели.
/// `tolerances` are relative; absolute values are computed from the model scale.
#[derive(Clone)]
pub struct Settings {
    /// Профиль. / Profile.
    pub profile: Profile,
    /// Число потоков; результат от него не зависит (D-016).
    /// Thread count; the result does not depend on it (D-016).
    pub threads: usize,
    /// Базовые допуски профиля. / Base tolerances of the profile.
    pub tolerances: Tolerances,
    /// Разрешена ли гомотопия как последняя ступень.
    /// Whether homotopy is allowed as the last rung.
    pub enable_homotopy: bool,
    /// Проверять ли подпись ветви после решения.
    /// Whether to verify the branch signature after solving.
    pub verify_branches: bool,
    /// Лимит перезапусков блока. / Block restart limit.
    pub max_restarts: u8,
}

impl Default for Settings {
    /// Профиль по умолчанию — точный. / The default profile is the precise one.
    fn default() -> Self {
        Self::precise()
    }
}

impl Settings {
    /// Профиль интерактива. / Interactive profile.
    ///
    /// # Математика / Math
    /// `MATH.md` §1, §19: ослабленные допуски, минимум перезапусков, один поток.
    /// `MATH.md` §1, §19: loosened tolerances, minimal restarts, single thread.
    pub fn interactive() -> Self {
        Self {
            profile: Profile::Interactive,
            threads: 1,
            tolerances: Tolerances::for_scale(1.0),
            enable_homotopy: false,
            verify_branches: true,
            max_restarts: RESTARTS_INTERACTIVE,
        }
    }

    /// Точный профиль. / Precise profile.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: базовые допуски; `MATH.md` §20: `LM_MAX_ITERS = 50`.
    /// `MATH.md` §1: base tolerances; `MATH.md` §20: `LM_MAX_ITERS = 50`.
    pub fn precise() -> Self {
        Self {
            profile: Profile::Precise,
            threads: available_threads(),
            tolerances: Tolerances::for_scale(1.0),
            enable_homotopy: false,
            verify_branches: true,
            max_restarts: RESTARTS_PRECISE,
        }
    }

    /// Устойчивый профиль. / Robust profile.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: базовые допуски и больше перезапусков; гомотопия разрешена (§12.9).
    /// `MATH.md` §1: base tolerances and more restarts; homotopy allowed (§12.9).
    pub fn robust() -> Self {
        Self {
            profile: Profile::Robust,
            threads: available_threads(),
            tolerances: Tolerances::for_scale(1.0),
            enable_homotopy: true,
            verify_branches: true,
            max_restarts: RESTARTS_ROBUST,
        }
    }
}

/// Допуски профиля для масштаба модели. / Profile tolerances for the model scale.
///
/// # Математика / Math
/// `MATH.md` §1: `ε = τ·s`; для Interactive `τ_lin, τ_res` умножаются на `LOOSE_FACTOR`
/// (`Tolerances::loosened`), масштаб `s` не меняется.
/// `MATH.md` §1: `ε = τ·s`; for Interactive `τ_lin, τ_res` are multiplied by `LOOSE_FACTOR`
/// (`Tolerances::loosened`), the scale `s` is unchanged.
pub(crate) fn tolerances_for(s: &Settings, scale: f64) -> Tolerances {
    let base = if scale.is_finite() && scale > 0.0 {
        scale
    } else {
        1.0
    };
    let t = Tolerances::for_scale(base);
    match s.profile {
        Profile::Interactive => t.loosened(LOOSE_FACTOR),
        _ => t,
    }
}

/// Число потоков по умолчанию. / Default thread count.
///
/// # Математика / Math
/// D-016: число потоков влияет только на скорость, не на результат.
/// D-016: the thread count affects speed only, never the result.
fn available_threads() -> usize {
    match std::thread::available_parallelism() {
        Ok(n) => n.get(),
        Err(_) => 1,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interactive_loosens_tolerances() {
        let i = Settings::interactive();
        let p = Settings::precise();
        let ti = tolerances_for(&i, 10.0);
        let tp = tolerances_for(&p, 10.0);
        assert!(ti.abs_residual(10.0) > tp.abs_residual(10.0));
    }

    #[test]
    fn robust_allows_homotopy_and_more_restarts() {
        let r = Settings::robust();
        let p = Settings::precise();
        assert!(r.enable_homotopy);
        assert!(r.max_restarts > p.max_restarts);
        assert!(r.verify_branches);
    }

    #[test]
    fn interactive_is_single_threaded() {
        assert_eq!(Settings::interactive().threads, 1);
    }

    #[test]
    fn non_positive_scale_falls_back_to_unit() {
        let p = Settings::precise();
        let t = tolerances_for(&p, 0.0);
        assert!(t.abs_residual(1.0).is_finite());
    }
}
