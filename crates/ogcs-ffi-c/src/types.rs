// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-ffi-c (уровень 8)
// Файл   : src/types.rs
// Назначение: #[repr(C)] структуры конфигурации и результата, коды ошибок, сессия.
// Purpose   : #[repr(C)] config/result structures, error codes, opaque session.
//
// Математика: MATH.md §20 (TAU_LINEAR), §1 (допуски относительны масштабу)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_api::Session;

/// Допуск по умолчанию. / Default tolerance.
/// `MATH.md` §20: `TAU_LINEAR = 1e-10` — относительный линейный допуск.
/// `MATH.md` §20: `TAU_LINEAR = 1e-10` — the relative linear tolerance.
const DEFAULT_LINEAR_TOL: f64 = 1e-10;

/// Число потоков по умолчанию. / Default thread count.
/// D-016: результат не зависит от числа потоков; один поток — базовый режим.
/// D-016: the result does not depend on the thread count; one thread is the baseline.
const DEFAULT_THREADS: u32 = 1;

/// Код профиля Interactive. / Interactive profile code.
/// Порядок соответствует `ogcs_solver::Profile`. / Order matches `ogcs_solver::Profile`.
pub(crate) const PROFILE_INTERACTIVE: u8 = 0;

/// Код профиля Precise. / Precise profile code.
pub(crate) const PROFILE_PRECISE: u8 = 1;

/// Код профиля Robust. / Robust profile code.
pub(crate) const PROFILE_ROBUST: u8 = 2;

/// Профиль по умолчанию. / Default profile.
const DEFAULT_PROFILE: u8 = PROFILE_PRECISE;

/// Статус «решено». / Status "solved".
pub(crate) const STATUS_SOLVED: i32 = 0;

/// Статус «решено частично». / Status "partially solved".
pub(crate) const STATUS_PARTIAL: i32 = 1;

/// Статус «бюджет исчерпан». / Status "budget exhausted".
pub(crate) const STATUS_TIMEOUT: i32 = 2;

/// Статус «отказ». / Status "failed".
pub(crate) const STATUS_FAILED: i32 = 3;

/// Конфигурация сессии для C. / Session configuration for C.
///
/// # Математика / Math
/// `MATH.md` §1: `linear_tol` — относительный линейный допуск `τ_lin`;
/// абсолютный допуск вычисляется как `τ_lin · s` по масштабу модели.
/// `MATH.md` §1: `linear_tol` is the relative linear tolerance `τ_lin`; the absolute
/// tolerance is `τ_lin · s` using the model scale.
///
/// # Единицы / Units
/// Безразмерный допуск; координаты на границе конвертирует вызывающий.
/// Dimensionless tolerance; the caller converts coordinates at the boundary.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct OgcsConfig {
    /// Число потоков; 0 трактуется как 1. / Thread count; 0 is treated as 1.
    pub threads: u32,
    /// Профиль: 0 Interactive, 1 Precise, 2 Robust.
    /// Profile: 0 Interactive, 1 Precise, 2 Robust.
    pub profile: u8,
    /// Относительный линейный допуск. / Relative linear tolerance.
    pub linear_tol: f64,
}

impl Default for OgcsConfig {
    /// Конфигурация по умолчанию: один поток, Precise, `TAU_LINEAR`.
    /// Default configuration: one thread, Precise, `TAU_LINEAR`.
    fn default() -> Self {
        Self {
            threads: DEFAULT_THREADS,
            profile: DEFAULT_PROFILE,
            linear_tol: DEFAULT_LINEAR_TOL,
        }
    }
}

/// Результат решения для C. / Solution result for C.
///
/// # Математика / Math
/// `MATH.md` §1: `max_residual` — немасштабированная невязка;
/// `MATH.md` §13: `dof` — остаточные степени свободы.
/// `MATH.md` §1: `max_residual` is the unscaled residual; `MATH.md` §13: `dof` is the
/// remaining degrees of freedom.
///
/// # Единицы / Units
/// `max_residual` в единицах длины модели; `dof` — штучное число.
/// `max_residual` is in model length units; `dof` is a count.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct OgcsResult {
    /// Статус: 0 решено, 1 частично, 2 бюджет, 3 отказ.
    /// Status: 0 solved, 1 partial, 2 timeout, 3 failed.
    pub status: i32,
    /// Остаточные DOF; −1 если неизвестны. / Remaining DOF; −1 if unknown.
    pub dof: i32,
    /// Максимальная немасштабированная невязка. / Maximum unscaled residual.
    pub max_residual: f64,
}

impl Default for OgcsResult {
    /// Пустой результат: отказ, DOF неизвестны, невязка нулевая.
    /// Empty result: failed, unknown DOF, zero residual.
    fn default() -> Self {
        Self {
            status: STATUS_FAILED,
            dof: -1,
            max_residual: 0.0,
        }
    }
}

/// Непрозрачная сессия для C. / Opaque session for C.
///
/// # Математика / Math
/// — (обёртка над `ogcs_api::Session`, собственной математики нет).
/// — (a wrapper over `ogcs_api::Session`, no mathematics of its own).
///
/// # Единицы / Units
/// Безразмерные внутри; конверсия на границе API.
/// Dimensionless internally; conversion at the API boundary.
///
/// # Ошибки / Errors
/// Тип ошибок не порождает; ошибки приходят из `ogcs_api`.
/// The type raises no errors; errors come from `ogcs_api`.
pub struct OgcsSession {
    inner: Session,
}

impl OgcsSession {
    /// Обернуть сессию API. / Wrap an API session.
    pub(crate) fn new(inner: Session) -> Self {
        Self { inner }
    }

    /// Изменяемая ссылка на внутреннюю сессию.
    /// Mutable reference to the inner session.
    pub(crate) fn inner_mut(&mut self) -> &mut Session {
        &mut self.inner
    }
}

/// Коды ошибок C ABI. / C ABI error codes.
///
/// # Математика / Math
/// — (отображение типов ошибок `ogcs_core::Error`, ENGINEERING.md A3).
/// — (mapping of `ogcs_core::Error` types, ENGINEERING.md A3).
///
/// # Единицы / Units
/// Безразмерные коды. / Dimensionless codes.
#[repr(i32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OgcsErrorCode {
    /// Успех. / Success.
    Ok = 0,
    /// Некорректная модель или вход. / Invalid model or input.
    InvalidModel = 1,
    /// Численный отказ. / Numerical failure.
    Numerical = 2,
    /// Бюджет исчерпан или отмена. / Budget exhausted or cancellation.
    Timeout = 3,
    /// Перехваченная паника. / A caught panic.
    Panic = 99,
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::mem::{align_of, size_of};

    #[test]
    fn error_code_discriminants_are_fixed() {
        assert_eq!(OgcsErrorCode::Ok as i32, 0);
        assert_eq!(OgcsErrorCode::InvalidModel as i32, 1);
        assert_eq!(OgcsErrorCode::Numerical as i32, 2);
        assert_eq!(OgcsErrorCode::Timeout as i32, 3);
        assert_eq!(OgcsErrorCode::Panic as i32, 99);
    }

    #[test]
    fn config_default_is_precise_single_thread() {
        let c = OgcsConfig::default();
        assert_eq!(c.threads, 1);
        assert_eq!(c.profile, PROFILE_PRECISE);
        assert_eq!(c.linear_tol, 1e-10);
    }

    #[test]
    fn result_default_marks_unknown_dof() {
        let r = OgcsResult::default();
        assert_eq!(r.status, STATUS_FAILED);
        assert_eq!(r.dof, -1);
        assert_eq!(r.max_residual, 0.0);
    }

    #[test]
    fn repr_c_layout_is_stable_on_mainstream_targets() {
        // repr(C): u32 + u8 + выравнивание + f64 = 16 байт.
        // repr(C): u32 + u8 + padding + f64 = 16 bytes.
        assert_eq!(size_of::<OgcsConfig>(), 16);
        assert_eq!(align_of::<OgcsConfig>(), 8);
        assert_eq!(size_of::<OgcsResult>(), 16);
        assert_eq!(align_of::<OgcsResult>(), 8);
    }

    #[test]
    fn profile_codes_are_ordered() {
        assert!(PROFILE_INTERACTIVE < PROFILE_PRECISE);
        assert!(PROFILE_PRECISE < PROFILE_ROBUST);
    }
}
