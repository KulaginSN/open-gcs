// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/error.rs
// Назначение: единственный тип ошибок проекта и коды для FFI.
// Purpose   : the project's single error type and FFI codes.
//
// Математика: MATH.md — (ошибки, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — alloc, thiserror.

use crate::id::{EntityId, ParamId};
use alloc::vec::Vec;

/// Типизированная ошибка решателя; паник в библиотечном коде нет.
/// Typed solver error; the library code never panics.
///
/// # Единицы / Units
/// Сообщения безразмерные; числа не форматируются с единицами.
/// Messages are dimensionless; numbers carry no units.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// Некорректная модель: типы, арность, NaN во входе.
    /// Invalid model: types, arity, NaN in the input.
    #[error("invalid model: {0}")]
    InvalidModel(&'static str),
    /// Висячая ссылка на удалённую сущность. / Dangling reference to a removed entity.
    #[error("dangling ref {entity:?}")]
    DanglingRef {
        /// Ссылка, которая не разрешилась. / The reference that failed to resolve.
        entity: EntityId,
    },
    /// Несовпадение размерностей (мм + град). / Dimension mismatch (mm + deg).
    #[error("unit mismatch")]
    UnitMismatch,
    /// Исчерпан дедлайн или лимит итераций. / Deadline or iteration limit exhausted.
    #[error("budget exceeded")]
    BudgetExceeded,
    /// Получен сигнал отмены. / A cancellation signal was received.
    #[error("cancelled")]
    Cancelled,
    /// Численный отказ в блоке. / Numerical failure inside a block.
    #[error("numerical failure in block {block}: {reason}")]
    Numerical {
        /// Идентификатор блока. / Block identifier.
        block: u32,
        /// Причина отказа. / Failure reason.
        reason: &'static str,
    },
    /// Цикл в параметрах-выражениях. / Cycle in parameter expressions.
    #[error("expression cycle: {0:?}")]
    ExprCycle(Vec<ParamId>),
}

/// Результат с единым типом ошибки проекта.
/// Result with the project's single error type.
pub type Result<T> = core::result::Result<T, Error>;

/// Код ошибки для C ABI (устойчивые значения).
/// Error code for the C ABI (stable values).
#[repr(i32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ErrorCode {
    /// Успех. / Success.
    Ok = 0,
    /// Некорректная модель или ссылки. / Invalid model or references.
    InvalidModel = 1,
    /// Численный отказ. / Numerical failure.
    Numerical = 2,
    /// Исчерпан бюджет либо отмена. / Budget exhausted or cancelled.
    Timeout = 3,
    /// Паника перехвачена на границе FFI. / A panic caught at the FFI boundary.
    Panic = 99,
}

impl Error {
    /// Отображает ошибку в код FFI (отдельных кодов отмены/размерностей нет).
    /// Maps the error to an FFI code (no dedicated cancellation/unit codes).
    pub fn code(&self) -> ErrorCode {
        match self {
            Self::InvalidModel(_)
            | Self::DanglingRef { .. }
            | Self::UnitMismatch
            | Self::ExprCycle(_) => ErrorCode::InvalidModel,
            Self::Numerical { .. } => ErrorCode::Numerical,
            Self::BudgetExceeded | Self::Cancelled => ErrorCode::Timeout,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Error, ErrorCode, Result};
    use crate::id::{EntityId, Id, ParamId};
    use alloc::format;
    use alloc::vec;

    #[test]
    fn error_code_maps_model_variants() {
        assert_eq!(Error::InvalidModel("nan").code(), ErrorCode::InvalidModel);
        assert_eq!(
            Error::DanglingRef {
                entity: EntityId::from_raw(1, 1)
            }
            .code(),
            ErrorCode::InvalidModel
        );
        assert_eq!(Error::UnitMismatch.code(), ErrorCode::InvalidModel);
        assert_eq!(
            Error::ExprCycle(vec![ParamId::from_raw(0, 1)]).code(),
            ErrorCode::InvalidModel
        );
    }

    #[test]
    fn error_code_maps_numerical_and_budget_variants() {
        assert_eq!(
            Error::Numerical {
                block: 2,
                reason: "singular"
            }
            .code(),
            ErrorCode::Numerical
        );
        assert_eq!(Error::BudgetExceeded.code(), ErrorCode::Timeout);
        assert_eq!(Error::Cancelled.code(), ErrorCode::Timeout);
    }

    #[test]
    fn error_display_is_non_empty() {
        let all = [
            Error::InvalidModel("arity"),
            Error::DanglingRef {
                entity: EntityId::from_raw(3, 2),
            },
            Error::UnitMismatch,
            Error::BudgetExceeded,
            Error::Cancelled,
            Error::Numerical {
                block: 1,
                reason: "diverged",
            },
            Error::ExprCycle(vec![Id::from_raw(4, 1)]),
        ];
        for e in &all {
            assert!(!format!("{e}").is_empty());
            assert!(!format!("{e:?}").is_empty());
        }
    }

    #[test]
    fn error_display_mentions_reason() {
        let s = format!(
            "{}",
            Error::Numerical {
                block: 7,
                reason: "rank loss"
            }
        );
        assert!(s.contains("7"));
        assert!(s.contains("rank loss"));
    }

    #[test]
    fn result_alias_propagates_error() {
        fn inner() -> Result<u32> {
            Err(Error::Cancelled)
        }
        assert!(matches!(inner(), Err(Error::Cancelled)));
    }

    #[test]
    fn error_is_send_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<Error>();
    }

    #[test]
    fn error_code_discriminants_are_stable() {
        assert_eq!(ErrorCode::Ok as i32, 0);
        assert_eq!(ErrorCode::InvalidModel as i32, 1);
        assert_eq!(ErrorCode::Numerical as i32, 2);
        assert_eq!(ErrorCode::Timeout as i32, 3);
        assert_eq!(ErrorCode::Panic as i32, 99);
    }
}
