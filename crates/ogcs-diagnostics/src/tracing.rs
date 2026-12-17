// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-diagnostics (сквозной, базовый уровень 0)
// Файл   : src/tracing.rs
// Назначение: спаны стадий и блоков; без feature tracing — нулевые заглушки.
// Purpose   : stage and block spans; without feature tracing — no-op stubs.
//
// Математика: MATH.md — (наблюдаемость, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core; tracing под feature.

/// Спан стадии решения. / A solve-stage span.
///
/// При `feature = "tracing"` создаёт `tracing::info_span!`; иначе — no-op.
/// With `feature = "tracing"` creates `tracing::info_span!`; otherwise a no-op.
///
/// # Единицы / Units
/// Имя стадии — статическая строка. / The stage name is a static string.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[cfg(feature = "tracing")]
pub fn stage_span(name: &'static str) -> tracing::Span {
    tracing::info_span!("ogcs.stage", stage = name)
}

/// Спан стадии решения (no-op без feature). / Stage span (no-op without the feature).
#[cfg(not(feature = "tracing"))]
pub fn stage_span(name: &'static str) -> tracing::Span {
    let _ = name;
    tracing::Span::none()
}

/// Спан блока с методом. / A block span with its method.
///
/// При `feature = "tracing"` создаёт `tracing::info_span!`; иначе — no-op.
/// With `feature = "tracing"` creates `tracing::info_span!`; otherwise a no-op.
///
/// # Единицы / Units
/// `id` безразмерный; метод — статическая строка.
/// `id` is dimensionless; the method is a static string.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[cfg(feature = "tracing")]
pub fn block_span(id: u32, method: &'static str) -> tracing::Span {
    tracing::info_span!("ogcs.block", block = id, method = method)
}

/// Спан блока (no-op без feature). / Block span (no-op without the feature).
#[cfg(not(feature = "tracing"))]
pub fn block_span(id: u32, method: &'static str) -> tracing::Span {
    let _ = id;
    let _ = method;
    tracing::Span::none()
}

/// No-op замена крейта `tracing`, чтобы сигнатуры существовали без feature.
/// No-op stand-in for the `tracing` crate so the signatures exist without the feature.
#[cfg(not(feature = "tracing"))]
pub mod noop {
    /// Нулевой спан. / A no-op span.
    ///
    /// # Единицы / Units
    /// Не применимо. / Not applicable.
    ///
    /// # Ошибки / Errors
    /// Паник нет. / No panics.
    #[derive(Clone, Debug, Default)]
    pub struct Span;

    /// Нулевой guard входа в спан. / A no-op span-enter guard.
    ///
    /// # Единицы / Units
    /// Не применимо. / Not applicable.
    #[derive(Clone, Copy, Debug, Default)]
    pub struct Entered;

    impl Span {
        /// Возвращает нулевой спан. / Returns a no-op span.
        pub fn none() -> Self {
            Self
        }

        /// Возвращает текущий нулевой спан. / Returns the current no-op span.
        pub fn current() -> Self {
            Self
        }

        /// Всегда `true`. / Always `true`.
        pub fn is_none(&self) -> bool {
            true
        }

        /// Выполняет замыкание без трассировки. / Runs the closure without tracing.
        pub fn in_scope<F, R>(&self, f: F) -> R
        where
            F: FnOnce() -> R,
        {
            f()
        }

        /// Возвращает нулевой guard. / Returns a no-op guard.
        pub fn enter(&self) -> Entered {
            Entered
        }

        /// Возвращает нулевой guard. / Returns a no-op guard.
        pub fn entered(&self) -> Entered {
            Entered
        }
    }
}

/// Публичный алиас no-op модуля под именем `tracing` (только без feature).
/// Public alias of the no-op module under the name `tracing` (only without the feature).
#[cfg(not(feature = "tracing"))]
pub use noop as tracing;

#[cfg(test)]
mod tests {
    use super::{block_span, stage_span};

    #[test]
    fn stage_span_can_be_created() {
        let _span = stage_span("prepare");
    }

    #[test]
    fn block_span_can_be_created() {
        let _span = block_span(7, "lm");
    }

    #[test]
    fn span_in_scope_runs_closure() {
        let span = stage_span("solve");
        let value = span.in_scope(|| 42);
        assert_eq!(value, 42);
    }

    #[test]
    fn span_enter_guard_can_be_created() {
        let span = block_span(1, "newton");
        let _guard = span.enter();
    }
}
