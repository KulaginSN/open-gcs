// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/callbacks.rs
// Назначение: колбэки прогресса, событий модели и отмены для встраивающей САПР.
// Purpose   : progress, model event and cancellation callbacks for the embedding CAD.
//
// Математика: MATH.md §19 (бюджеты интерактива), §12.12 (бесконечные итерации)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_model::ModelEvent;

/// Прогресс длительной операции. / Progress of a long-running operation.
///
/// # Математика / Math
/// `MATH.md` §19: интерактив ≤ 16 мс на кадр; прогресс позволяет отдать управление UI.
/// `MATH.md` §19: interactive ≤ 16 ms per frame; progress lets the UI stay responsive.
///
/// # Единицы / Units
/// `done` и `total` — безразмерные счётчики шагов. / `done` and `total` are dimensionless step counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Progress {
    /// Имя стадии конвейера (статическая строка). / Pipeline stage name (a static string).
    pub stage: &'static str,
    /// Выполнено шагов. / Steps completed.
    pub done: usize,
    /// Всего шагов; 0 — неизвестно. / Total steps; 0 means unknown.
    pub total: usize,
}

/// Колбэки встраивающей стороны. / Callbacks of the embedding side.
///
/// # Математика / Math
/// `MATH.md` §12.12: отмена и бюджет останавливают итерации; лучший частичный шаг
/// возвращается решателем.
/// `MATH.md` §12.12: cancellation and budget stop the iterations; the solver returns the
/// best partial step.
///
/// # Единицы / Units
/// См. `Progress`. / See `Progress`.
///
/// # Ошибки / Errors
/// Ошибок нет: отмена выражается булевым ответом, а не ошибкой.
/// No errors: cancellation is expressed by a boolean answer, not by an error.
pub trait Callbacks {
    /// Уведомление о прогрессе. / A progress notification.
    fn on_progress(&mut self, p: Progress);
    /// Уведомление о событии модели. / A model event notification.
    fn on_event(&mut self, e: &ModelEvent);
    /// Запрос отмены: `true` — остановить операцию. / Cancellation request: `true` stops the operation.
    fn should_cancel(&self) -> bool;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Default)]
    struct Sink {
        last: Option<Progress>,
        events: usize,
        cancel: bool,
    }

    impl Callbacks for Sink {
        fn on_progress(&mut self, p: Progress) {
            self.last = Some(p);
        }
        fn on_event(&mut self, _e: &ModelEvent) {
            self.events = self.events.saturating_add(1);
        }
        fn should_cancel(&self) -> bool {
            self.cancel
        }
    }

    #[test]
    fn progress_is_delivered_verbatim() {
        let mut s = Sink::default();
        let p = Progress {
            stage: "solve",
            done: 3,
            total: 9,
        };
        s.on_progress(p);
        assert_eq!(s.last, Some(p));
    }

    #[test]
    fn cancellation_flag_is_readable() {
        let mut s = Sink::default();
        assert!(!s.should_cancel());
        s.cancel = true;
        assert!(s.should_cancel());
    }

    #[test]
    fn unknown_total_is_zero() {
        let p = Progress {
            stage: "prepare",
            done: 0,
            total: 0,
        };
        assert_eq!(p.total, 0);
    }
}
