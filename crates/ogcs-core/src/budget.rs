// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/budget.rs
// Назначение: бюджеты (дедлайн, лимит итераций) и кооперативная отмена.
// Purpose   : budgets (deadline, iteration limit) and cooperative cancellation.
//
// Математика: MATH.md §19 (интерактив ≤ 16 мс), §20 (LM_MAX_ITERS, BUDGET_CHECK_EVERY)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — alloc.

use crate::error::{Error, Result};
use alloc::sync::Arc;
use core::sync::atomic::{AtomicBool, Ordering};

/// Период проверки бюджета в итеративных циклах (`MATH.md` §20).
/// Budget check period inside iterative loops (`MATH.md` §20).
pub const BUDGET_CHECK_EVERY: u32 = 16;

/// Целевой бюджет кадра интерактива: 16 мс (`MATH.md` §19).
/// Interactive frame budget target: 16 ms (`MATH.md` §19).
pub const INTERACTIVE_BUDGET_US: u64 = 16_000;

/// Лимит итераций профиля Interactive (`MATH.md` §20: LM_MAX_ITERS = 3).
/// Iteration limit of the Interactive profile (`MATH.md` §20: LM_MAX_ITERS = 3).
const INTERACTIVE_MAX_ITERS: u32 = 3;

/// Лимит итераций профиля Precise (`MATH.md` §20: LM_MAX_ITERS = 50).
/// Iteration limit of the Precise profile (`MATH.md` §20: LM_MAX_ITERS = 50).
const PRECISE_MAX_ITERS: u32 = 50;

/// Остаток при отсутствии дедлайна — не ограничен.
/// Remaining time without a deadline — unbounded.
const UNBOUNDED_REMAINING_US: u64 = u64::MAX;

/// Источник монотонного времени в микросекундах (абстракция ради `no_std`).
/// Source of monotonic time in microseconds (abstraction for `no_std`).
///
/// # Единицы / Units
/// Микросекунды от произвольной фиксированной эпохи.
/// Microseconds since an arbitrary fixed epoch.
pub trait Clock {
    /// Текущее монотонное время, мкс. / Current monotonic time, µs.
    fn now_micros(&self) -> u64;
}

/// Бюджет операции: дедлайн, лимит итераций, совещательный лимит памяти.
/// Operation budget: deadline, iteration limit, advisory memory limit.
///
/// # Единицы / Units
/// `deadline_us` — абсолютные мкс того же `Clock`, что и в `check`.
/// `deadline_us` — absolute µs of the same `Clock` used in `check`.
///
/// # Ошибки / Errors
/// `Error::BudgetExceeded` при исчерпании итераций или дедлайна.
/// `Error::BudgetExceeded` when iterations or the deadline are exhausted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Budget {
    /// Абсолютный дедлайн, мкс; `None` — без дедлайна.
    /// Absolute deadline, µs; `None` means no deadline.
    pub deadline_us: Option<u64>,
    /// Максимум итераций (0 — немедленное исчерпание).
    /// Maximum iterations (0 means immediate exhaustion).
    pub max_iters: u32,
    /// Совещательный лимит памяти, байт; проверяется потребителем.
    /// Advisory memory limit, bytes; enforced by the consumer.
    pub max_memory: usize,
}

impl Budget {
    /// Профиль интерактива: 3 итерации; дедлайн выставляет вызывающий как
    /// `clock.now_micros() + INTERACTIVE_BUDGET_US`.
    /// Interactive profile: 3 iterations; the caller sets the deadline as
    /// `clock.now_micros() + INTERACTIVE_BUDGET_US`.
    pub fn interactive() -> Self {
        Self {
            deadline_us: None,
            max_iters: INTERACTIVE_MAX_ITERS,
            max_memory: usize::MAX,
        }
    }

    /// Профиль точного решения: 50 итераций, без дедлайна.
    /// Precise profile: 50 iterations, no deadline.
    pub fn precise() -> Self {
        Self {
            deadline_us: None,
            max_iters: PRECISE_MAX_ITERS,
            max_memory: usize::MAX,
        }
    }

    /// Проверяет бюджет; вызывать каждые `BUDGET_CHECK_EVERY` итераций.
    /// Checks the budget; call every `BUDGET_CHECK_EVERY` iterations.
    ///
    /// # Ошибки / Errors
    /// `Error::BudgetExceeded` — `iters >= max_iters` или дедлайн достигнут.
    /// `Error::BudgetExceeded` — `iters >= max_iters` or the deadline is reached.
    pub fn check(&self, clock: &dyn Clock, iters: u32) -> Result<()> {
        if iters >= self.max_iters {
            return Err(Error::BudgetExceeded);
        }
        if let Some(deadline) = self.deadline_us {
            if clock.now_micros() >= deadline {
                return Err(Error::BudgetExceeded);
            }
        }
        Ok(())
    }

    /// Остаток до дедлайна, мкс (0 после дедлайна, `u64::MAX` без дедлайна).
    /// Time left until the deadline, µs (0 past it, `u64::MAX` without one).
    pub fn remaining_us(&self, clock: &dyn Clock) -> u64 {
        match self.deadline_us {
            Some(deadline) => deadline.saturating_sub(clock.now_micros()),
            None => UNBOUNDED_REMAINING_US,
        }
    }
}

/// Токен кооперативной отмены: разделяемый атомарный флаг.
/// Cooperative cancellation token: a shared atomic flag.
///
/// # Потоки / Threads
/// `Send + Sync`; отмена видна всем держателям клона.
/// `Send + Sync`; cancellation is visible to every clone holder.
///
/// # Ошибки / Errors
/// Потребители возвращают `Error::Cancelled` при `is_cancelled()`.
/// Consumers return `Error::Cancelled` when `is_cancelled()`.
#[derive(Debug, Clone, Default)]
pub struct CancellationToken(Arc<AtomicBool>);

impl CancellationToken {
    /// Новый неотменённый токен. / A new, non-cancelled token.
    pub fn new() -> Self {
        Self(Arc::new(AtomicBool::new(false)))
    }

    /// Поднимает флаг отмены для всех держателей общего флага.
    /// Raises the cancellation flag for all holders of the shared flag.
    pub fn cancel(&self) {
        self.0.store(true, Ordering::SeqCst);
    }

    /// Проверяет флаг отмены. / Checks the cancellation flag.
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::SeqCst)
    }

    /// Дочерний токен: разделяет флаг с родителем, поэтому отмена родителя
    /// отменяет потомка (и наоборот — ограничение состава поля контракта).
    /// Child token: shares the parent flag, so cancelling the parent cancels
    /// the child (and vice versa — a limitation of the contract's field layout).
    pub fn child(&self) -> Self {
        Self(Arc::clone(&self.0))
    }
}

#[cfg(test)]
mod tests {
    use super::{Budget, CancellationToken, Clock, BUDGET_CHECK_EVERY, INTERACTIVE_BUDGET_US};
    use crate::error::Error;

    struct FixedClock(u64);

    impl Clock for FixedClock {
        fn now_micros(&self) -> u64 {
            self.0
        }
    }

    #[test]
    fn budget_profiles_match_math_constants() {
        assert_eq!(Budget::interactive().max_iters, 3);
        assert_eq!(Budget::precise().max_iters, 50);
        assert_eq!(BUDGET_CHECK_EVERY, 16);
        assert_eq!(INTERACTIVE_BUDGET_US, 16_000);
    }

    #[test]
    fn budget_deadline_reached_returns_exceeded() {
        let b = Budget {
            deadline_us: Some(100),
            max_iters: 100,
            max_memory: usize::MAX,
        };
        assert!(b.check(&FixedClock(99), 0).is_ok());
        assert!(matches!(
            b.check(&FixedClock(100), 0),
            Err(Error::BudgetExceeded)
        ));
    }

    #[test]
    fn budget_iteration_limit_returns_exceeded() {
        let b = Budget {
            deadline_us: None,
            max_iters: 3,
            max_memory: usize::MAX,
        };
        assert!(b.check(&FixedClock(0), 2).is_ok());
        assert!(matches!(
            b.check(&FixedClock(0), 3),
            Err(Error::BudgetExceeded)
        ));
    }

    #[test]
    fn budget_zero_iters_limit_is_immediately_exceeded() {
        let b = Budget {
            deadline_us: None,
            max_iters: 0,
            max_memory: usize::MAX,
        };
        assert!(matches!(
            b.check(&FixedClock(0), 0),
            Err(Error::BudgetExceeded)
        ));
    }

    #[test]
    fn budget_remaining_saturates_past_deadline() {
        let b = Budget {
            deadline_us: Some(100),
            max_iters: 10,
            max_memory: usize::MAX,
        };
        assert_eq!(b.remaining_us(&FixedClock(40)), 60);
        assert_eq!(b.remaining_us(&FixedClock(400)), 0);
    }

    #[test]
    fn budget_remaining_without_deadline_is_unbounded() {
        assert_eq!(Budget::precise().remaining_us(&FixedClock(1)), u64::MAX);
    }

    #[test]
    fn token_default_is_not_cancelled() {
        let t = CancellationToken::default();
        assert!(!t.is_cancelled());
        let n = CancellationToken::new();
        assert!(!n.is_cancelled());
    }

    #[test]
    fn token_cancel_propagates_to_child_and_clone() {
        let parent = CancellationToken::new();
        let child = parent.child();
        let clone = parent.clone();
        parent.cancel();
        assert!(child.is_cancelled());
        assert!(clone.is_cancelled());
    }

    #[test]
    fn token_is_send_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<CancellationToken>();
    }
}
