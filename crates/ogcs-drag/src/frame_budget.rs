// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/frame_budget.rs
// Назначение: бюджет кадра и лучший частичный шаг при его исчерпании.
// Purpose   : frame budget and the best partial step when it is exhausted.
//
// Математика: MATH.md §19 (≤16 мс на кадр, 1–3 итерации), §20 (LM_MAX_ITERS = 50/3),
//             §12.12 (лучший частичный шаг со статусом Timeout)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{Budget, Clock, SolveStatus};
use ogcs_numeric::SolveStats;

use crate::session::DragFrame;

/// Микросекунд в секунде. / Microseconds per second.
/// Определение единицы времени, не допуск. / Time unit definition, not a tolerance.
const MICROS_PER_SECOND: u64 = 1_000_000;

/// Частота кадров по умолчанию. / Default frame rate.
/// `MATH.md` §19: интерактив ≤ 16 мс на кадр ≈ 60 кадров/с.
/// `MATH.md` §19: interactive ≤ 16 ms per frame ≈ 60 frames/s.
const DEFAULT_FPS: u32 = 60;

/// Лимит итераций в кадре. / Iteration limit inside a frame.
/// `MATH.md` §20: `LM_MAX_ITERS = 3` для Interactive.
/// `MATH.md` §20: `LM_MAX_ITERS = 3` for Interactive.
const LM_MAX_ITERS_INTERACTIVE: u32 = 3;

/// Бюджет одного кадра. / Budget of a single frame.
///
/// # Математика / Math
/// `MATH.md` §19: кадр ≤ 16 мс; `MATH.md` §20: не более трёх итераций LM.
/// `MATH.md` §19: a frame ≤ 16 ms; `MATH.md` §20: at most three LM iterations.
///
/// # Единицы / Units
/// `micros` — микросекунды. / `micros` are microseconds.
pub struct FrameBudget {
    /// Длительность кадра в микросекундах. / Frame duration in microseconds.
    pub micros: u64,
}

impl FrameBudget {
    /// Бюджет по частоте кадров. / Budget from the frame rate.
    ///
    /// # Математика / Math
    /// `micros = 1e6 / fps`; при `fps = 0` берётся `DEFAULT_FPS`.
    /// `micros = 1e6 / fps`; for `fps = 0` the `DEFAULT_FPS` is used.
    ///
    /// # Единицы / Units
    /// Микросекунды. / Microseconds.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает. / Returns no errors.
    pub fn for_fps(fps: u32) -> Self {
        let f = if fps == 0 { DEFAULT_FPS } else { fps };
        Self {
            micros: MICROS_PER_SECOND / u64::from(f),
        }
    }

    /// Преобразовать в бюджет решателя. / Convert into a solver budget.
    ///
    /// # Математика / Math
    /// Дедлайн = `clock.now_micros() + micros` (время только через `Clock`, D-016);
    /// лимит итераций — `LM_MAX_ITERS_INTERACTIVE`.
    /// Deadline = `clock.now_micros() + micros` (time only via `Clock`, D-016);
    /// the iteration limit is `LM_MAX_ITERS_INTERACTIVE`.
    ///
    /// # Единицы / Units
    /// Микросекунды. / Microseconds.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает. / Returns no errors.
    pub fn to_budget(&self, clock: &dyn Clock) -> Budget {
        Budget {
            deadline_us: Some(clock.now_micros().saturating_add(self.micros)),
            max_iters: LM_MAX_ITERS_INTERACTIVE,
            max_memory: usize::MAX,
        }
    }

    /// Лучший частичный шаг кадра. / The best partial step of a frame.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.12: при исчерпании бюджета возвращается лучший шаг, а не мусор;
    /// `exact` истинно только при полной сходимости.
    /// `MATH.md` §12.12: on budget exhaustion the best step is returned, not garbage;
    /// `exact` is true only on full convergence.
    ///
    /// # Единицы / Units
    /// `residual` — немасштабированная невязка. / `residual` is unscaled.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает. / Returns no errors.
    ///
    /// # Сложность / Complexity
    /// O(n): копия состояния обязательна по контракту `DragFrame`.
    /// O(n): the state copy is required by the `DragFrame` contract.
    pub fn best_partial(&self, stats: &SolveStats, x: &[f64]) -> DragFrame {
        DragFrame {
            x: x.to_vec(),
            residual: stats.residual_norm,
            exact: matches!(stats.status, SolveStatus::Solved),
            status: stats.status,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct FixedClock(u64);

    impl Clock for FixedClock {
        fn now_micros(&self) -> u64 {
            self.0
        }
    }

    #[test]
    fn sixty_fps_matches_frame_target() {
        let b = FrameBudget::for_fps(60);
        assert!(b.micros <= 16_700);
        assert!(b.micros >= 16_000);
    }

    #[test]
    fn zero_fps_falls_back_to_default() {
        assert_eq!(
            FrameBudget::for_fps(0).micros,
            FrameBudget::for_fps(60).micros
        );
    }

    #[test]
    fn budget_deadline_uses_clock() {
        let c = FixedClock(1_000);
        let b = FrameBudget::for_fps(60).to_budget(&c);
        assert_eq!(b.deadline_us, Some(1_000 + FrameBudget::for_fps(60).micros));
        assert_eq!(b.max_iters, 3);
    }

    #[test]
    fn timeout_frame_is_not_exact() {
        let mut s = SolveStats::default();
        s.status = SolveStatus::Timeout;
        s.residual_norm = 0.5;
        let f = FrameBudget::for_fps(60).best_partial(&s, &[1.0, 2.0]);
        assert!(!f.exact);
        assert_eq!(f.x, vec![1.0, 2.0]);
        assert_eq!(f.residual, 0.5);
    }

    #[test]
    fn solved_frame_is_exact() {
        let mut s = SolveStats::default();
        s.status = SolveStatus::Solved;
        s.residual_norm = 0.0;
        let f = FrameBudget::for_fps(60).best_partial(&s, &[0.0]);
        assert!(f.exact);
    }
}
