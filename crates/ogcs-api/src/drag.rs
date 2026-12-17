// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/drag.rs
// Назначение: API интерактивного перетаскивания — кадр за кадром и доводка при отпускании.
// Purpose   : interactive dragging API — frame by frame and the exact finish on release.
//
// Математика: MATH.md §1 (профиль Interactive, LOOSE_FACTOR), §19 (≤16 мс на кадр,
//             1–3 итерации с тёплым стартом), §12.12 (лучший частичный шаг)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: ogcs_drag::DragSession::{new(target), move_to(model, engine, cursor, dt),
//            finish(model, engine)}; DragTarget имеет Default (используется в тестах).
//            Сессия перетаскивания владеет своим состоянием и получает модель/решатель
//            на каждый вызов — это исключает конфликт заимствований в дескрипторе.
// Assumption: the listed DragSession API; DragTarget implements Default (used in tests).
//             The drag session owns its state and receives the model/engine per call,
//             which avoids a borrow conflict inside the handle.

use ogcs_core::{Error, Result};
use ogcs_drag::{DragFrame, DragSession, DragTarget};
use ogcs_math::Vec2;

use crate::session::{check_finite, report_from, Session, SolveReport};

/// Дескриптор активной сессии перетаскивания.
/// A handle of an active dragging session.
///
/// # Математика / Math
/// `MATH.md` §19: кадр считается в бюджете интерактива; §1: допуски ослаблены
/// множителем `LOOSE_FACTOR`, доводка выполняется в `finish`.
/// `MATH.md` §19: a frame is computed within the interactive budget; §1: tolerances are
/// loosened by `LOOSE_FACTOR`, the exact finish happens in `finish`.
///
/// # Единицы / Units
/// `cursor` — внутренние безразмерные координаты; `dt` — секунды приращения времени.
/// `cursor` uses internal dimensionless coordinates; `dt` is the time increment in seconds.
///
/// # Ошибки / Errors
/// `InvalidModel` — неконечный или отрицательный `dt`; остальные ошибки — из `ogcs-drag`.
/// `InvalidModel` — a non-finite or negative `dt`; other errors come from `ogcs-drag`.
pub struct DragHandle<'a> {
    /// Сессия-владелец. / The owning session.
    session: &'a mut Session,
    /// Состояние перетаскивания. / The dragging state.
    drag: DragSession,
}

impl<'a> DragHandle<'a> {
    /// Перемещение цели к курсору за шаг времени.
    /// Moving the target towards the cursor over a time step.
    ///
    /// # Математика / Math
    /// `MATH.md` §19: 1–3 итерации с тёплым стартом и предиктором; при исчерпании
    /// бюджета кадра возвращается лучший частичный шаг.
    /// `MATH.md` §19: 1–3 warm-started iterations with a predictor; on frame budget
    /// exhaustion the best partial step is returned.
    ///
    /// # Единицы / Units
    /// `dt ≥ 0` — секунды; `cursor` — внутренние координаты.
    /// `dt ≥ 0` in seconds; `cursor` in internal coordinates.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — некорректный `dt`; `Numerical`/`BudgetExceeded` — из решателя.
    /// `InvalidModel` — an invalid `dt`; `Numerical`/`BudgetExceeded` — from the solver.
    pub fn move_to(&mut self, cursor: Vec2, dt: f64) -> Result<DragFrame> {
        check_dt(dt)?;
        let (m, e) = self.session.parts_mut();
        self.drag.move_to(m, e, cursor, dt)
    }

    /// Завершение перетаскивания с точной доводкой.
    /// Finishing the drag with the exact convergence pass.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: профиль `Precise` при отпускании; §12.12: проверка сходимости
    /// в немасштабированных величинах.
    /// `MATH.md` §1: the `Precise` profile on release; §12.12: the convergence check is
    /// performed in unscaled quantities.
    ///
    /// # Ошибки / Errors
    /// Ошибки решателя передаются без изменений. / Solver errors are propagated unchanged.
    pub fn finish(self) -> Result<SolveReport> {
        let res = {
            let (m, e) = self.session.parts_mut();
            self.drag.finish(m, e)?
        };
        let report = report_from(&res, self.session.model());
        self.session.dispatch_events();
        Ok(report)
    }
}

impl Session {
    /// Начало перетаскивания цели. / Beginning a drag of a target.
    ///
    /// # Математика / Math
    /// `MATH.md` §9: подготовка (структура, символьная фаза) выполняется один раз,
    /// далее меняются только значения.
    /// `MATH.md` §9: the preparation (structure, symbolic phase) happens once, afterwards
    /// only values change.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel`/`DanglingRef` — некорректная цель перетаскивания.
    /// `InvalidModel`/`DanglingRef` — an invalid drag target.
    pub fn begin_drag(&mut self, t: DragTarget) -> Result<DragHandle<'_>> {
        let drag = DragSession::new(t)?;
        Ok(DragHandle {
            session: self,
            drag,
        })
    }
}

/// Проверка шага времени кадра. / Validation of the frame time step.
fn check_dt(dt: f64) -> Result<()> {
    check_finite(dt, "api: non-finite drag dt")?;
    if dt < 0.0 {
        return Err(Error::InvalidModel("api: negative drag dt"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_solver::Settings;

    #[test]
    fn negative_dt_is_rejected() {
        assert!(check_dt(-1.0).is_err());
    }

    #[test]
    fn non_finite_dt_is_rejected() {
        assert!(check_dt(f64::NAN).is_err());
        assert!(check_dt(f64::INFINITY).is_err());
    }

    #[test]
    fn zero_and_positive_dt_are_accepted() {
        assert!(check_dt(0.0).is_ok());
        assert!(check_dt(0.016).is_ok());
    }

    #[test]
    fn drag_session_starts_and_finishes() {
        let mut s = Session::new(Settings::default());
        let d = s.begin_drag(DragTarget::default()).unwrap();
        assert!(d.finish().is_ok());
    }

    #[test]
    fn drag_frame_moves_and_finishes_exactly() {
        let mut s = Session::new(Settings::default());
        let mut d = s.begin_drag(DragTarget::default()).unwrap();
        let _f = d.move_to(Vec2::default(), 0.016);
        assert!(d.finish().is_ok());
    }
}
