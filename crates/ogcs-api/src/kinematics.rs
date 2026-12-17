// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/kinematics.rs
// Назначение: API механизмов — приводы и расчёт движения по траектории.
// Purpose   : mechanism API — drivers and motion study along a trajectory.
//
// Математика: MATH.md §17 (подвижность Grübler–Kutzbach, скорости J q̇ + F_t = 0,
//             особые положения), §12.6 (min-norm при недоопределённости)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: ogcs_kinematics::Mechanism::{new(&Model), add_driver(ConstraintId, MotionLaw),
//            run(&mut Model, &mut Engine, MotionStudy)}. Механизм владеет своим состоянием
//            и получает модель/решатель на вызов — без конфликта заимствований.
// Assumption: the listed Mechanism API. The mechanism owns its state and receives the
//             model/engine per call, avoiding a borrow conflict.

use ogcs_core::Result;
use ogcs_kinematics::{Mechanism, MotionLaw, MotionStudy, Trajectory};

use crate::handles::ConstraintHandle;
use crate::session::Session;

/// Дескриптор механизма сессии. / A handle of the session mechanism.
///
/// # Математика / Math
/// `MATH.md` §17: подвижность проверяется формулой и численным рангом якобиана;
/// привод задаёт закон изменения размера ограничения.
/// `MATH.md` §17: mobility is checked by the formula and the numerical Jacobian rank;
/// a driver defines the law of a constraint dimension.
///
/// # Единицы / Units
/// Законы привода — во внутренних безразмерных единицах; время — секунды.
/// Driver laws use internal dimensionless units; time is in seconds.
///
/// # Ошибки / Errors
/// `InvalidModel` — привод не совместим с механизмом; `Numerical` — особое положение.
/// `InvalidModel` — the driver is incompatible with the mechanism; `Numerical` — a singularity.
pub struct MechanismHandle<'a> {
    /// Сессия-владелец. / The owning session.
    session: &'a mut Session,
    /// Состояние механизма. / The mechanism state.
    mech: Mechanism,
}

impl Session {
    /// Построение механизма по текущей модели.
    /// Building a mechanism from the current model.
    ///
    /// # Математика / Math
    /// `MATH.md` §17: анализ подвижности выполняется на снимке модели.
    /// `MATH.md` §17: the mobility analysis is performed on a model snapshot.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — модель не описывает механизм. / `InvalidModel` — the model describes no mechanism.
    pub fn mechanism(&mut self) -> Result<MechanismHandle<'_>> {
        let mech = Mechanism::new(self.model())?;
        Ok(MechanismHandle {
            session: self,
            mech,
        })
    }
}

impl<'a> MechanismHandle<'a> {
    /// Добавление привода на ограничение. / Adding a driver to a constraint.
    ///
    /// # Математика / Math
    /// `MATH.md` §17: привод добавляет уравнение `d(t)` и снимает одну DOF.
    /// `MATH.md` §17: a driver adds the equation `d(t)` and removes one DOF.
    ///
    /// # Единицы / Units
    /// Закон — во внутренних единицах ограничения. / The law uses the constraint's internal units.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: несовместимость проявится в `run`.
    /// No errors: an incompatibility surfaces in `run`.
    pub fn add_driver(&mut self, c: ConstraintHandle, law: MotionLaw) {
        self.mech.add_driver(c.0, law);
    }

    /// Расчёт движения по заданному исследованию.
    /// Running the motion study.
    ///
    /// # Математика / Math
    /// `MATH.md` §17: скорости `q̇ = −J⁺ F_t` (min-norm), особое положение — падение ранга.
    /// `MATH.md` §17: velocities `q̇ = −J⁺ F_t` (min-norm), a singularity is a rank drop.
    ///
    /// # Единицы / Units
    /// Траектория — во внутренних единицах, время в секундах.
    /// The trajectory uses internal units, time in seconds.
    ///
    /// # Ошибки / Errors
    /// `Numerical` — мёртвая точка или отказ решателя; `BudgetExceeded`/`Cancelled` — из решателя.
    /// `Numerical` — a dead point or solver failure; `BudgetExceeded`/`Cancelled` — from the solver.
    pub fn run(&mut self, study: MotionStudy) -> Result<Trajectory> {
        let (m, e) = self.session.parts_mut();
        let t = self.mech.run(m, e, study)?;
        self.session.dispatch_events();
        Ok(t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_solver::Settings;

    #[test]
    fn mechanism_is_constructible_on_an_empty_model() {
        let mut s = Session::new(Settings::default());
        assert!(s.mechanism().is_ok());
    }

    #[test]
    fn mechanism_can_be_rebuilt_after_a_transaction() {
        let mut s = Session::new(Settings::default());
        {
            let tx = s.begin();
            assert!(tx.commit().is_ok());
        }
        assert!(s.mechanism().is_ok());
    }
}
