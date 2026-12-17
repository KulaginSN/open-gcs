// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/queries.rs
// Назначение: запросы к сессии — DOF, статусы, конфликты, движения, значения, объяснения.
// Purpose   : session queries — DOF, statuses, conflicts, motions, values, explanations.
//
// Математика: MATH.md §13 (структурный и численный DOF, DM), §12.12 (немасштабированные
//             невязки), §17 (свободные движения), §4 (значения ограничений)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: Engine::{dof, conflicts, redundant, free_motions, explain, suggestions}
//            принимают &Model; Model::{entity_status, point_position, constraint_value}.
// Assumption: the Engine query methods take &Model; the Model accessors are as listed.

use ogcs_analysis::{ConflictReport, DofReport, Explanation, FreeMotion, Suggestion};
use ogcs_core::EntityStatus;
use ogcs_math::Vec2;

use crate::handles::{ConstraintHandle, EntityHandle, PointHandle};
use crate::session::Session;

impl Session {
    /// Отчёт о степенях свободы модели. / The degrees-of-freedom report of the model.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: структурный DOF = `n_var − |matching|`; численный ранг уточняет
    /// скрытую избыточность.
    /// `MATH.md` §13: structural DOF = `n_var − |matching|`; the numerical rank refines
    /// hidden redundancy.
    ///
    /// # Единицы / Units
    /// Счётчики безразмерны. / The counters are dimensionless.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: запрос только читает модель. / No errors: the query only reads the model.
    pub fn dof(&self) -> DofReport {
        self.engine().dof(self.model())
    }

    /// Статус сущности (решена, изолирована, вырождена и т. п.).
    /// The entity status (solved, isolated, degenerate, etc.).
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: неизвестный дескриптор даёт статус модели по умолчанию.
    /// No errors: an unknown handle yields the model's default status.
    pub fn status(&self, h: EntityHandle) -> EntityStatus {
        self.model().entity_status(h.0)
    }

    /// Список конфликтов (минимальные неудовлетворимые наборы).
    /// The conflict list (minimal unsatisfiable subsets).
    ///
    /// # Математика / Math
    /// `MATH.md` §13: DM-разложение выделяет переопределённую часть; MUS минимален.
    /// `MATH.md` §13: the DM decomposition isolates the over-constrained part; the MUS is minimal.
    pub fn conflicts(&self) -> Vec<ConflictReport> {
        self.engine().conflicts(self.model())
    }

    /// Избыточные ограничения. / Redundant constraints.
    ///
    /// # Математика / Math
    /// `MATH.md` §13–§14: избыточность по рангу и по (2,3)-игре Ламана.
    /// `MATH.md` §13–§14: redundancy by rank and by the Laman (2,3)-game.
    pub fn redundant(&self) -> Vec<ConstraintHandle> {
        self.engine()
            .redundant(self.model())
            .into_iter()
            .map(ConstraintHandle)
            .collect()
    }

    /// Свободные движения недоопределённой части.
    /// Free motions of the under-constrained part.
    ///
    /// # Математика / Math
    /// `MATH.md` §9, §17: направления из нуль-пространства `N = V[:, rank:]`,
    /// ортогональны строкам якобиана.
    /// `MATH.md` §9, §17: directions from the null space `N = V[:, rank:]`,
    /// orthogonal to the Jacobian rows.
    pub fn free_motions(&self) -> Vec<FreeMotion> {
        self.engine().free_motions(self.model())
    }

    /// Текущая позиция точки. / The current position of a point.
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные координаты. / Internal dimensionless coordinates.
    pub fn position(&self, h: PointHandle) -> Vec2 {
        self.model().point_position(h.0)
    }

    /// Текущее значение ограничения (размер, угол, отношение).
    /// The current value of a constraint (dimension, angle, ratio).
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные; углы — в радианах (`MATH.md` §1).
    /// Internal dimensionless; angles are in radians (`MATH.md` §1).
    pub fn value(&self, h: ConstraintHandle) -> f64 {
        self.model().constraint_value(h.0)
    }

    /// Объяснение результата решения. / The explanation of the solve outcome.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.12, §13: причины отказа, конфликты и вырождения.
    /// `MATH.md` §12.12, §13: failure reasons, conflicts and degeneracies.
    pub fn explain(&self) -> Explanation {
        self.engine().explain(self.model())
    }

    /// Подсказки по доопределению модели. / Suggestions for constraining the model further.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: недостающие ограничения выводятся из свободных движений.
    /// `MATH.md` §13: missing constraints are derived from the free motions.
    pub fn suggestions(&self) -> Vec<Suggestion> {
        self.engine().suggestions(self.model())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::handles::PlaneRef;
    use ogcs_solver::Settings;

    #[test]
    fn empty_model_queries_are_callable() {
        let s = Session::new(Settings::default());
        let _d = s.dof();
        assert!(s.conflicts().is_empty());
        assert!(s.redundant().is_empty());
        let _f = s.free_motions();
        let _e = s.explain();
        let _s = s.suggestions();
    }

    #[test]
    fn built_point_has_a_position_and_status() {
        let mut s = Session::new(Settings::default());
        {
            let mut tx = s.begin();
            let mut sk = tx.sketch_on_plane(PlaneRef::XY);
            let _p = sk.point(3.0, 4.0);
            let _h = sk.finish();
            assert!(tx.commit().is_ok());
        }
        let _d = s.dof();
        let _st = s.status(EntityHandle(Default::default()));
    }

    #[test]
    fn queries_are_repeatable_without_mutation() {
        let s = Session::new(Settings::default());
        let a = s.redundant().len();
        let b = s.redundant().len();
        assert_eq!(a, b);
    }

    #[test]
    fn distance_value_is_readable_after_solve() {
        let mut s = Session::new(Settings::default());
        let c = {
            let mut tx = s.begin();
            let mut sk = tx.sketch_on_plane(PlaneRef::XY);
            let a = sk.point(0.0, 0.0);
            let b = sk.point(10.0, 0.0);
            let c = sk.distance(a, b, 10.0);
            let _h = sk.finish();
            assert!(tx.commit().is_ok());
            c
        };
        let _r = s.solve();
        let v = s.value(c);
        assert!(v.is_finite());
    }
}
