// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/convenience.rs
// Назначение: упрощённые операции сессии для внешних привязок (FFI/WASM/Python):
//             добавление точек, отрезков, размеров и шага перетаскивания без транзакций.
// Purpose   : simplified session operations for external bindings (FFI/WASM/Python):
//             adding points, segments, dimensions and a drag step without transactions.
//
// Математика: MATH.md §2 (Point = 2 DOF, Line = 4 параметра), §4 (Distance снимает 1 DOF,
//             Horizontal — 1 DOF, Fix — по режиму), §19 (шаг перетаскивания ≤ 16 мс)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_constraints::ConstraintKind;
use ogcs_core::{Error, Result};
use ogcs_geometry::EntityKind;
use ogcs_math::Vec2;

use crate::handles::{ConstraintHandle, EntityHandle};
use crate::session::{check_finite, Session, SolveReport};
use ogcs_drag::DragTarget;

impl Session {
    /// Добавляет точку 2D и возвращает её дескриптор.
    /// Adds a 2D point and returns its handle.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: `Point(x, y)`, 2 DOF.
    ///
    /// # Единицы / Units
    /// Внутренние безразмерные координаты. / Internal dimensionless coordinates.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неконечные координаты. / `InvalidModel` — non-finite coordinates.
    pub fn add_point(&mut self, x: f64, y: f64) -> Result<EntityHandle> {
        check_finite(x, "api: non-finite point x")?;
        check_finite(y, "api: non-finite point y")?;
        let id = self.model_mut().add_entity(EntityKind::Point, &[x, y])?;
        self.dispatch_events();
        Ok(EntityHandle(id))
    }

    /// Добавляет отрезок между двумя точками и возвращает его дескриптор.
    /// Adds a segment between two points and returns its handle.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: Line — 4 параметра `(aₓ, a_y, bₓ, b_y)`.
    ///
    /// # Ошибки / Errors
    /// `DanglingRef` — неизвестная сущность; `InvalidModel` — не точка.
    /// `DanglingRef` — unknown entity; `InvalidModel` — not a point.
    pub fn add_line(&mut self, a: EntityHandle, b: EntityHandle) -> Result<EntityHandle> {
        let (ax, ay) = self.point_xy(a)?;
        let (bx, by) = self.point_xy(b)?;
        let id = self
            .model_mut()
            .add_entity(EntityKind::Line, &[ax, ay, bx, by])?;
        self.dispatch_events();
        Ok(EntityHandle(id))
    }

    /// Добавляет ограничение расстояния `|p − q| = d` между точками.
    /// Adds a distance constraint `|p − q| = d` between points.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = |p − q| − d`, одна невязка, снимает 1 DOF.
    ///
    /// # Единицы / Units
    /// `d ≥ 0` — внутренняя длина. / `d ≥ 0` is an internal length.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — отрицательное или неконечное значение; `DanglingRef` — неизвестная
    /// сущность.
    /// `InvalidModel` — negative or non-finite value; `DanglingRef` — an unknown entity.
    pub fn add_distance(
        &mut self,
        a: EntityHandle,
        b: EntityHandle,
        d: f64,
    ) -> Result<ConstraintHandle> {
        if !d.is_finite() || d < 0.0 {
            return Err(Error::InvalidModel("api: invalid distance value"));
        }
        self.ensure_entity(a)?;
        self.ensure_entity(b)?;
        let id = self
            .model_mut()
            .add_constraint(ConstraintKind::Distance, &[a.0, b.0], &[d])?;
        self.dispatch_events();
        Ok(ConstraintHandle(id))
    }

    /// Делает отрезок горизонтальным. / Makes a segment horizontal.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `r = û_y`, одна невязка, снимает 1 DOF.
    ///
    /// # Ошибки / Errors
    /// `DanglingRef` — неизвестная сущность; `InvalidModel` — не отрезок.
    /// `DanglingRef` — unknown entity; `InvalidModel` — not a segment.
    pub fn add_horizontal(&mut self, l: EntityHandle) -> Result<ConstraintHandle> {
        self.ensure_entity(l)?;
        if self.model().entity_kind(l.0) != EntityKind::Line {
            return Err(Error::InvalidModel("api: horizontal expects a line entity"));
        }
        let id = self
            .model_mut()
            .add_constraint(ConstraintKind::Horizontal, &[l.0], &[])?;
        self.dispatch_events();
        Ok(ConstraintHandle(id))
    }

    /// Фиксирует сущность в текущем положении.
    /// Fixes an entity at its current placement.
    ///
    /// # Математика / Math
    /// `MATH.md` §4: `Fix: x − x_fixed`, число невязок по режиму.
    ///
    /// # Ошибки / Errors
    /// `DanglingRef` — неизвестная сущность. / `DanglingRef` — an unknown entity.
    pub fn fix(&mut self, e: EntityHandle) -> Result<ConstraintHandle> {
        self.ensure_entity(e)?;
        let params = self.model().entity_params(e.0);
        let id = self
            .model_mut()
            .add_constraint(ConstraintKind::Fix, &[e.0], &params)?;
        self.dispatch_events();
        Ok(ConstraintHandle(id))
    }

    /// Шаг перетаскивания: ведёт последнюю добавленную точку к `(x, y)` за время `dt`.
    /// A drag step: moves the most recently added point towards `(x, y)` over `dt`.
    ///
    /// # Математика / Math
    /// `MATH.md` §19: интерактив ≤ 16 мс на кадр; при отпускании — точная доводка.
    /// `MATH.md` §19: interactive ≤ 16 ms per frame; an exact pass happens on release.
    ///
    /// # Единицы / Units
    /// `x`, `y` — внутренние единицы длины; `dt ≥ 0` — секунды.
    /// `x`, `y` are internal length units; `dt ≥ 0` is in seconds.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неконечные координаты, отрицательный `dt` или в модели нет точек;
    /// прочие ошибки — из слоя перетаскивания.
    /// `InvalidModel` — non-finite coordinates, negative `dt` or no points in the model;
    /// other errors come from the drag layer.
    pub fn drag_update(&mut self, x: f64, y: f64, dt: f64) -> Result<SolveReport> {
        check_finite(x, "api: non-finite drag x")?;
        check_finite(y, "api: non-finite drag y")?;
        check_finite(dt, "api: non-finite drag dt")?;
        if dt < 0.0 {
            return Err(Error::InvalidModel("api: negative drag dt"));
        }
        let target = {
            let model = self.model();
            let mut found = None;
            for id in model.entity_ids() {
                if model.entity_kind(id) == EntityKind::Point {
                    found = Some(id);
                }
            }
            found
        };
        let target = target.ok_or(Error::InvalidModel("api: no point to drag"))?;
        let mut drag = self.begin_drag(DragTarget::Point(target))?;
        let _frame = drag.move_to(Vec2 { x, y }, dt)?;
        drag.finish()
    }

    /// Выгружает модель сессии в JSON (компактно).
    /// Exports the session model to JSON (compact).
    ///
    /// # Ошибки / Errors
    /// Ошибки сериализации из `ogcs-serde`. / Serialization errors from `ogcs-serde`.
    #[cfg(feature = "serde")]
    pub fn to_json(&self) -> Result<String> {
        ogcs_serde::to_json(self.model(), false)
    }

    /// Создаёт сессию из JSON-документа с настройками по умолчанию.
    /// Creates a session from a JSON document with default settings.
    ///
    /// # Ошибки / Errors
    /// Ошибки разбора из `ogcs-serde`. / Parse errors from `ogcs-serde`.
    #[cfg(feature = "serde")]
    pub fn from_json(text: &str) -> Result<Session> {
        let model = ogcs_serde::from_json(text)?;
        Ok(Session::from_model(model))
    }

    /// Проверка, что сущность существует в модели.
    /// Checks that an entity exists in the model.
    fn ensure_entity(&self, e: EntityHandle) -> Result<()> {
        if self.model().entity(e.0).is_none() {
            return Err(Error::DanglingRef { entity: e.0 });
        }
        Ok(())
    }

    /// Координаты точки по её дескриптору. / Point coordinates by its handle.
    fn point_xy(&self, e: EntityHandle) -> Result<(f64, f64)> {
        self.ensure_entity(e)?;
        if self.model().entity_kind(e.0) != EntityKind::Point {
            return Err(Error::InvalidModel("api: entity is not a point"));
        }
        let p = self.model().entity_params(e.0);
        if p.len() < 2 {
            return Err(Error::InvalidModel("api: point has no coordinates"));
        }
        Ok((p[0], p[1]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_solver::Settings;

    #[test]
    fn two_points_add_four_dof() {
        let mut s = Session::new(Settings::default());
        let before = s.dof().remaining;
        let a = s.add_point(0.0, 0.0).unwrap();
        let b = s.add_point(3.0, 4.0).unwrap();
        assert_ne!(a, b);
        assert_eq!(s.dof().remaining - before, 4);
    }

    #[test]
    fn distance_removes_one_dof() {
        let mut s = Session::new(Settings::default());
        let a = s.add_point(0.0, 0.0).unwrap();
        let b = s.add_point(3.0, 4.0).unwrap();
        let before = s.dof().remaining;
        let c = s.add_distance(a, b, 5.0).unwrap();
        assert_eq!(before - s.dof().remaining, 1);
        assert!(s.value(c).is_finite());
    }

    #[test]
    fn line_and_horizontal_and_fix_are_created() {
        let mut s = Session::new(Settings::default());
        let a = s.add_point(0.0, 0.0).unwrap();
        let b = s.add_point(10.0, 0.1).unwrap();
        let l = s.add_line(a, b).unwrap();
        let _h = s.add_horizontal(l).unwrap();
        let _f = s.fix(a).unwrap();
        let r = s.solve().unwrap();
        assert!(matches!(
            r.status,
            ogcs_core::SolveStatus::Solved | ogcs_core::SolveStatus::PartiallySolved
        ));
        assert!(r.max_residual.is_finite());
    }

    #[test]
    fn drag_update_solves_after_step() {
        let mut s = Session::new(Settings::default());
        let a = s.add_point(0.0, 0.0).unwrap();
        let b = s.add_point(10.0, 0.0).unwrap();
        let _d = s.add_distance(a, b, 10.0).unwrap();
        let r = s.drag_update(0.5, 0.5, 0.016).unwrap();
        assert_eq!(r.status, ogcs_core::SolveStatus::Solved);
        assert!(r.max_residual.is_finite());
    }

    #[test]
    fn drag_update_without_points_is_rejected() {
        let mut s = Session::new(Settings::default());
        assert!(s.drag_update(0.0, 0.0, 0.016).is_err());
    }

    #[test]
    fn invalid_arguments_are_rejected() {
        let mut s = Session::new(Settings::default());
        assert!(s.add_point(f64::NAN, 0.0).is_err());
        let a = s.add_point(0.0, 0.0).unwrap();
        let b = s.add_point(1.0, 0.0).unwrap();
        assert!(s.add_distance(a, b, -1.0).is_err());
        assert!(s.add_distance(a, EntityHandle::from_u64(0), 1.0).is_err());
        assert!(s.add_horizontal(a).is_err());
        assert!(s.drag_update(0.0, 0.0, -1.0).is_err());
    }

    #[test]
    fn handle_u64_roundtrip() {
        let mut s = Session::new(Settings::default());
        let a = s.add_point(1.0, 2.0).unwrap();
        let bits = a.as_u64();
        assert_ne!(bits, 0);
        assert_eq!(EntityHandle::from_u64(bits), a);
    }

    #[cfg(feature = "serde")]
    #[test]
    fn json_round_trip_preserves_dof() {
        let mut s = Session::new(Settings::default());
        let a = s.add_point(1.0, 2.0).unwrap();
        let b = s.add_point(4.0, 6.0).unwrap();
        let _d = s.add_distance(a, b, 5.0).unwrap();
        let text = s.to_json().unwrap();
        let restored = Session::from_json(&text).unwrap();
        assert_eq!(restored.dof().remaining, s.dof().remaining);
    }
}
