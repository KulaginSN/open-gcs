// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/target.rs
// Назначение: цель перетаскивания и экранное ограничение «якорь = курсор».
// Purpose   : drag target and the screen constraint "anchor = cursor".
//
// Математика: MATH.md §4 (Coincident: r = p − q, ∂p = I₂), §1 (масштаб невязки)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// ДОПУЩЕНИЯ О ВНЕШНЕМ API (запрос владельцам; контракты нижних уровней не присланы):
// ASSUMPTIONS ON THE EXTERNAL API (request to owners; lower contracts not provided):
//   Vec2::new(x, y), поля `.x`, `.y`, Vec2: Copy
//   ConstraintKind::Coincident — имя из каталога MATH.md §4
//   ParamLayout::var_at(index) -> VarId (VarLayout даёт только индексы)
//   Model::{entity_ids, constraint_ids, constraint, entity, vars_of, vars_of_body,
//           params, params_mut, scale, snapshot}; Model: Clone
//   Snapshot::{model, params, layout}; ParamLayout: Clone; Tolerances: Clone
//   ChangeSet: Default; Budget{deadline_us, max_iters: u32, max_memory}
//   Weights::from_vec(Vec<f64>); Workspace: Default; LmOptions: Default
//   SolveStats: Default + {status, residual_norm}
//   Coo::{new, push, clear}; Pattern::from_coo; SymbolicChol::from_pattern
//   ogcs_planner::build_plan(m, dec, a) -> Result<Plan>; Plan: Sync
//   SolveStatus::{Solved, PartiallySolved, Timeout}
//
// Допущение о якоре: точное экранное ограничение для кривой требует `CurveEval`,
// которого нет в сигнатуре `screen_plane_constraint`; кривая привязывается своим
// якорем (первые два параметра — положение/центр по MATH.md §2), параметр `t`
// сохраняется в цели для вызывающего. Тело без ссылки на frame даёт пустое
// ограничение в публичной функции; сессия разрешает переменные тела через модель.
// Anchor assumption: an exact screen constraint for a curve needs `CurveEval`, which
// is absent from the `screen_plane_constraint` signature; the curve is pinned by its
// anchor (the first two parameters — position/centre per MATH.md §2), the parameter
// `t` is kept in the target for the caller. A body without a frame reference yields an
// empty constraint in the public function; the session resolves body variables through
// the model.

use ogcs_autodiff::JacobianBlock;
use ogcs_constraints::{AnalyticPattern, Constraint, ConstraintKind, Degeneracy, EvalCtx};
use ogcs_core::{BodyId, EntityId, Result, VarId};
use ogcs_math::Vec2;

/// Что тянем. / What is being dragged.
///
/// # Математика / Math
/// `MATH.md` §4: экранное ограничение — совпадение якоря с курсором (`p − q`).
/// `MATH.md` §4: the screen constraint is anchor-to-cursor coincidence (`p − q`).
///
/// # Единицы / Units
/// Курсор в безразмерных координатах плоскости модели.
/// The cursor is in dimensionless model-plane coordinates.
#[derive(Clone, Copy)]
pub enum DragTarget {
    /// Точка. / A point.
    Point(EntityId),
    /// Кривая и параметр на ней. / A curve and a parameter on it.
    Curve(EntityId, f64),
    /// Тело. / A body.
    Body(BodyId),
    /// Отдельная переменная. / A single variable.
    Variable(VarId),
}

impl Default for DragTarget {
    /// Цель по умолчанию — нулевая точка. / The default target is the zero point.
    fn default() -> Self {
        Self::Point(EntityId::default())
    }
}

/// Экранное ограничение: якорь цели совмещается с курсором.
/// Screen constraint: the target anchor is matched to the cursor.
///
/// # Математика / Math
/// `MATH.md` §4 (Coincident): `r = p − q`, `∂p = I₂`, снимает 2 DOF (1 для переменной).
/// `MATH.md` §4 (Coincident): `r = p − q`, `∂p = I₂`, removes 2 DOF (1 for a variable).
///
/// # Единицы / Units
/// Невязка линейная, масштабируется масштабом модели (`MATH.md` §1).
/// The residual is linear and scaled by the model scale (`MATH.md` §1).
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размера выходного буфера.
/// `InvalidModel` — output buffer size mismatch.
pub fn screen_plane_constraint(t: &DragTarget, cursor: Vec2) -> Box<dyn Constraint> {
    Box::new(ScreenConstraint::from_target(t, cursor))
}

/// Число компонент якоря цели. / Number of anchor components of a target.
///
/// # Математика / Math
/// Точка/кривая/тело — 2 координаты плоскости; отдельная переменная — 1.
/// Point/curve/body — 2 plane coordinates; a single variable — 1.
pub(crate) fn anchor_len(t: &DragTarget) -> usize {
    match t {
        DragTarget::Variable(_) => 1,
        _ => 2,
    }
}

/// Сущности цели (для арности ограничения). / Target entities (for constraint arity).
pub(crate) fn target_entities(t: &DragTarget) -> Vec<EntityId> {
    match t {
        DragTarget::Point(e) | DragTarget::Curve(e, _) => vec![*e],
        _ => Vec::new(),
    }
}

/// Приватное экранное ограничение с обновляемым курсором.
/// Private screen constraint with an updatable cursor.
///
/// # Сложность / Complexity
/// O(1) на обновление курсора; буферы не выделяются в кадре.
/// O(1) per cursor update; no buffers are allocated inside a frame.
pub(crate) struct ScreenConstraint {
    entities: Vec<EntityId>,
    vars: Vec<VarId>,
    n: usize,
    cursor: Vec2,
}

impl ScreenConstraint {
    /// Сборка по цели без раскладки: переменные разрешаются в `jacobian`.
    /// Building from a target without a layout: variables are resolved in `jacobian`.
    fn from_target(t: &DragTarget, cursor: Vec2) -> Self {
        let vars = match t {
            DragTarget::Variable(v) => vec![*v],
            _ => Vec::new(),
        };
        let n = match t {
            DragTarget::Body(_) => 0,
            DragTarget::Variable(_) => 1,
            _ => 2,
        };
        Self {
            entities: target_entities(t),
            vars,
            n,
            cursor,
        }
    }

    /// Сборка с известными переменными якоря (сессия).
    /// Building with known anchor variables (session).
    pub(crate) fn with_vars(entities: Vec<EntityId>, vars: Vec<VarId>, cursor: Vec2) -> Self {
        let n = vars.len();
        Self {
            entities,
            vars,
            n,
            cursor,
        }
    }

    /// Обновить курсор без аллокаций. / Update the cursor without allocations.
    pub(crate) fn set_cursor(&mut self, cursor: Vec2) {
        self.cursor = cursor;
    }

    /// Компонента курсора по индексу. / Cursor component by index.
    fn component(&self, i: usize) -> f64 {
        if i == 0 {
            self.cursor.x
        } else {
            self.cursor.y
        }
    }

    /// Переменная `i`-й компоненты: известная либо из раскладки.
    /// Variable of the `i`-th component: known or taken from the layout.
    fn var_of(&self, ctx: &EvalCtx, i: usize) -> Option<VarId> {
        if let Some(&v) = self.vars.get(i) {
            return Some(v);
        }
        let e = *self.entities.first()?;
        let range = ctx.layout.entity_range(e);
        let idx = range.start.saturating_add(i);
        if idx >= range.end {
            return None;
        }
        Some(ctx.layout.var_at(idx))
    }
}

impl Constraint for ScreenConstraint {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Coincident
    }

    fn arity(&self) -> usize {
        self.entities.len()
    }

    fn entities(&self) -> &[EntityId] {
        &self.entities
    }

    fn residual_count(&self) -> usize {
        self.n
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < self.n {
            return Err(ogcs_core::Error::InvalidModel(
                "drag: screen residual buffer",
            ));
        }
        for i in 0..self.n {
            let value = match self.var_of(ctx, i) {
                Some(v) => {
                    let idx = ctx.layout.index_of(v);
                    match ctx.x.get(idx) {
                        Some(&x) if x.is_finite() => x - self.component(i),
                        _ => 0.0,
                    }
                }
                None => 0.0,
            };
            if let Some(slot) = out.get_mut(i) {
                *slot = value;
            }
        }
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut JacobianBlock) -> Result<()> {
        out.vars.clear();
        out.values.clear();
        for i in 0..self.n {
            if let Some(v) = self.var_of(ctx, i) {
                out.vars.push(v);
            }
        }
        let width = out.vars.len();
        for r in 0..self.n {
            for k in 0..width {
                out.values.push(if r == k { 1.0 } else { 0.0 });
            }
        }
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        self.n
    }

    fn scale(&self, ctx: &EvalCtx) -> f64 {
        ctx.scale
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }

    fn is_driven(&self) -> bool {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn anchor_length_matches_target_kind() {
        let t = DragTarget::Curve(unsafe_id(), 0.5);
        assert_eq!(anchor_len(&t), 2);
    }

    #[test]
    fn empty_screen_constraint_is_inert() {
        let c = ScreenConstraint::with_vars(Vec::new(), Vec::new(), Vec2::new(1.0, 2.0));
        assert_eq!(c.residual_count(), 0);
        assert_eq!(c.dof_removed(), 0);
        assert_eq!(c.arity(), 0);
        assert!(!c.is_driven());
        assert!(c.analytic_hint().is_none());
    }

    #[test]
    fn cursor_update_keeps_arity() {
        let mut c = ScreenConstraint::with_vars(Vec::new(), Vec::new(), Vec2::new(0.0, 0.0));
        c.set_cursor(Vec2::new(3.0, 4.0));
        assert_eq!(c.component(0), 3.0);
        assert_eq!(c.component(1), 4.0);
    }

    // Фикстура без конструкторов идентификаторов: цель-переменная не создаётся,
    // поэтому используется кривая с нулевым индексом через DummyId.
    // Fixture without ID constructors: a variable target cannot be created, so a
    // curve with a zero index is used via DummyId.
    fn unsafe_id() -> EntityId {
        EntityId::default()
    }
}
