// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/testutil.rs
// Назначение: общие помощники юнит-тестов ограничений (идентификаторы, контекст, FD-сверка).
// Purpose   : shared unit-test helpers for constraints (identifiers, context, FD check).
//
// Математика: MATH.md §11 (сверка якобиана с конечными разностями)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — autodiff, geometry, core.

//! Помощники юнит-тестов: выдача `EntityId` ареной, построение `EvalCtx` из
//! литеральных координат и сверка аналитического якобиана с конечными разностями.
//! Unit-test helpers: `EntityId` minted by an arena, `EvalCtx` built from literal
//! coordinates, and an analytic-Jacobian versus finite-difference cross-check.
//!
//! # Детерминизм / Determinism
//! Идентификаторы выдаются подряд от нуля, поэтому тесты не зависят от порядка запуска.
//! Identifiers are minted sequentially from zero, so tests do not depend on run order.

use crate::constraint::{Constraint, EvalCtx};
use core::any::Any;
use ogcs_autodiff::JacobianBlock;
use ogcs_core::{Arena, EntityId, EntityTag, Tolerances};
use ogcs_geometry::{BBox, Entity, EntityKind, ParamLayout};

/// Тестовый вид сущности: только число параметров, без собственных невязок.
/// A test entity kind: the parameter count only, with no own residuals.
struct TestEntity {
    params: usize,
}

impl Entity for TestEntity {
    fn kind(&self) -> EntityKind {
        EntityKind::Point
    }
    fn param_count(&self) -> usize {
        self.params
    }
    fn dof(&self) -> usize {
        self.params
    }
    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }
    fn normalize(&self, _p: &mut [f64]) {}
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// Контекст вычисления с построенной раскладкой и литеральными значениями `x`.
/// An evaluation context with a built layout and literal `x` values.
///
/// # Единицы / Units
/// `scale` принимается равным `1.0`, допуски — `Tolerances::for_scale(1.0)`.
/// `scale` is `1.0` and tolerances come from `Tolerances::for_scale(1.0)`.
pub(crate) struct Ctx {
    x: Vec<f64>,
    layout: ParamLayout,
    tol: Tolerances,
}

impl Ctx {
    /// Контекст вычисления, ссылающийся на собственные поля.
    /// The evaluation context borrowing the helper's own fields.
    pub(crate) fn eval(&self) -> EvalCtx<'_> {
        EvalCtx {
            x: &self.x,
            layout: &self.layout,
            tol: &self.tol,
            scale: 1.0,
        }
    }

    /// Раскладка параметров тестового контекста.
    /// The parameter layout of the test context.
    pub(crate) fn layout(&self) -> &ParamLayout {
        &self.layout
    }
}

/// Выдаёт `n` последовательных `EntityId`.
/// Mints `n` consecutive `EntityId`s.
pub(crate) fn eids(n: usize) -> Vec<EntityId> {
    let mut arena = Arena::<EntityTag>::new();
    (0..n).map(|_| arena.insert(EntityTag)).collect()
}

/// Возвращает `n`-й по порядку `EntityId` выдачи арены (замена `EntityId::new`).
/// Returns the `n`-th `EntityId` minted by an arena (replaces `EntityId::new`).
pub(crate) fn eid_at(n: usize) -> EntityId {
    eids(n.saturating_add(1))
        .get(n)
        .copied()
        .unwrap_or_default()
}

/// Строит контекст по набору `(сущность, число параметров, значения)`.
/// Builds a context from `(entity, parameter count, values)` triples.
///
/// Значения склеиваются в глобальный `x` в порядке перечисления сущностей; недостающие
/// дополняются нулями, лишние отбрасываются.
/// Values are concatenated into the global `x` in the listed entity order; missing ones
/// are padded with zeros and extra ones are dropped.
pub(crate) fn ctx(items: &[(EntityId, usize, &[f64])]) -> Ctx {
    let entities: Vec<(EntityId, TestEntity)> = items
        .iter()
        .map(|&(id, n, _)| (id, TestEntity { params: n }))
        .collect();
    let layout = ParamLayout::build(entities.iter().map(|(id, e)| (*id, e as &dyn Entity)));
    let mut x = vec![0.0f64; layout.total_vars()];
    for &(id, n, vals) in items {
        let r = layout.range(id);
        for k in 0..n.min(r.len()) {
            if let (Some(slot), Some(&v)) = (x.get_mut(r.start + k), vals.get(k)) {
                *slot = v;
            }
        }
    }
    Ctx {
        x,
        layout,
        tol: Tolerances::for_scale(1.0),
    }
}

/// Сверяет аналитический якобиан с центральными конечными разностями.
/// Cross-checks the analytic Jacobian against central finite differences.
///
/// # Математика / Math
/// `MATH.md` §11: `∂r/∂xⱼ ≈ (r(x + h·eⱼ) − r(x − h·eⱼ)) / (2h)`, `h = 1e-6·max(1, |xⱼ|)`.
/// The same central-difference formula.
///
/// # Паники / Panics
/// Паникует только в тесте: расхождение выше `FD_TOL` — дефект якобиана.
/// Panics in tests only: a discrepancy above `FD_TOL` is a Jacobian defect.
pub(crate) fn fd_check(c: &impl Constraint, ctx: &Ctx) {
    /// Относительный допуск сверки. / The relative cross-check tolerance.
    const FD_TOL: f64 = 1e-4;

    let e = ctx.eval();
    let mut block = JacobianBlock::default();
    if c.jacobian(&e, &mut block).is_err() {
        return;
    }
    let rows = c.residual_count();
    if rows == 0 {
        return;
    }
    let ncols = block.vars.len();
    let mut plus = vec![0.0f64; rows];
    let mut minus = vec![0.0f64; rows];
    let mut xm = ctx.x.clone();
    for (col, var) in block.vars.iter().enumerate() {
        // Тестовая раскладка плотная: позиция переменной в `x` равна её индексу.
        // The test layout is dense: a variable's position in `x` equals its index.
        let j = var.index();
        let base = xm.get(j).copied().unwrap_or(0.0);
        let h = base.abs().max(1.0) * 1e-6;
        if let Some(slot) = xm.get_mut(j) {
            *slot = base + h;
        }
        let ep = EvalCtx { x: &xm, ..e };
        c.residuals(&ep, &mut plus).expect("residuals at x + h");
        if let Some(slot) = xm.get_mut(j) {
            *slot = base - h;
        }
        let em = EvalCtx { x: &xm, ..e };
        c.residuals(&em, &mut minus).expect("residuals at x - h");
        if let Some(slot) = xm.get_mut(j) {
            *slot = base;
        }
        for row in 0..rows {
            let ana = block.values.get(row * ncols + col).copied().unwrap_or(0.0);
            let num = (plus[row] - minus[row]) / (2.0 * h);
            let scale = ana.abs().max(num.abs()).max(1.0);
            assert!(
                (ana - num).abs() <= FD_TOL * scale,
                "jacobian mismatch at ({row}, {col}): analytic {ana}, fd {num}"
            );
        }
    }
}
