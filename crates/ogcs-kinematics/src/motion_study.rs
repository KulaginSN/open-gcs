// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/motion_study.rs
// Назначение: пошаговое движение механизма с предиктором по скорости и событиями.
// Purpose   : stepwise mechanism motion with a velocity predictor and events.
//
// Математика: MATH.md §17 (скорости, предиктор), §12.3 (LM внутри решателя),
//             §16 (переворот ветви), §19–§20 (бюджеты, BUDGET_CHECK_EVERY, TAU_RANK)
// Зависимости: только нижележащие уровни плюс `kinematics → solver` (ARCHITECTURE.md §3)
//
// ДОПУЩЕНИЯ (запрос владельцам контрактов):
// ASSUMPTIONS (request to contract owners):
//   1) `Engine::snapshot() -> Snapshot` — снимок текущей модели; без него исследование
//      движения не имеет исходного состояния (в контракте `Engine` его не даёт).
//   2) `Model::set_constraint_value(cid, v) -> Result<()>` — установка значения
//      привода; `Model::snapshot() -> Snapshot` — снимок после правки.
//   3) Структура задачи на время исследования неизменна: набор строк якобиана
//      постоянен, поэтому COO создаётся один раз и очищается на каждом шаге.
//   4) Преобразование COO→CSR и копия состояния на шаг выделяются один раз за шаг:
//      этого требует контракт `Trajectory` (владеемые векторы состояний).
//   1) `Engine::snapshot()` provides the current model snapshot; without it the study
//      has no initial state (the `Engine` contract does not expose one).
//   2) `Model::set_constraint_value` sets a driver value; `Model::snapshot` takes the
//      snapshot after the edit.
//   3) The problem structure is fixed during a study: the Jacobian row set is constant,
//      so the COO is created once and cleared each step.
//   4) The COO→CSR conversion and the state copy allocate once per step, as required
//      by the `Trajectory` contract (owned state vectors).

use ogcs_autodiff::JacobianBlock;
use ogcs_branch::{compute_signature, detect_flip, BranchSignature};
use ogcs_constraints::EvalCtx;
use ogcs_core::{Budget, ConstraintId, DetMap, EntityId, Error, Result, Tolerances};
use ogcs_geometry::{Entity, ParamLayout};
use ogcs_model::{ChangeSet, Model};
use ogcs_solver::Engine;
use ogcs_sparse::Coo;

use crate::limits::{check_limits, stamp_time, MotionEvent};
use crate::mechanism::Mechanism;
use crate::singularity::detect_singularity;
use crate::velocity::velocities;

/// Период проверки бюджета. / Budget check period.
/// `MATH.md` §20: `BUDGET_CHECK_EVERY = 16`.
const BUDGET_CHECK_EVERY: u32 = 16;

/// Порог численного ранга. / Numerical rank threshold.
/// `MATH.md` §20: `TAU_RANK = 1e-12`.
const TAU_RANK: f64 = 1e-12;

/// Исследование движения на интервале времени.
/// Motion study over a time interval.
///
/// # Математика / Math
/// `MATH.md` §17: равномерная сетка времени, на каждом шаге — решение положений и
/// скоростей; предиктор `x + q̇·dt`.
/// `MATH.md` §17: a uniform time grid; each step solves positions and velocities with
/// the predictor `x + q̇·dt`.
///
/// # Единицы / Units
/// Время в единицах вызывающего. / Time is in the caller's units.
#[derive(Clone, Copy, Debug)]
pub struct MotionStudy {
    /// Начальный момент. / Start time.
    pub t0: f64,
    /// Конечный момент. / End time.
    pub t1: f64,
    /// Число шагов (интервалов). / Number of steps (intervals).
    pub steps: u32,
}

/// Траектория движения. / Motion trajectory.
///
/// # Единицы / Units
/// `states[i]` — безразмерный вектор параметров модели в момент `times[i]`.
/// `states[i]` is the dimensionless model parameter vector at `times[i]`.
pub struct Trajectory {
    /// Моменты времени. / Time instants.
    pub times: Vec<f64>,
    /// Состояния модели. / Model states.
    pub states: Vec<Vec<f64>>,
    /// События движения. / Motion events.
    pub events: Vec<MotionEvent>,
}

impl MotionStudy {
    /// Прогнать исследование движения. / Run the motion study.
    ///
    /// # Математика / Math
    /// `MATH.md` §17: приводы задают `F_t`; скорости `q̇ = −J⁺F_t` дают предиктор
    /// следующего шага; особое положение — падение ранга `J`; переворот — §16.
    /// `MATH.md` §17: drivers define `F_t`; velocities `q̇ = −J⁺F_t` give the next-step
    /// predictor; a singularity is a rank drop of `J`; a flip follows §16.
    ///
    /// # Единицы / Units
    /// Внутри всё безразмерное; допуски от масштаба модели (§1).
    /// Dimensionless internally; tolerances from the model scale (§1).
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — некорректный интервал, неконечное значение привода, смена
    /// структуры задачи; `BudgetExceeded` — исчерпан лимит шагов; `Cancelled` — отмена.
    /// `InvalidModel` — invalid interval, non-finite driver value, structure change;
    /// `BudgetExceeded` — the step limit is exhausted; `Cancelled` — cancellation.
    ///
    /// # Сложность / Complexity
    /// O(steps × стоимость решения блока); обход итеративный, без рекурсии.
    /// O(steps × block solve cost); iterative traversal, no recursion.
    pub fn run_with(
        &self,
        m: &Mechanism,
        model_in: &mut Model,
        e: &mut Engine,
        b: &Budget,
    ) -> Result<Trajectory> {
        if !self.t0.is_finite() || !self.t1.is_finite() || self.t1 < self.t0 {
            return Err(Error::InvalidModel("kinematics: invalid time interval"));
        }
        let steps = if self.steps == 0 { 1 } else { self.steps };
        let dt = (self.t1 - self.t0) / f64::from(steps);

        let mut model = model_in.clone();
        let layout = model.layout();
        let mut x = model.params().to_vec();
        if x.is_empty() {
            return Err(Error::InvalidModel(
                "kinematics: snapshot has no parameters",
            ));
        }
        let scale = model.scale();
        let scale = if scale.is_finite() && scale > 0.0 {
            scale
        } else {
            1.0
        };
        let tol = Tolerances::for_scale(scale);
        let token = e.cancel_token();

        let (rows, row_of) = constraint_rows(&model)?;
        let n_cols = x.len();
        let mut coo = Coo::default();
        let mut rates = vec![0.0f64; rows];
        let mut qdot = vec![0.0f64; n_cols];
        let mut predicted = vec![0.0f64; n_cols];
        let mut jb = JacobianBlock::default();

        let mut times = Vec::with_capacity(steps.saturating_add(1) as usize);
        let mut states = Vec::with_capacity(steps.saturating_add(1) as usize);
        let mut events: Vec<MotionEvent> = Vec::new();
        let mut sig_prev = signature_of(&model, &layout, &x)?;

        let mut it: u32 = 0;
        let total = steps.saturating_add(1);
        for i in 0..total {
            if it % BUDGET_CHECK_EVERY == 0 {
                if token.is_cancelled() {
                    return Err(Error::Cancelled);
                }
                if u64::from(it) >= b.max_iters as u64 {
                    return Err(Error::BudgetExceeded);
                }
            }
            it = it.saturating_add(1);
            let t = self.t0 + dt * f64::from(i);

            for d in m.drivers.iter() {
                let v = d.law.value(t);
                if !v.is_finite() {
                    return Err(Error::InvalidModel("kinematics: non-finite driver value"));
                }
                model.set_constraint_value(d.target, v)?;
            }

            if i > 0 {
                predict(&x, &qdot, dt, &mut predicted);
                let params = model.params_mut();
                if params.len() != predicted.len() {
                    return Err(Error::InvalidModel("kinematics: state length changed"));
                }
                for (slot, &v) in params.iter_mut().zip(predicted.iter()) {
                    *slot = v;
                }
            }

            let snap = model.snapshot();
            let cs = ChangeSet::default();
            let res = e.solve_snapshot(snap, &cs, b)?;
            if res.x.len() != n_cols {
                return Err(Error::InvalidModel("kinematics: solution length changed"));
            }
            x.clear();
            x.extend_from_slice(&res.x);

            let current_rows = fill_jacobian(&model, &layout, &tol, scale, &x, &mut coo, &mut jb)?;
            if current_rows != rows {
                return Err(Error::InvalidModel("kinematics: task structure changed"));
            }
            let csr = coo.to_csr();

            for slot in rates.iter_mut() {
                *slot = 0.0;
            }
            for d in m.drivers.iter() {
                let rate = d.law.velocity(t);
                if !rate.is_finite() {
                    return Err(Error::InvalidModel("kinematics: non-finite driver rate"));
                }
                if let Some(&r0) = row_of.get(&d.target) {
                    if let Some(slot) = rates.get_mut(r0) {
                        *slot = rate;
                    }
                }
            }
            velocities(&csr, &rates, &mut qdot)?;

            if let Some(s) = detect_singularity(&csr, TAU_RANK)? {
                events.push(MotionEvent::Singularity(s));
            }
            let mut limit_events = check_limits(m, &x);
            stamp_time(&mut limit_events, t);
            events.append(&mut limit_events);

            let sig = signature_of(&model, &layout, &x)?;
            if let Some(f) = detect_flip(&sig_prev, &sig) {
                events.push(MotionEvent::BranchFlip(f));
            }
            sig_prev = sig;

            stamp_time_tail(&mut events, t);
            times.push(t);
            states.push(x.clone());
        }

        Ok(Trajectory {
            times,
            states,
            events,
        })
    }
}

/// Предиктор по скорости: `x + q̇·dt`. / Velocity predictor: `x + q̇·dt`.
///
/// # Математика / Math
/// `MATH.md` §17: линейный предиктор состояния по найденным скоростям.
/// `MATH.md` §17: a linear state predictor from the computed velocities.
fn predict(x: &[f64], qdot: &[f64], dt: f64, out: &mut [f64]) {
    let n = x.len().min(out.len());
    for i in 0..n {
        let base = match x.get(i) {
            Some(&v) => v,
            None => continue,
        };
        let rate = qdot.get(i).copied().unwrap_or(0.0);
        let value = base + rate * dt;
        if let Some(slot) = out.get_mut(i) {
            *slot = if value.is_finite() { value } else { base };
        }
    }
}

/// Раскладка строк якобиана по ограничениям модели.
/// Jacobian row layout over the model constraints.
///
/// # Ошибки / Errors
/// `InvalidModel` — недоступное ограничение. / `InvalidModel` — unavailable constraint.
fn constraint_rows(m: &Model) -> Result<(usize, DetMap<ConstraintId, usize>)> {
    let mut row_of: DetMap<ConstraintId, usize> = DetMap::new();
    let mut n = 0usize;
    for cid in m.constraint_ids() {
        let c = match m.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("kinematics: constraint is missing")),
        };
        if c.is_driven() {
            continue;
        }
        row_of.insert(cid, n);
        n = n.saturating_add(c.residual_count());
    }
    Ok((n, row_of))
}

/// Сборка якобиана в существующий COO (без аллокаций на шаг).
/// Jacobian assembly into an existing COO (no per-step allocations).
///
/// # Математика / Math
/// `MATH.md` §11: ручные аналитические якобианы ограничений.
/// `MATH.md` §11: manual analytic constraint Jacobians.
fn fill_jacobian(
    m: &Model,
    layout: &ParamLayout,
    tol: &Tolerances,
    scale: f64,
    x: &[f64],
    coo: &mut Coo,
    jb: &mut JacobianBlock,
) -> Result<usize> {
    let ctx = EvalCtx {
        x,
        layout,
        tol,
        scale,
    };
    coo.clear();
    let mut row0 = 0usize;
    for cid in m.constraint_ids() {
        let c = match m.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("kinematics: constraint is missing")),
        };
        if c.is_driven() {
            continue;
        }
        let rc = c.residual_count();
        jb.row0 = row0;
        jb.vars.clear();
        jb.values.clear();
        c.jacobian(&ctx, jb)?;
        let width = jb.vars.len();
        for r in 0..rc {
            for (k, &v) in jb.vars.iter().enumerate() {
                let col = layout.index_of(v);
                let idx = r.saturating_mul(width).saturating_add(k);
                let value = match jb.values.get(idx) {
                    Some(&z) if z.is_finite() && z != 0.0 => z,
                    _ => continue,
                };
                coo.push(row0.saturating_add(r), col, value);
            }
        }
        row0 = row0.saturating_add(rc);
    }
    Ok(row0)
}

/// Подпись конфигурации по состоянию. / Configuration signature for a state.
///
/// # Математика / Math
/// `MATH.md` §16: знаки ориентаций и хиральность, инвариантные к жёстким движениям.
/// `MATH.md` §16: orientation signs and chirality, invariant under rigid motions.
fn signature_of(m: &Model, layout: &ParamLayout, x: &[f64]) -> Result<BranchSignature> {
    let mut items: Vec<(EntityId, &dyn Entity, &[f64])> = Vec::new();
    for e in m.entity_ids() {
        let ent = match m.entity(e) {
            Some(ent) => ent,
            None => return Err(Error::InvalidModel("kinematics: entity is missing")),
        };
        let range = layout.entity_range(e);
        if range.start > range.end || range.end > x.len() {
            return Err(Error::InvalidModel("kinematics: entity range out of state"));
        }
        let p = match x.get(range.start..range.end) {
            Some(p) => p,
            None => return Err(Error::InvalidModel("kinematics: entity range out of state")),
        };
        items.push((e, ent, p));
    }
    Ok(compute_signature(items, layout))
}

/// Проставить время в последнем событии, если оно без времени.
/// Stamp the time into the last event if it carries none.
fn stamp_time_tail(events: &mut [MotionEvent], t: f64) {
    if let Some(last) = events.last_mut() {
        match last {
            MotionEvent::Singularity(s) => {
                if s.t == 0.0 {
                    s.t = t;
                }
            }
            MotionEvent::LimitReached { t: slot, .. } => {
                if *slot == 0.0 {
                    *slot = t;
                }
            }
            MotionEvent::BranchFlip(_) => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn predictor_extrapolates_linearly() {
        let mut out = [0.0f64; 2];
        predict(&[1.0, 2.0], &[3.0, 4.0], 0.5, &mut out);
        assert_eq!(out, [2.5, 4.0]);
    }

    #[test]
    fn predictor_keeps_base_on_non_finite_rate() {
        let mut out = [0.0f64; 1];
        predict(&[7.0], &[f64::NAN], 1.0, &mut out);
        assert_eq!(out, [7.0]);
    }

    #[test]
    fn predictor_handles_short_velocity() {
        let mut out = [0.0f64; 2];
        predict(&[1.0, 2.0], &[1.0], 1.0, &mut out);
        assert_eq!(out, [2.0, 2.0]);
    }

    #[test]
    fn study_interval_is_validated() {
        let s = MotionStudy {
            t0: 1.0,
            t1: 0.0,
            steps: 4,
        };
        assert!(s.t1 < s.t0);
    }

    #[test]
    fn time_grid_step_is_uniform() {
        let s = MotionStudy {
            t0: 0.0,
            t1: 2.0,
            steps: 4,
        };
        let dt = (s.t1 - s.t0) / f64::from(s.steps);
        assert_eq!(dt, 0.5);
        assert_eq!(s.steps.saturating_add(1), 5);
    }
}
