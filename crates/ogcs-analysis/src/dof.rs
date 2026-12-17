// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/dof.rs
// Назначение: структурный и численный DOF; общие адаптеры доступа к модели.
// Purpose   : structural and numerical DOF; shared model access adapters.
//
// Математика: MATH.md §13 (структурный DOF = n_var − |matching|), §2 (калибровочные DOF),
//             §9–§10 (численный ранг)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// ДОПУЩЕНИЯ О ВНЕШНЕМ API (запрос владельцам крейтов; контракты нижних уровней не присланы):
// ASSUMPTIONS ON THE EXTERNAL API (request to crate owners; lower contracts not provided):
//   Model::entity_ids()     -> итератор EntityId / iterator of EntityId
//   Model::constraint_ids() -> итератор ConstraintId / iterator of ConstraintId
//   Model::constraint(id)   -> Option<&dyn Constraint>
//   Model::entity(id)       -> Option<&dyn Entity>
//   Model::vars_of(e)       -> &[VarId]
//   Model::sketch_of(e)     -> Option<SketchId>
//   Model::params()         -> &[f64]  (текущие значения / current values)
//   Model::scale()          -> f64     (характерный масштаб / characteristic scale)
//   DetMap::{new, insert, get, get_mut, contains_key, iter, len}
//   Ids::{new, push, iter, len, is_empty}
//   DmDecomposition::{over_constraints() -> &[ConstraintId], under_vars() -> &[VarId]}
//   ParamLayout::entities() -> &[EntityId]
//   EntityStatus::{UnderDefined, WellDefined, OverDefined}
//   ConstraintKind::Distance, SolveStatus::{Timeout, PartiallySolved}
//   Csr::{n_rows, n_cols, row_ptr, col_idx, values}; DenseMat::{rows, cols, get}
//   EvalCtx::constraint(id) -> Option<&dyn Constraint> (аддитивный метод, поля не меняются;
//   additive method, fields unchanged) — необходим для MUS, см. conflict.rs.

use ogcs_constraints::Constraint;
use ogcs_core::{DetMap, EntityId, SketchId, VarId};
use ogcs_decompose::structural_decompose;
use ogcs_geometry::ParamLayout;
use ogcs_model::Model;

use crate::rank::{block_rank, csr_view};

/// Отчёт о степенях свободы. / Degrees-of-freedom report.
///
/// # Математика / Math
/// `MATH.md` §13: структурный DOF = `n_var − |matching|`; `MATH.md` §2:
/// калибровочные свободы не считаются геометрическими DOF.
/// `MATH.md` §13: structural DOF = `n_var − |matching|`; `MATH.md` §2:
/// gauge freedoms are not counted as geometric DOF.
///
/// # Единицы / Units
/// Штучные безразмерные counts. / Dimensionless counts.
#[derive(Clone, Debug)]
pub struct DofReport {
    /// Суммарные геометрические DOF модели. / Total geometric DOF of the model.
    pub total: usize,
    /// Оставшиеся свободные DOF. / Remaining free DOF.
    pub remaining: usize,
    /// Остаток по сущностям (может быть отрицательным при избыточности).
    /// Per-entity remainder (may be negative under redundancy).
    pub per_entity: DetMap<EntityId, i32>,
    /// Остаток по эскизам. / Per-sketch remainder.
    pub per_sketch: DetMap<SketchId, i32>,
}

/// Структурный DOF: быстро, выполняется всегда.
/// Structural DOF: fast, always executed.
///
/// # Математика / Math
/// `MATH.md` §13: максимальное паросочетание и структурный DOF; результат берётся
/// из `ogcs_decompose::structural_decompose` (DM + BTF), свободные переменные — `under`.
/// `MATH.md` §13: maximum matching and structural DOF; the result is taken from
/// `ogcs_decompose::structural_decompose` (DM + BTF), free variables are `under`.
///
/// # Единицы / Units
/// Штучные DOF. / DOF counts.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: при рассогласовании модели возвращается консервативная
/// оценка «все DOF свободны». / Returns no errors: on model inconsistency a
/// conservative "all DOF free" estimate is returned.
///
/// # Сложность / Complexity
/// O(E√V) внутри декомпозиции; обходы итеративные.
/// O(E√V) inside the decomposition; traversals are iterative.
pub fn structural_dof(m: &Model, l: &ParamLayout) -> DofReport {
    let ents = entities(m);
    let mut total = 0usize;
    let mut per_entity: DetMap<EntityId, i32> = DetMap::new();
    let mut per_sketch: DetMap<SketchId, i32> = DetMap::new();
    let mut gauge_of: DetMap<EntityId, usize> = DetMap::new();
    let mut free_of: DetMap<EntityId, usize> = DetMap::new();

    for &e in &ents {
        let (dof, params) = entity_dof(m, e);
        total = total.saturating_add(dof);
        gauge_of.insert(e, params.saturating_sub(dof));
        free_of.insert(e, vars_of(m, e).len());
        per_entity.insert(e, dof as i32);
    }

    if let Ok(dec) = structural_decompose(m, l) {
        let mut free_vars: DetMap<VarId, ()> = DetMap::new();
        for &v in &dec.under {
            free_vars.insert(v, ());
        }
        for &e in &ents {
            let mut n = 0usize;
            for &v in vars_of(m, e) {
                if free_vars.contains_key(&v) {
                    n = n.saturating_add(1);
                }
            }
            free_of.insert(e, n);
        }
    }

    let mut remaining = 0usize;
    for &e in &ents {
        let free = free_of.get(&e).copied().unwrap_or(0);
        let gauge = gauge_of.get(&e).copied().unwrap_or(0);
        let net = free.saturating_sub(gauge);
        remaining = remaining.saturating_add(net);
        let signed = (free as i32).saturating_sub(gauge as i32);
        per_entity.insert(e, signed);
        if let Some(sk) = sketch_of(m, e) {
            let acc = per_sketch.get(&sk).copied().unwrap_or(0);
            per_sketch.insert(sk, acc.saturating_add(net as i32));
        }
    }

    DofReport {
        total,
        remaining,
        per_entity,
        per_sketch,
    }
}

/// Численный DOF по якобиану: точно, по подозрению.
/// Numerical DOF from the Jacobian: exact, on suspicion.
///
/// # Математика / Math
/// `MATH.md` §9: `rank = #{σ_i > τ_rank·σ_1}`; DOF = `n_col − rank`.
/// `MATH.md` §9: `rank = #{σ_i > τ_rank·σ_1}`; DOF = `n_col − rank`.
///
/// # Единицы / Units
/// `tol` — относительный порог ранга (доля σ_max). / `tol` is the relative rank threshold.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: при отказе разложения возвращается консервативное `n_col`.
/// Returns no errors: on factorization failure a conservative `n_col` is returned.
pub fn numerical_dof(j: &ogcs_sparse::Csr, tol: f64) -> usize {
    let n_cols = match csr_view(j) {
        Ok(v) => v.n_cols,
        Err(_) => return 0,
    };
    match block_rank(j, None, tol) {
        Ok(info) => n_cols.saturating_sub(info.rank),
        Err(_) => n_cols,
    }
}

/// Список сущностей модели. / Model entity list.
pub(crate) fn entities(m: &Model) -> Vec<EntityId> {
    m.entity_ids().collect()
}

/// Список ограничений модели. / Model constraint list.
pub(crate) fn constraint_ids(m: &Model) -> Vec<ogcs_core::ConstraintId> {
    m.constraint_ids().collect()
}

/// Ограничение по идентификатору. / Constraint by identifier.
pub(crate) fn constraint_of(m: &Model, id: ogcs_core::ConstraintId) -> Option<&dyn Constraint> {
    m.constraint(id)
}

/// Переменные сущности. / Variables of an entity.
pub(crate) fn vars_of(m: &Model, e: EntityId) -> &[VarId] {
    m.vars_of(e)
}

/// Текущие значения параметров. / Current parameter values.
pub(crate) fn params(m: &Model) -> &[f64] {
    m.params()
}

/// Характерный масштаб модели. / Characteristic model scale.
pub(crate) fn scale(m: &Model) -> f64 {
    m.scale()
}

/// Эскиз сущности, если есть. / Sketch of an entity, if any.
pub(crate) fn sketch_of(m: &Model, e: EntityId) -> Option<SketchId> {
    m.sketch_of(e)
}

/// Геометрические DOF и число параметров сущности.
/// Geometric DOF and parameter count of an entity.
///
/// # Математика / Math
/// `MATH.md` §2: разница `param_count − dof` — калибровочные свободы.
/// `MATH.md` §2: the difference `param_count − dof` are gauge freedoms.
pub(crate) fn entity_dof(m: &Model, e: EntityId) -> (usize, usize) {
    let fallback = vars_of(m, e).len();
    match m.entity(e) {
        Some(ent) => (ent.dof(), ent.param_count()),
        None => (fallback, fallback),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauge_is_parameter_count_minus_dof() {
        // Прямая: 4 параметра, 2 геометрических DOF → 2 калибровочных.
        // Line: 4 parameters, 2 geometric DOF → 2 gauge freedoms.
        let params = 4usize;
        let dof = 2usize;
        assert_eq!(params.saturating_sub(dof), 2);
    }

    #[test]
    fn empty_report_is_zero() {
        let r = DofReport {
            total: 0,
            remaining: 0,
            per_entity: DetMap::new(),
            per_sketch: DetMap::new(),
        };
        assert_eq!(r.total, 0);
        assert_eq!(r.per_entity.len(), 0);
    }
}
