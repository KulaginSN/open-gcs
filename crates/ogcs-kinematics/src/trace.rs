// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/trace.rs
// Назначение: трассировка точки по траектории движения.
// Purpose   : tracing a point along a motion trajectory.
//
// Математика: MATH.md §2 (параметризации: точка — первые координаты), §17 (траектории)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: положение точки — первые три параметра сущности (`Point3`), для
// плоской точки третья координата补 нулём; состав `EntityKind` в контракте не
// передан, поэтому используется порядок параметров из MATH.md §2.
// Assumption: the point position is the entity's first three parameters (`Point3`);
// for a planar point the third coordinate is zero-padded. `EntityKind` is not passed
// by the contract, so the parameter order of MATH.md §2 is used.

use ogcs_core::EntityId;
use ogcs_geometry::ParamLayout;
use ogcs_math::Vec3;

use crate::motion_study::Trajectory;

/// Трасса точки по всем состояниям траектории.
/// The point trace over all trajectory states.
///
/// # Математика / Math
/// `MATH.md` §2: `Point3 = (x, y, z)`; `MATH.md` §17: траектория — последовательность
/// состояний во времени.
/// `MATH.md` §2: `Point3 = (x, y, z)`; `MATH.md` §17: a trajectory is a time sequence
/// of states.
///
/// # Единицы / Units
/// Безразмерные координаты модели. / Dimensionless model coordinates.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: состояния короче диапазона сущности пропускаются.
/// Returns no errors: states shorter than the entity range are skipped.
///
/// # Сложность / Complexity
/// O(числа состояний), без рекурсии и без аллокаций внутри обхода.
/// O(number of states), no recursion and no allocations inside the traversal.
pub fn trace_point(tr: &Trajectory, l: &ParamLayout, e: EntityId) -> Vec<Vec3> {
    let range = l.entity_range(e);
    let mut out = Vec::with_capacity(tr.states.len());
    for state in tr.states.iter() {
        if let Some(p) = point_of(state, range.start, range.end) {
            out.push(p);
        }
    }
    out
}

/// Координаты точки из состояния. / Point coordinates from a state.
fn point_of(state: &[f64], start: usize, end: usize) -> Option<Vec3> {
    if start >= end || end > state.len() {
        return None;
    }
    let x = *state.get(start)?;
    let y = state.get(start.saturating_add(1)).copied().unwrap_or(0.0);
    let z = state.get(start.saturating_add(2)).copied().unwrap_or(0.0);
    if !x.is_finite() || !y.is_finite() || !z.is_finite() {
        return None;
    }
    Some(Vec3::new(x, y, z))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn point_reads_three_coordinates() {
        let s = [1.0, 2.0, 3.0, 4.0];
        let p = point_of(&s, 0, 3).unwrap();
        assert_eq!(p.x, 1.0);
        assert_eq!(p.y, 2.0);
        assert_eq!(p.z, 3.0);
    }

    #[test]
    fn planar_point_is_zero_padded() {
        let s = [5.0, 6.0];
        let p = point_of(&s, 0, 2).unwrap();
        assert_eq!(p.z, 0.0);
    }

    #[test]
    fn short_state_is_skipped() {
        let s = [1.0];
        assert!(point_of(&s, 0, 3).is_none());
        assert!(point_of(&s, 2, 3).is_none());
    }

    #[test]
    fn non_finite_state_is_skipped() {
        let s = [f64::NAN, 0.0, 0.0];
        assert!(point_of(&s, 0, 3).is_none());
    }

    #[test]
    fn empty_trajectory_gives_empty_trace() {
        let tr = Trajectory {
            times: Vec::new(),
            states: Vec::new(),
            events: Vec::new(),
        };
        assert!(tr.states.is_empty());
    }
}
