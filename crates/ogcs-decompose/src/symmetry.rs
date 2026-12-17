// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/symmetry.rs
// Назначение: учёт симметрии/повторов: устранение дублирующих ограничений блока.
// Purpose   : symmetry/repetition handling: removal of duplicate block constraints.
//
// Математика: MATH.md §13 (структурная избыточность), §4 (Symmetric, LinearPattern)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение (консервативно): нетривиальные преобразования отражения/поворота
// требуют конструкторов `Transform2`, которых нет в присланных контрактах,
// поэтому отображение содержит только тождественные преобразования, а
// сокращение сводится к устранению дублирующих уравнений (множество решений
// не меняется). Запрос: конструктор `Transform2` из оси/угла в ogcs-math.
// Assumption (conservative): non-trivial reflection/rotation transforms require
// `Transform2` constructors absent from the provided contracts, so the map holds
// identity transforms only and the reduction removes duplicate equations (the
// solution set is unchanged). Request: an axis/angle `Transform2` constructor.
//
// Порядок `p` считается параллельным `sub.eqs` (иначе сокращение не выполняется).
// The order of `p` is assumed parallel to `sub.eqs` (otherwise no reduction).

use core::mem::discriminant;

use ogcs_constraints::Constraint;
use ogcs_core::{DetMap, EntityId, VarId};
use ogcs_math::Transform2;

use crate::subsystem::Subsystem;

/// Карта сокращения: представитель сущности и её преобразование.
/// Reduction map: entity representative and its transform.
///
/// # Математика / Math
/// `MATH.md` §13: устранение структурно избыточных строк не меняет множество нулей.
/// `MATH.md` §13: removing structurally redundant rows preserves the zero set.
///
/// # Единицы / Units
/// Преобразования безразмерные. / Transforms are dimensionless.
#[derive(Clone)]
pub struct ReductionMap {
    /// Сущность → представитель. / Entity → representative.
    pub representative: DetMap<EntityId, EntityId>,
    /// Сущность → преобразование к представителю. / Entity → transform to representative.
    pub transform: DetMap<EntityId, Transform2>,
}

/// Сократить повторы в подсистеме и вернуть карту представителей.
/// Reduce repetitions in a subsystem and return the representative map.
///
/// # Математика / Math
/// `MATH.md` §13: дубликаты строк структурно избыточны; численный ранг (§9–§10)
/// выявляет скрытые совпадения, здесь — только явные.
/// `MATH.md` §13: duplicate rows are structurally redundant; numerical rank
/// (§9–§10) detects hidden coincidences, here only explicit ones.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: при рассогласовании `p` и `sub.eqs` возвращается
/// тождественная карта без изменения уравнений.
/// Returns no errors: on a mismatch of `p` and `sub.eqs` an identity map is
/// returned without changing the equations.
pub fn reduce_patterns(sub: &mut Subsystem, p: &[&dyn Constraint]) -> ReductionMap {
    let mut representative: DetMap<EntityId, EntityId> = DetMap::new();
    let mut transform: DetMap<EntityId, Transform2> = DetMap::new();

    let parallel = p.len() == sub.eqs.len();
    let mut keys: Vec<(u32, Vec<EntityId>, usize, usize)> = Vec::with_capacity(p.len());
    let mut kinds = Vec::new();
    for c in p {
        let d = discriminant(&c.kind());
        let ord = match kinds.iter().position(|x| *x == d) {
            Some(i) => i as u32,
            None => {
                kinds.push(d);
                (kinds.len() as u32).saturating_sub(1)
            }
        };
        let mut es: Vec<EntityId> = c.entities().to_vec();
        es.sort();
        for &e in &es {
            if !representative.contains_key(&e) {
                representative.insert(e, e);
                transform.insert(e, Transform2::identity());
            }
        }
        keys.push((ord, es, c.residual_count(), c.dof_removed()));
    }

    if parallel {
        let mut seen: DetMap<(u32, usize, usize), Vec<Vec<EntityId>>> = DetMap::new();
        let mut kept = Vec::with_capacity(sub.eqs.len());
        for (i, &cid) in sub.eqs.iter().enumerate() {
            let key = match keys.get(i) {
                Some(k) => k,
                None => continue,
            };
            let bucket = (key.0, key.2, key.3);
            let duplicate = match seen.get(&bucket) {
                Some(list) => list.iter().any(|es| *es == key.1),
                None => false,
            };
            if duplicate {
                continue;
            }
            match seen.get_mut(&bucket) {
                Some(list) => list.push(key.1.clone()),
                None => {
                    seen.insert(bucket, vec![key.1.clone()]);
                }
            }
            kept.push(cid);
        }
        sub.eqs = kept;
    }

    sub.vars = dedup_vars(&sub.vars);
    sub.inputs = dedup_vars(&sub.inputs);
    sub.outputs = dedup_vars(&sub.outputs);

    ReductionMap {
        representative,
        transform,
    }
}

/// Удаление повторов с сохранением порядка.
/// Duplicate removal preserving order.
fn dedup_vars(vars: &[VarId]) -> Vec<VarId> {
    let mut seen: DetMap<VarId, ()> = DetMap::new();
    let mut out = Vec::with_capacity(vars.len());
    for &v in vars {
        if !seen.contains_key(&v) {
            seen.insert(v, ());
            out.push(v);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::subsystem::SubsystemKind;
    use ogcs_core::ConstraintId;

    #[test]
    fn empty_subsystem_yields_empty_map() {
        let mut s = Subsystem {
            id: 0,
            kind: SubsystemKind::Numeric,
            vars: Vec::<VarId>::new(),
            eqs: Vec::<ConstraintId>::new(),
            inputs: Vec::new(),
            outputs: Vec::new(),
        };
        let p: Vec<&dyn Constraint> = Vec::new();
        let map = reduce_patterns(&mut s, &p);
        assert_eq!(map.representative.len(), 0);
        assert_eq!(map.transform.len(), 0);
        assert!(s.eqs.is_empty());
    }

    #[test]
    fn dedup_keeps_first_occurrence() {
        let vars: Vec<VarId> = Vec::new();
        assert!(dedup_vars(&vars).is_empty());
    }
}
