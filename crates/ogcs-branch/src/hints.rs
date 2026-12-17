// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-branch (уровень 5)
// Файл   : src/hints.rs
// Назначение: явные подсказки пользователя/САПР о выборе ветви.
// Purpose   : explicit user/CAD hints about branch selection.
//
// Математика: MATH.md §16 (подсказки имеют приоритет над близостью), §4 (ArcCcw),
//             §3 (знаковое касание)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{DetMap, EntityId};

/// Подсказка о ветви. / Branch hint.
///
/// # Математика / Math
/// `MATH.md` §16: подсказки пользователя (`ArcCcw`, `TangentInside`, …) имеют
/// приоритет над близостью к прежнему состоянию.
/// `MATH.md` §16: user hints (`ArcCcw`, `TangentInside`, …) take priority over
/// proximity to the previous state.
///
/// # Единицы / Units
/// Безразмерные признаки. / Dimensionless flags.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BranchHint {
    /// Дуга против часовой стрелки. / Counter-clockwise arc.
    ArcCcw,
    /// Дуга по часовой стрелке. / Clockwise arc.
    ArcCw,
    /// Внутреннее касание. / Internal tangency.
    TangentInside,
    /// Внешнее касание. / External tangency.
    TangentOutside,
    /// Выбирать ближайшую ветвь. / Choose the nearest branch.
    PreferNearest,
    /// Зеркальная ветвь. / Mirrored branch.
    Mirror(bool),
}

/// Набор подсказок по сущностям. / Per-entity hint set.
///
/// # Математика / Math
/// `MATH.md` §16: подсказка привязана к сущности и переопределяет близость.
/// `MATH.md` §16: a hint is bound to an entity and overrides proximity.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Методы ошибок не возвращают. / The methods return no errors.
#[derive(Clone, Debug, Default)]
pub struct HintSet {
    /// Детерминированное отображение сущность → подсказка.
    /// Deterministic entity → hint map.
    pub map: DetMap<EntityId, BranchHint>,
}

impl HintSet {
    /// Подсказка для сущности. / Hint for an entity.
    ///
    /// # Математика / Math
    /// `MATH.md` §16: приоритет подсказки над близостью.
    /// `MATH.md` §16: hint priority over proximity.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает: отсутствие подсказки даёт `None`.
    /// Returns no errors: a missing hint yields `None`.
    pub fn get(&self, e: EntityId) -> Option<BranchHint> {
        self.map.get(&e).copied()
    }

    /// Установить подсказку для сущности. / Set a hint for an entity.
    ///
    /// # Математика / Math
    /// `MATH.md` §16: повторная установка замещает прежнюю подсказку.
    /// `MATH.md` §16: setting again replaces the previous hint.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает. / Returns no errors.
    pub fn set(&mut self, e: EntityId, h: BranchHint) {
        self.map.insert(e, h);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_constraints::TangentSide;

    /// Соответствие подсказки стороне касания. / Hint-to-tangent-side correspondence.
    /// `MATH.md` §16: Internal/External — часть подписи ветви.
    /// `MATH.md` §16: Internal/External is part of the branch signature.
    fn side_of(h: BranchHint) -> Option<TangentSide> {
        match h {
            BranchHint::TangentInside => Some(TangentSide::Internal),
            BranchHint::TangentOutside => Some(TangentSide::External),
            _ => None,
        }
    }

    #[test]
    fn empty_hint_set_has_no_hints() {
        let s = HintSet::default();
        assert_eq!(s.map.len(), 0);
    }

    #[test]
    fn tangent_hints_map_to_sides() {
        assert!(matches!(
            side_of(BranchHint::TangentInside),
            Some(TangentSide::Internal)
        ));
        assert!(matches!(
            side_of(BranchHint::TangentOutside),
            Some(TangentSide::External)
        ));
        assert!(side_of(BranchHint::PreferNearest).is_none());
    }

    #[test]
    fn mirror_hint_carries_flag() {
        assert_eq!(BranchHint::Mirror(true), BranchHint::Mirror(true));
        assert_ne!(BranchHint::Mirror(true), BranchHint::Mirror(false));
    }
}
