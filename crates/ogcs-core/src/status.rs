// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/status.rs
// Назначение: статусы решения блока/модели и статусы сущностей.
// Purpose   : solve statuses for a block/model and entity statuses.
//
// Математика: MATH.md §12.12 (сходимость/расходимость), §13 (DOF) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0.

/// Итог решения (модели или блока). / Outcome of a solve (model or block).
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: enumeration.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SolveStatus {
    /// Все невязки в допуске. / All residuals within tolerance.
    Solved,
    /// Часть блоков решена, проблемные изолированы.
    /// Some blocks solved, problematic ones isolated.
    PartiallySolved,
    /// Не хватает ограничений. / Not enough constraints.
    Underconstrained,
    /// Есть избыточные ограничения. / Redundant constraints present.
    Overconstrained,
    /// Ограничения противоречивы. / Constraints are contradictory.
    Conflicting,
    /// Итерации расходятся. / Iterations diverge.
    Diverged,
    /// Исчерпан бюджет; возвращён лучший частичный шаг.
    /// Budget exhausted; the best partial step is returned.
    Timeout,
    /// Отменено пользователем. / Cancelled by the user.
    Cancelled,
    /// Модель некорректна (NaN, висячие ссылки). / Invalid model (NaN, dangling refs).
    Invalid,
}

/// Статус определённости сущности. / Definiteness status of an entity.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: enumeration.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EntityStatus {
    /// Определена однозначно. / Uniquely defined.
    WellDefined,
    /// Не хватает ограничений. / Under-defined.
    UnderDefined,
    /// Ограничений больше, чем нужно. / Over-defined.
    OverDefined,
    /// Участвует в противоречии. / Participates in a conflict.
    Conflicting,
    /// Зафиксирована пользователем. / Fixed by the user.
    Fixed,
    /// Ведомая (вычисляемая) величина. / Driven (computed) quantity.
    Driven,
}

#[cfg(test)]
mod tests {
    use super::{EntityStatus, SolveStatus};
    use alloc::format;

    #[test]
    fn solve_status_variants_are_distinct() {
        let all = [
            SolveStatus::Solved,
            SolveStatus::PartiallySolved,
            SolveStatus::Underconstrained,
            SolveStatus::Overconstrained,
            SolveStatus::Conflicting,
            SolveStatus::Diverged,
            SolveStatus::Timeout,
            SolveStatus::Cancelled,
            SolveStatus::Invalid,
        ];
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate() {
                assert_eq!(a == b, i == j);
            }
        }
    }

    #[test]
    fn entity_status_variants_are_distinct() {
        let all = [
            EntityStatus::WellDefined,
            EntityStatus::UnderDefined,
            EntityStatus::OverDefined,
            EntityStatus::Conflicting,
            EntityStatus::Fixed,
            EntityStatus::Driven,
        ];
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate() {
                assert_eq!(a == b, i == j);
            }
        }
    }

    #[test]
    fn statuses_are_copy_and_debuggable() {
        let s = SolveStatus::Timeout;
        let copy = s;
        assert_eq!(s, copy);
        assert!(!format!("{s:?}").is_empty());
        let e = EntityStatus::Driven;
        assert!(!format!("{e:?}").is_empty());
    }
}
