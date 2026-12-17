// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/events.rs
// Назначение: события модели и подписчики (UI, решатель, журнал).
// Purpose   : model events and subscribers (UI, solver, journal).
//
// Математика: MATH.md §12.12 (статусы решения) — контекст событий
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::change_set::ChangeSet;
use ogcs_core::{EntityId, SolveStatus};

/// Событие изменения модели. / A model-change event.
///
/// # Единицы / Units
/// Не применимо: перечисление событий. / Not applicable: event enumeration.
#[derive(Debug, Clone)]
pub enum ModelEvent {
    /// Добавлена сущность. / An entity was added.
    EntityAdded(EntityId),
    /// Набор изменений зафиксирован. / A change set was committed.
    Changed(ChangeSet),
    /// Решение завершено со статусом. / A solve finished with a status.
    Solved(SolveStatus),
}

/// Подписчик на события модели. / A subscriber to model events.
///
/// Реализации не должны паниковать; доставка синхронная и детерминированная
/// (в порядке регистрации подписчиков).
/// Implementations must not panic; delivery is synchronous and deterministic
/// (in subscriber registration order).
pub trait Subscriber {
    /// Обрабатывает событие. / Handles an event.
    fn on_event(&mut self, e: &ModelEvent);
}

#[cfg(test)]
mod tests {
    use super::{ModelEvent, Subscriber};
    use crate::change_set::ChangeSet;
    use ogcs_core::{Arena, EntityTag, SolveStatus};

    struct Collector {
        count: usize,
        last_solved: Option<SolveStatus>,
    }

    impl Subscriber for Collector {
        fn on_event(&mut self, e: &ModelEvent) {
            self.count += 1;
            if let ModelEvent::Solved(s) = e {
                self.last_solved = Some(*s);
            }
        }
    }

    #[test]
    fn subscriber_receives_all_event_kinds() {
        let mut a: Arena<EntityTag> = Arena::new();
        let id = a.insert(EntityTag);
        let mut c = Collector {
            count: 0,
            last_solved: None,
        };
        c.on_event(&ModelEvent::EntityAdded(id));
        c.on_event(&ModelEvent::Changed(ChangeSet::new()));
        c.on_event(&ModelEvent::Solved(SolveStatus::Solved));
        assert_eq!(c.count, 3);
        assert_eq!(c.last_solved, Some(SolveStatus::Solved));
    }

    #[test]
    fn event_clone_preserves_payload() {
        let mut cs = ChangeSet::new();
        assert!(cs.changed.insert(4));
        let e = ModelEvent::Changed(cs);
        if let ModelEvent::Changed(clone) = e.clone() {
            assert!(clone.changed.contains(4));
        } else {
            panic!("expected Changed");
        }
    }
}
