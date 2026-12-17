// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/interference.rs
// Назначение: интерфейс к внешнему детектору столкновений САПР.
// Purpose   : interface to the host CAD collision detector.
//
// Математика: — (геометрия столкновений вне решателя)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::BodyId;

/// Детектор столкновений, реализуемый САПР-потребителем.
/// Collision detector implemented by the host CAD.
///
/// # Математика / Math
/// Собственной геометрии столкновений решатель не содержит: проверка делегируется
/// внешнему детектору (раздел «Назначение» модуля).
/// The solver has no collision geometry of its own: the check is delegated to an
/// external detector (see the module purpose).
///
/// # Единицы / Units
/// `state` — безразмерный вектор параметров модели.
/// `state` is the dimensionless model parameter vector.
///
/// # Ошибки / Errors
/// Метод не возвращает ошибок: при невозможности проверки реализация обязана
/// вернуть `false` (нет подтверждённого пересечения).
/// The method returns no errors: when the check is impossible the implementation
/// must return `false` (no confirmed intersection).
pub trait InterferenceDetector {
    /// Пересекаются ли тела `a` и `b` в состоянии `state`.
    /// Whether bodies `a` and `b` intersect in `state`.
    fn intersects(&self, a: BodyId, b: BodyId, state: &[f64]) -> bool;
}

#[cfg(test)]
mod tests {
    use super::*;

    struct NeverIntersects;

    impl InterferenceDetector for NeverIntersects {
        fn intersects(&self, _a: BodyId, _b: BodyId, _state: &[f64]) -> bool {
            false
        }
    }

    struct AlwaysIntersects;

    impl InterferenceDetector for AlwaysIntersects {
        fn intersects(&self, _a: BodyId, _b: BodyId, state: &[f64]) -> bool {
            !state.is_empty()
        }
    }

    #[test]
    fn conservative_detector_reports_no_intersection() {
        let d = NeverIntersects;
        assert!(!d.intersects(BodyId::default(), BodyId::default(), &[1.0]));
    }

    #[test]
    fn detector_can_use_state() {
        let d = AlwaysIntersects;
        assert!(!d.intersects(BodyId::default(), BodyId::default(), &[]));
        assert!(d.intersects(BodyId::default(), BodyId::default(), &[0.0]));
    }
}
