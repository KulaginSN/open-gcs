// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/variable.rs
// Назначение: переменная решателя и её статус определённости.
// Purpose   : a solver variable and its definiteness status.
//
// Математика: MATH.md §1 (внутренние единицы), §3 (масштабирование)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

/// Статус переменной в системе решения. / A variable's status in the solve system.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: enumeration.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum VarStatus {
    /// Свободная неизвестная решателя. / A free solver unknown.
    Free,
    /// Зафиксирована пользователем (не меняется решателем).
    /// Fixed by the user (not changed by the solver).
    Fixed,
    /// Ведомая величина (вычисляется выражением/ограничением).
    /// Driven quantity (computed by an expression/constraint).
    Driven,
    /// Производная от других переменных. / Derived from other variables.
    Derived,
}

/// Переменная решателя: значение, статус, масштаб и границы.
/// A solver variable: value, status, scale and bounds.
///
/// # Единицы / Units
/// `value`/`bounds` во внутренних безразмерных единицах (мм, рад); `scale` —
/// множитель масштабирования к единицам длины модели (`MATH.md` §3).
/// `value`/`bounds` in internal dimensionless units (mm, rad); `scale` is the
/// scaling factor to model length units (`MATH.md` §3).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Variable {
    /// Текущее значение. / Current value.
    pub value: f64,
    /// Статус определённости. / Definiteness status.
    pub status: VarStatus,
    /// Масштаб переменной (>0). / Variable scale (>0).
    pub scale: f64,
    /// Границы `(lo, hi)`; `lo > hi` означает отсутствие границ.
    /// Bounds `(lo, hi)`; `lo > hi` means unbounded.
    pub bounds: (f64, f64),
}

impl Default for Variable {
    /// Свободная переменная нулевого значения, единичного масштаба, без границ.
    /// A free variable of zero value, unit scale, unbounded.
    fn default() -> Self {
        Self {
            value: 0.0,
            status: VarStatus::Free,
            scale: 1.0,
            bounds: (1.0, -1.0),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{VarStatus, Variable};

    #[test]
    fn var_status_variants_are_distinct() {
        let all = [
            VarStatus::Free,
            VarStatus::Fixed,
            VarStatus::Driven,
            VarStatus::Derived,
        ];
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate() {
                assert_eq!(a == b, i == j);
            }
        }
    }

    #[test]
    fn variable_default_is_free_unit_unbounded() {
        let v = Variable::default();
        assert_eq!(v.status, VarStatus::Free);
        assert_eq!(v.value, 0.0);
        assert_eq!(v.scale, 1.0);
        assert!(v.bounds.0 > v.bounds.1);
    }

    #[test]
    fn variable_clone_and_eq() {
        let v = Variable {
            value: 2.5,
            status: VarStatus::Fixed,
            scale: 10.0,
            bounds: (-1.0, 1.0),
        };
        assert_eq!(v.clone(), v);
    }
}
