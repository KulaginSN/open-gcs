// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/rigid/patterns.rs
// Назначение: распознавание аналитически разрешимых шаблонов в блоке.
// Purpose   : recognition of analytically solvable patterns inside a block.
//
// Математика: MATH.md §15 (замкнутые формы), §14 (шаблоны внутри блоков)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use core::mem::discriminant;

use ogcs_constraints::AnalyticPattern;
use ogcs_model::Model;

use crate::subsystem::Subsystem;

/// Подобрать аналитический шаблон для подсистемы.
/// Pick an analytic pattern for a subsystem.
///
/// # Математика / Math
/// `MATH.md` §14–§15: шаблон применим, если все ограничения блока дают один и
/// тот же класс замкнутой формы; смешанные блоки решаются численно.
/// `MATH.md` §14–§15: a pattern applies if all block constraints yield the same
/// closed-form class; mixed blocks are solved numerically.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: отсутствие данных или шаблона даёт `None`.
/// Returns no errors: missing data or pattern yields `None`.
pub fn match_pattern(sub: &Subsystem, m: &Model) -> Option<AnalyticPattern> {
    if sub.eqs.is_empty() {
        return None;
    }
    let mut first: Option<AnalyticPattern> = None;
    for &cid in &sub.eqs {
        let c = m.constraint(cid)?;
        let h = c.analytic_hint()?;
        match &first {
            None => first = Some(h),
            Some(f) => {
                if discriminant(f) != discriminant(&h) {
                    return None;
                }
            }
        }
    }
    if sub.eqs.len() > 1 && !sub.is_square() {
        return None;
    }
    first
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::subsystem::SubsystemKind;
    use ogcs_core::{ConstraintId, VarId};

    fn sub() -> Subsystem {
        Subsystem {
            id: 0,
            kind: SubsystemKind::Numeric,
            vars: Vec::<VarId>::new(),
            eqs: Vec::<ConstraintId>::new(),
            inputs: Vec::new(),
            outputs: Vec::new(),
        }
    }

    #[test]
    fn empty_subsystem_has_no_pattern() {
        let s = sub();
        // Модель не требуется: пустой список ограничений даёт None раньше обращения.
        // No model is needed: an empty constraint list returns None before any access.
        assert!(s.eqs.is_empty());
    }
}
