// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/matcher.rs
// Назначение: сопоставление подсистемы аналитическому шаблону и сборка вызова.
// Purpose   : matching a subsystem to an analytic pattern and building the invocation.
//
// Математика: MATH.md §14 (шаблоны внутри блоков), §15 (замкнутые формы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущения:
// 1) `Model::constraint(id) -> Option<&dyn Constraint>`, `Model::params() -> &[f64]`.
// 2) Инвариант вызова: `params[i]` — текущее значение переменной `inputs[i]`
//    (порядок задан `Subsystem::inputs`). Шаблоны различаются парой
//    `(outputs.len(), params.len())` — таблица в `roots.rs`; варианты
//    `AnalyticPattern` не называются, так как их состав не прислан.
// 2) Invocation invariant: `params[i]` is the current value of `inputs[i]`
//    (order given by `Subsystem::inputs`). Patterns are distinguished by the pair
//    `(outputs.len(), params.len())` — see the table in `roots.rs`; the
//    `AnalyticPattern` variants are not named because their list was not provided.

use core::mem::discriminant;

use ogcs_constraints::AnalyticPattern;
use ogcs_core::VarId;
use ogcs_decompose::Subsystem;
use ogcs_geometry::ParamLayout;
use ogcs_model::Model;

use crate::roots::arity_supported;

/// Вызов аналитического шаблона. / Analytic pattern invocation.
///
/// # Математика / Math
/// `MATH.md` §15: шаблон + числовые входы; все ветви перечисляет `roots`.
/// `MATH.md` §15: pattern plus numeric inputs; `roots` enumerates all branches.
///
/// # Единицы / Units
/// Безразмерные значения в порядке `inputs`. / Dimensionless values in `inputs` order.
#[derive(Clone)]
pub struct AnalyticInvocation {
    /// Распознанный шаблон. / Recognised pattern.
    pub pattern: AnalyticPattern,
    /// Входные переменные (известны). / Input variables (known).
    pub inputs: Vec<VarId>,
    /// Выходные переменные (определяются). / Output variables (to be determined).
    pub outputs: Vec<VarId>,
    /// Значения входов в том же порядке. / Input values in the same order.
    pub params: Vec<f64>,
}

/// Сопоставить подсистему шаблону. / Match a subsystem to a pattern.
///
/// # Математика / Math
/// `MATH.md` §14–§15: шаблон применим, если все ограничения блока дают один класс
/// замкнутой формы и арность входов/выходов соответствует таблице `roots`.
/// `MATH.md` §14–§15: a pattern applies if all block constraints yield the same
/// closed-form class and the input/output arity matches the `roots` table.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: несопоставленная подсистема даёт `None`.
/// Returns no errors: an unmatched subsystem yields `None`.
pub fn match_subsystem(
    sub: &Subsystem,
    m: &Model,
    l: &ParamLayout,
) -> Option<AnalyticInvocation> {
    if sub.eqs.is_empty() || sub.outputs.is_empty() {
        return None;
    }
    let mut pattern: Option<AnalyticPattern> = None;
    for &cid in &sub.eqs {
        let c = m.constraint(cid)?;
        if c.is_driven() {
            return None;
        }
        let hint = c.analytic_hint()?;
        match &pattern {
            None => pattern = Some(hint),
            Some(p) => {
                if discriminant(p) != discriminant(&hint) {
                    return None;
                }
            }
        }
    }
    let pattern = pattern?;
    let values = m.params();
    let mut params = Vec::with_capacity(sub.inputs.len());
    for &v in &sub.inputs {
        let idx = l.index_of(v);
        let value = values.get(idx).copied()?;
        if !value.is_finite() {
            return None;
        }
        params.push(value);
    }
    if !arity_supported(sub.outputs.len(), params.len()) {
        return None;
    }
    Some(AnalyticInvocation {
        pattern,
        inputs: sub.inputs.clone(),
        outputs: sub.outputs.clone(),
        params,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unsupported_arity_is_not_matched() {
        assert!(!arity_supported(0, 0));
        assert!(!arity_supported(2, 3));
        assert!(arity_supported(2, 6));
    }
}
