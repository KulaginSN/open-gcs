// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-expr (уровень 3)
// Файл   : src/table.rs
// Назначение: параметры модели, таблица параметров и конфигурации.
// Purpose   : model parameters, the parameter table and configurations.
//
// Математика: MATH.md §13 (топологический порядок вычисления), §1 (размерности)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::compile::Program;
use crate::units::Dim;
use ogcs_core::{Arena, DetMap, Error, ParamId, ParamTag, Result};

/// Параметр модели: имя, значение, необязательное выражение и размерность.
/// A model parameter: name, value, optional expression and dimension.
///
/// # Единицы / Units
/// `value` во внутренних единицах (мм, рад); `dim` — метаданные размерности.
/// `value` in internal units (mm, rad); `dim` is dimension metadata.
#[derive(Debug, Clone)]
pub struct Param {
    /// Имя параметра. / Parameter name.
    pub name: String,
    /// Текущее значение (внутренние единицы). / Current value (internal units).
    pub value: f64,
    /// Выражение, задающее параметр, либо `None` (свободный параметр).
    /// Expression defining the parameter, or `None` (a free parameter).
    pub expr: Option<Program>,
    /// Размерность параметра. / Parameter dimension.
    pub dim: Dim,
}

/// Таблица параметров на арене со стабильными `ParamId`.
/// Parameter table on an arena with stable `ParamId`s.
///
/// # Детерминизм / Determinism
/// Обход арены — по возрастанию индексов слотов. / Arena walk is in ascending slot order.
#[derive(Debug, Default, Clone)]
pub struct ParamTable {
    /// Арена параметров. / The parameter arena.
    pub params: Arena<Param, ParamTag>,
}

/// Конфигурация: именованный набор переопределений значений параметров.
/// A configuration: a named set of parameter-value overrides.
///
/// # Детерминизм / Determinism
/// `overrides` — `DetMap`, обход по возрастанию `ParamId`.
/// `overrides` is a `DetMap`, iterated in ascending `ParamId` order.
#[derive(Debug, Clone, Default)]
pub struct Configuration {
    /// Имя конфигурации. / Configuration name.
    pub name: String,
    /// Переопределения значений. / Value overrides.
    pub overrides: DetMap<ParamId, f64>,
}

impl ParamTable {
    /// Вычисляет все параметры с выражениями в топологическом порядке.
    /// Evaluates every parameter that has an expression in topological order.
    ///
    /// Ациклические зависимости считаются до геометрии; цикл даёт `ExprCycle`.
    /// Acyclic dependencies are computed before geometry; a cycle yields `ExprCycle`.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: топологический порядок (Кан), итеративно, без рекурсии.
    /// `MATH.md` §13: topological order (Kahn), iterative, no recursion.
    ///
    /// # Ошибки / Errors
    /// `Error::ExprCycle` при цикле; `Error::InvalidModel` при неконечном результате.
    /// `Error::ExprCycle` on a cycle; `Error::InvalidModel` on a non-finite result.
    pub fn evaluate_all(&mut self) -> Result<()> {
        let order = crate::dependency::DepGraph::build(self).topo_order()?;
        // Рабочий буфер значений, индексированный индексом слота арены.
        // Working value buffer indexed by arena slot index.
        let mut size = 0usize;
        for (id, _) in self.params.iter() {
            size = size.max(id.index().saturating_add(1));
        }
        let mut values: Vec<f64> = vec![0.0; size];
        for (id, p) in self.params.iter() {
            if let Some(slot) = values.get_mut(id.index()) {
                *slot = p.value;
            }
        }
        let mut results: Vec<Option<f64>> = vec![None; size];
        let mut stack: Vec<f64> = Vec::new();
        // Фаза 1: читаем программы и считаем значения (неизменяемые заимствования).
        // Phase 1: read programs and compute values (immutable borrows).
        for id in &order {
            if let Some(p) = self.params.get(*id) {
                if let Some(prog) = &p.expr {
                    let v = crate::eval::eval(prog, &values, &mut stack);
                    if !v.is_finite() {
                        return Err(Error::InvalidModel("non-finite parameter value"));
                    }
                    if let Some(slot) = values.get_mut(id.index()) {
                        *slot = v;
                    }
                    if let Some(slot) = results.get_mut(id.index()) {
                        *slot = Some(v);
                    }
                }
            }
        }
        // Фаза 2: записываем значения в арену (изменяемые заимствования).
        // Phase 2: write values into the arena (mutable borrows).
        for id in &order {
            if let Some(Some(v)) = results.get(id.index()).copied() {
                if let Some(p) = self.params.get_mut(*id) {
                    p.value = v;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{Configuration, Param, ParamTable};
    use crate::ast::{BinOp, Expr};
    use crate::compile::compile;
    use crate::units::Dim;
    use ogcs_core::{Error, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn free_param(t: &mut ParamTable, name: &str, value: f64) -> ogcs_core::ParamId {
        t.params.insert(Param {
            name: name.into(),
            value,
            expr: None,
            dim: Dim::default(),
        })
    }

    #[test]
    fn evaluate_all_topological_chain() {
        let mut t = ParamTable::default();
        let d2 = free_param(&mut t, "d2", 3.0);
        // d1 = 2*d2 + 5 → 11. / d1 = 2*d2 + 5 → 11.
        let e = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Binary(
                BinOp::Mul,
                Box::new(Expr::Const(2.0)),
                Box::new(Expr::Param(d2)),
            )),
            Box::new(Expr::Const(5.0)),
        );
        let prog = compile(&e, &t).unwrap();
        let d1 = t.params.insert(Param {
            name: "d1".into(),
            value: 0.0,
            expr: Some(prog),
            dim: Dim::default(),
        });
        t.evaluate_all().unwrap();
        assert!(close(t.params.get(d1).unwrap().value, 11.0));
    }

    #[test]
    fn evaluate_all_cycle_errors() {
        let mut t = ParamTable::default();
        let a = free_param(&mut t, "a", 1.0);
        let b = free_param(&mut t, "b", 1.0);
        // a = b + 1, b = a + 1 → цикл. / a = b + 1, b = a + 1 → cycle.
        let ea = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Param(b)),
            Box::new(Expr::Const(1.0)),
        );
        let eb = Expr::Binary(
            BinOp::Add,
            Box::new(Expr::Param(a)),
            Box::new(Expr::Const(1.0)),
        );
        let pa = compile(&ea, &t).unwrap();
        let pb = compile(&eb, &t).unwrap();
        t.params.get_mut(a).unwrap().expr = Some(pa);
        t.params.get_mut(b).unwrap().expr = Some(pb);
        assert!(matches!(t.evaluate_all(), Err(Error::ExprCycle(_))));
    }

    #[test]
    fn evaluate_all_free_params_unchanged() {
        let mut t = ParamTable::default();
        let x = free_param(&mut t, "x", 7.0);
        t.evaluate_all().unwrap();
        assert!(close(t.params.get(x).unwrap().value, 7.0));
    }

    #[test]
    fn configuration_default_is_empty() {
        let c = Configuration::default();
        assert!(c.name.is_empty());
        assert!(c.overrides.is_empty());
    }

    #[test]
    fn param_table_default_is_empty() {
        let t = ParamTable::default();
        assert!(t.params.is_empty());
    }
}
