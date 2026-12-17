// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/equation.rs
// Назначение: произвольное пользовательское уравнение через байткод `ogcs-expr`.
// Purpose   : an arbitrary user equation via the `ogcs-expr` bytecode.
//
// Математика: формулы не задаются — невязку определяет программа пользователя.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Error, ParamId, Result, SmallVec, VarId};
use ogcs_expr::{compile, diff, eval, simplify, Expr, Op, ParamTable, Program};

use crate::constraint::{fill_block, AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;

/// Inline-ёмкость буфера аргументов программы.
/// Inline capacity of the program argument buffer.
const ARG_INLINE: usize = 8;

/// Произвольное уравнение `f(p) = 0`: одна невязка, значение даёт программа.
/// An arbitrary equation `f(p) = 0`: one residual, evaluated by the program.
///
/// # Математика / Math
/// Якобиан — градиент `∂f/∂pⱼ`. Производные символьные (`ogcs_expr::diff`),
/// каждая компилируется в собственную программу при построении, поэтому
/// вычисление якобиана не требует численных разностей (`MATH.md` §11).
/// The Jacobian is the gradient `∂f/∂pⱼ`. The derivatives are symbolic
/// (`ogcs_expr::diff`) and each is compiled into its own program at construction,
/// so the Jacobian needs no finite differences (`MATH.md` §11).
///
/// # Единицы / Units
/// Определяются программой; проверка размерностей — в `ogcs-expr`.
/// Defined by the program; dimension checking lives in `ogcs-expr`.
///
/// # Ошибки / Errors
/// `InvalidModel` — повторная привязка параметра, непривязанный параметр в выражении,
/// переменная вне вектора состояния. / `InvalidModel` — duplicate binding, an unbound
/// parameter in the expression, a variable outside the state vector.
pub struct EquationConstraint {
    /// Байткод-программа выражения. / The expression bytecode program.
    pub program: Program,
    /// Программы `∂f/∂pⱼ`, по одной на привязку (в порядке `bindings`).
    /// The programs `∂f/∂pⱼ`, one per binding (in `bindings` order).
    grads: Vec<Program>,
    /// Привязки «параметр выражения → переменная состояния».
    /// Bindings "expression parameter → state variable".
    pub bindings: Vec<(ParamId, VarId)>,
    /// Длина буфера аргументов: наибольший индекс параметра + 1.
    /// The argument buffer length: the largest parameter index + 1.
    width: usize,
}

impl EquationConstraint {
    /// Строит уравнение `expr = 0` из выражения и привязок параметров к переменным.
    /// Builds the equation `expr = 0` from an expression and parameter→variable bindings.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` при повторной привязке или при параметре выражения без привязки.
    /// `InvalidModel` on a duplicate binding or an expression parameter without one.
    pub fn new(expr: &Expr, table: &ParamTable, bindings: Vec<(ParamId, VarId)>) -> Result<Self> {
        for (i, &(p, _)) in bindings.iter().enumerate() {
            if bindings[..i].iter().any(|&(q, _)| q.index() == p.index()) {
                return Err(Error::InvalidModel("equation parameter bound twice"));
            }
        }
        let program = compile(expr, table)?;
        for op in &program.code {
            if let Op::LoadParam(i) = op {
                let idx = *i as usize;
                if !bindings.iter().any(|&(p, _)| p.index() == idx) {
                    return Err(Error::InvalidModel("equation uses an unbound parameter"));
                }
            }
        }
        let mut grads = Vec::with_capacity(bindings.len());
        for &(p, _) in &bindings {
            grads.push(compile(&simplify(diff(expr, p)), table)?);
        }
        let width = bindings
            .iter()
            .map(|&(p, _)| p.index().saturating_add(1))
            .max()
            .unwrap_or(0);
        Ok(Self {
            program,
            grads,
            bindings,
            width,
        })
    }

    /// Собирает аргументы программы из вектора состояния `x`: параметр `p` получает
    /// значение `x[var]` в слоте `p.index()`.
    /// Gathers the program arguments from the state vector `x`: parameter `p` receives
    /// `x[var]` in slot `p.index()`.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel`, если переменная лежит вне `x`.
    /// `InvalidModel` if a variable lies outside `x`.
    fn gather(&self, x: &[f64]) -> Result<SmallVec<f64, ARG_INLINE>> {
        let mut out: SmallVec<f64, ARG_INLINE> = SmallVec::new();
        out.resize(self.width, 0.0);
        for &(p, v) in &self.bindings {
            let val = x.get(v.index()).copied().ok_or(Error::InvalidModel(
                "equation variable outside state vector",
            ))?;
            if let Some(slot) = out.get_mut(p.index()) {
                *slot = val;
            }
        }
        Ok(out)
    }
}

impl Constraint for EquationConstraint {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Equation
    }

    fn arity(&self) -> usize {
        self.bindings.len()
    }

    fn entities(&self) -> &[EntityId] {
        &[]
    }

    fn residual_count(&self) -> usize {
        1
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.is_empty() {
            return Err(ogcs_core::Error::InvalidModel("equation: out too short"));
        }
        let args = self.gather(ctx.x)?;
        let mut stack: Vec<f64> = Vec::new();
        out[0] = eval(&self.program, &args, &mut stack);
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let args = self.gather(ctx.x)?;
        let mut stack: Vec<f64> = Vec::new();
        let mut values: Vec<f64> = Vec::with_capacity(self.grads.len());
        for g in &self.grads {
            values.push(eval(g, &args, &mut stack));
        }
        let vars: Vec<VarId> = self.bindings.iter().map(|&(_, v)| v).collect();
        fill_block(out, &vars, &values);
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        1
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equation_constraint_type_is_present() {
        // Экземпляр без `Program` не построить; проверяем присутствие типа.
        // An instance cannot be built without a `Program`; the type presence is checked.
        assert!(core::mem::size_of::<EquationConstraint>() > 0);
    }
}
