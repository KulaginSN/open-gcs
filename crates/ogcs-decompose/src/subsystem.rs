// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/subsystem.rs
// Назначение: минимальная подзадача (блок) декомпозиции и общие безопасные хелперы доступа.
// Purpose   : minimal subproblem (block) of the decomposition and shared safe access helpers.
//
// Математика: MATH.md §13 (структурный DOF), §14 (порядок декомпозиции)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_constraints::AnalyticPattern;
use ogcs_core::{ConstraintId, Error, Result, VarId};

/// Тип подсистемы: определяет, какой исполнитель её обрабатывает.
/// Subsystem kind: determines which executor handles it.
///
/// # Математика / Math
/// `MATH.md` §14: порядок «компоненты → DM → BTF → кластеры и аналитика».
/// `MATH.md` §14: order "components → DM → BTF → clusters and analytics".
///
/// # Единицы / Units
/// Безразмерные индексы и идентификаторы. / Dimensionless indices and identifiers.
#[derive(Clone)]
pub enum SubsystemKind {
    /// Плоский эскиз, решается в локальных координатах рабочей плоскости.
    /// Planar sketch, solved in local workplane coordinates.
    Sketch2D,
    /// Система тел со штангами/шарнирами (Tay–Whiteley).
    /// Body-bar/body-hinge system (Tay–Whiteley).
    BodyBar3D,
    /// Жёсткий кластер: внутренняя геометрия не меняется.
    /// Rigid cluster: internal geometry does not change.
    Rigid,
    /// Замкнутая форма; ветви выбирает `ogcs-branch`.
    /// Closed form; branches are chosen by `ogcs-branch`.
    Analytic(AnalyticPattern),
    /// Неприводимый блок: численный решатель (LM).
    /// Irreducible block: numerical solver (LM).
    Numeric,
    /// Блок управляемых (driven) выражений.
    /// Block of driven expressions.
    Expression,
}

/// Минимальная подзадача: переменные, ограничения, входы и выходы.
/// Minimal subproblem: variables, constraints, inputs and outputs.
///
/// # Математика / Math
/// `MATH.md` §13: блок BTF/SCC двудольного графа «уравнения ↔ переменные».
/// `MATH.md` §13: a BTF/SCC block of the bipartite "equations ↔ variables" graph.
///
/// # Единицы / Units
/// Идентификаторы безразмерны. / Identifiers are dimensionless.
///
/// # Ошибки / Errors
/// Тип сам ошибок не порождает; проверки целостности — в `structural_decompose`.
/// The type itself raises no errors; integrity checks live in `structural_decompose`.
#[derive(Clone)]
pub struct Subsystem {
    /// Локальный номер блока внутри компоненты (перенумеруется при слиянии).
    /// Local block number inside a component (renumbered on merge).
    pub id: u32,
    /// Класс блока. / Block class.
    pub kind: SubsystemKind,
    /// Все переменные, входящие в уравнения блока.
    /// All variables appearing in the block equations.
    pub vars: Vec<VarId>,
    /// Ограничения блока. / Constraints of the block.
    pub eqs: Vec<ConstraintId>,
    /// Переменные, определённые ранее (входы). / Variables defined earlier (inputs).
    pub inputs: Vec<VarId>,
    /// Переменные, определяемые этим блоком. / Variables determined by this block.
    pub outputs: Vec<VarId>,
}

impl Subsystem {
    /// Число переменных блока. / Number of variables of the block.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: структурный подсчёт, не численный ранг.
    /// `MATH.md` §13: structural counting, not numerical rank.
    pub fn n_vars(&self) -> usize {
        self.vars.len()
    }

    /// Число ограничений блока. / Number of constraints of the block.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: строки двудольного графа — невязки; здесь считает ограничения.
    /// `MATH.md` §13: bipartite rows are residuals; here constraints are counted.
    pub fn n_eqs(&self) -> usize {
        self.eqs.len()
    }

    /// Квадратность по числу ограничений и переменных.
    /// Squareness by the number of constraints and variables.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: быстрый структурный признак; точный ранг — RRQR/SVD (§9–§10).
    /// `MATH.md` §13: fast structural test; exact rank via RRQR/SVD (§9–§10).
    pub fn is_square(&self) -> bool {
        self.n_vars() == self.n_eqs()
    }
}

/// Безопасный доступ к элементу копируемого среза.
/// Safe access to an element of a slice of copyable values.
///
/// # Ошибки / Errors
/// `InvalidModel` — индекс вне диапазона. / `InvalidModel` — index out of range.
pub(crate) fn at<T: Copy>(slice: &[T], i: usize) -> Result<T> {
    match slice.get(i) {
        Some(v) => Ok(*v),
        None => Err(Error::InvalidModel("decompose: index out of range")),
    }
}

/// Безопасный доступ по ссылке. / Safe access by reference.
///
/// # Ошибки / Errors
/// `InvalidModel` — индекс вне диапазона. / `InvalidModel` — index out of range.
pub(crate) fn ref_at<T>(slice: &[T], i: usize) -> Result<&T> {
    match slice.get(i) {
        Some(v) => Ok(v),
        None => Err(Error::InvalidModel("decompose: index out of range")),
    }
}

/// Безопасный доступ по изменяемой ссылке. / Safe mutable access.
///
/// # Ошибки / Errors
/// `InvalidModel` — индекс вне диапазона. / `InvalidModel` — index out of range.
pub(crate) fn ref_mut_at<T>(slice: &mut [T], i: usize) -> Result<&mut T> {
    match slice.get_mut(i) {
        Some(v) => Ok(v),
        None => Err(Error::InvalidModel("decompose: index out of range")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn empty_sub() -> Subsystem {
        Subsystem {
            id: 0,
            kind: SubsystemKind::Numeric,
            vars: Vec::new(),
            eqs: Vec::new(),
            inputs: Vec::new(),
            outputs: Vec::new(),
        }
    }

    #[test]
    fn empty_subsystem_counts_are_zero_and_square() {
        let s = empty_sub();
        assert_eq!(s.n_vars(), 0);
        assert_eq!(s.n_eqs(), 0);
        assert!(s.is_square());
    }

    #[test]
    fn access_helpers_reject_out_of_range() {
        let v = [1u32, 2, 3];
        assert!(at(&v, 3).is_err());
        assert!(ref_at(&v, 3).is_err());
        assert_eq!(at(&v, 1).unwrap(), 2);
        let mut w = [1u32, 2];
        assert!(ref_mut_at(&mut w, 5).is_err());
    }
}
