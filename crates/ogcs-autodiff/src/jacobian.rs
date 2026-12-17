// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-autodiff (уровень 1)
// Файл   : src/jacobian.rs
// Назначение: сборка разреженного якобиана блока через тонкие абстракции.
// Purpose   : sparse block Jacobian assembly through thin abstractions.
//
// Математика: MATH.md §11 (сборка якобиана), §10 (COO), §19 (горячий цикл сборки)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-sparse.

use core::ops::Range;
use ogcs_core::{EntityId, Result, SmallVec, VarId};
use ogcs_sparse::Coo;

/// Плотный блок якобиана: строки блока и его столбцы-переменные.
/// A dense Jacobian block: the block rows and its variable columns.
///
/// # Математика / Math
/// `MATH.md` §11: значения хранятся построчно,
/// `values[r * vars.len() + k] = ∂r_r/∂x_{vars[k]}`.
/// `MATH.md` §11: values are row-major,
/// `values[r * vars.len() + k] = ∂r_r/∂x_{vars[k]}`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины (немасштабированные невязки).
/// Dimensionless internal quantities (unscaled residuals).
///
/// # Память / Memory
/// Inline-ёмкость `SmallVec`: типовой блок не аллоцирует (A8).
/// `SmallVec` inline capacity: a typical block does not allocate (A8).
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct JacobianBlock {
    /// Индекс первой строки блока в общей матрице.
    /// Index of the block's first row in the global matrix.
    pub row0: usize,
    /// Переменные-столбцы блока. / The block's variable columns.
    pub vars: SmallVec<VarId, 8>,
    /// Значения построчно. / Row-major values.
    pub values: SmallVec<f64, 32>,
}

/// Раскладка переменных: индекс столбца и диапазон сущности.
/// Variable layout: the column index and an entity's range.
///
/// Реализуется верхними уровнями (`ParamLayout` → `VarLayout`).
/// Implemented by upper levels (`ParamLayout` → `VarLayout`).
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// Неизвестная переменная обозначается `usize::MAX` (сигнатура без `Result`).
/// An unknown variable is denoted by `usize::MAX` (the signature has no `Result`).
pub trait VarLayout {
    /// Индекс столбца переменной либо `usize::MAX`.
    /// The variable's column index, or `usize::MAX`.
    fn index_of(&self, v: VarId) -> usize;
    /// Диапазон столбцов сущности. / The entity's column range.
    fn entity_range(&self, e: EntityId) -> Range<usize>;
}

/// Блок невязок: список переменных и его якобиан.
/// A residual block: its variable list and Jacobian.
///
/// Реализуется верхними уровнями (`Constraint` → `ResidualBlock`).
/// Implemented by upper levels (`Constraint` → `ResidualBlock`).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Реализация обязана заполнить `row0`, `vars` и `values` и вернуть типизированную
/// ошибку при отказе.
/// An implementation must fill `row0`, `vars` and `values`, and return a typed
/// error on failure.
pub trait ResidualBlock {
    /// Переменные блока. / The block's variables.
    fn vars(&self) -> &[VarId];
    /// Заполняет якобиан блока. / Fills the block Jacobian.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — некорректный вход; `Numerical` — отказ вычисления.
    /// `InvalidModel` — invalid input; `Numerical` — evaluation failure.
    fn jacobian(&self, x: &[f64], out: &mut JacobianBlock) -> Result<()>;
}

/// Сборщик COO: отображает переменные блока в глобальные столбцы.
/// COO assembler: maps block variables to global columns.
///
/// # Математика / Math
/// `MATH.md` §10: COO-сборка; дубликаты суммируются позже в `Coo::to_csr`.
/// `MATH.md` §10: COO assembly; duplicates are summed later in `Coo::to_csr`.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Память / Memory
/// Буфер `Coo` принадлежит вызывающему и переиспользуется (A8).
/// The `Coo` buffer belongs to the caller and is reused (A8).
///
/// # Ошибки / Errors
/// Паник нет; неизвестные переменные пропускаются.
/// No panics; unknown variables are skipped.
pub struct JacobianBuilder<'a> {
    /// Буфер сборки. / The assembly buffer.
    coo: &'a mut Coo,
    /// Раскладка переменных. / The variable layout.
    layout: &'a dyn VarLayout,
}

impl<'a> JacobianBuilder<'a> {
    /// Создаёт сборщик над буфером и раскладкой.
    /// Creates an assembler over a buffer and a layout.
    pub fn new(coo: &'a mut Coo, layout: &'a dyn VarLayout) -> Self {
        Self { coo, layout }
    }

    /// Добавляет блок: `values` построчно, ширина = `vars.len()`.
    /// Adds a block: `values` are row-major with width `vars.len()`.
    ///
    /// # Сложность / Complexity
    /// O(строк·столбцов), без аллокаций при достаточной ёмкости `Coo`.
    /// O(rows·cols), allocation-free with sufficient `Coo` capacity.
    ///
    /// # Вырождения / Degeneracies
    /// Пустой список переменных или `usize::MAX` от раскладки → элемент пропускается.
    /// An empty variable list or `usize::MAX` from the layout skips the entry.
    pub fn add_block(&mut self, row0: usize, vars: &[VarId], values: &[f64]) {
        let nv = vars.len();
        if nv == 0 {
            return;
        }
        let rows = values.len() / nv;
        for r in 0..rows {
            let row = row0.saturating_add(r);
            for (k, &v) in vars.iter().enumerate() {
                let col = self.layout.index_of(v);
                if col == usize::MAX {
                    continue;
                }
                let idx = r.saturating_mul(nv).saturating_add(k);
                let value = values.get(idx).copied().unwrap_or(0.0);
                self.coo.push(row, col, value);
            }
        }
    }
}

/// Собирает якобиан из блоков невязок в COO.
/// Assembles the Jacobian from residual blocks into COO.
///
/// # Математика / Math
/// `MATH.md` §11: сборка разреженного якобиана; `MATH.md` §10: COO.
/// `MATH.md` §11: sparse Jacobian assembly; `MATH.md` §10: COO.
///
/// # Сложность / Complexity
/// O(суммы nnz блоков); буфер блока переиспользуется, аллокаций в цикле нет
/// при inline-ёмкости `SmallVec`.
/// O(total block nnz); the block buffer is reused, no allocations inside the
/// loop while within the `SmallVec` inline capacity.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Ошибка любого блока возвращается немедленно; `out` очищается перед сборкой.
/// Any block error is returned immediately; `out` is cleared before assembly.
pub fn assemble(
    blocks: &[&dyn ResidualBlock],
    x: &[f64],
    layout: &dyn VarLayout,
    out: &mut Coo,
) -> Result<()> {
    out.clear();
    let mut builder = JacobianBuilder::new(out, layout);
    let mut block = JacobianBlock::default();
    for b in blocks {
        block.row0 = 0;
        block.vars.clear();
        block.values.clear();
        b.jacobian(x, &mut block)?;
        builder.add_block(block.row0, &block.vars, &block.values);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{assemble, JacobianBlock, JacobianBuilder, ResidualBlock, VarLayout};
    use core::ops::Range;
    use ogcs_core::{Arena, EntityId, EntityTag, Error, Result, VarId, VarTag};
    use ogcs_sparse::Coo;

    fn make_vars(n: usize) -> Vec<VarId> {
        // Публичного конструктора Id нет: идентификаторы выдаёт арена.
        // There is no public Id constructor: identifiers are issued by an arena.
        let mut arena = Arena::<VarTag>::new();
        let mut out = Vec::new();
        for _ in 0..n {
            out.push(arena.insert(VarTag));
        }
        out
    }

    struct TestLayout {
        vars: Vec<VarId>,
    }

    impl VarLayout for TestLayout {
        fn index_of(&self, v: VarId) -> usize {
            self.vars.iter().position(|&x| x == v).unwrap_or(usize::MAX)
        }

        fn entity_range(&self, _e: EntityId) -> Range<usize> {
            0..self.vars.len()
        }
    }

    struct TestBlock {
        row0: usize,
        vars: Vec<VarId>,
        vals: Vec<f64>,
        fail: bool,
    }

    impl ResidualBlock for TestBlock {
        fn vars(&self) -> &[VarId] {
            &self.vars
        }

        fn jacobian(&self, _x: &[f64], out: &mut JacobianBlock) -> Result<()> {
            if self.fail {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "test block failure",
                });
            }
            out.row0 = self.row0;
            out.vars.clear();
            out.values.clear();
            for &v in &self.vars {
                out.vars.push(v);
            }
            for &v in &self.vals {
                out.values.push(v);
            }
            Ok(())
        }
    }

    #[test]
    fn jacobian_block_default_is_empty() {
        let b = JacobianBlock::default();
        assert_eq!(b.row0, 0);
        assert!(b.vars.is_empty());
        assert!(b.values.is_empty());
    }

    #[test]
    fn builder_add_block_maps_vars_to_columns() {
        let vars = make_vars(3);
        let layout = TestLayout { vars: vars.clone() };
        let mut coo = Coo::default();
        let mut b = JacobianBuilder::new(&mut coo, &layout);
        b.add_block(2, &vars[1..3], &[1.0, 2.0, 3.0, 4.0]);
        assert_eq!(coo.rows, vec![2u32, 2, 3, 3]);
        assert_eq!(coo.cols, vec![1u32, 2, 1, 2]);
        assert_eq!(coo.vals, vec![1.0, 2.0, 3.0, 4.0]);
    }

    #[test]
    fn builder_skips_unknown_variable() {
        let vars = make_vars(2);
        let layout = TestLayout {
            vars: vec![vars[0]],
        };
        let mut coo = Coo::default();
        let mut b = JacobianBuilder::new(&mut coo, &layout);
        b.add_block(0, &vars, &[1.0, 2.0]);
        assert_eq!(coo.cols, vec![0u32]);
        assert_eq!(coo.vals, vec![1.0]);
    }

    #[test]
    fn builder_empty_vars_is_noop() {
        let vars = make_vars(1);
        let layout = TestLayout { vars };
        let mut coo = Coo::default();
        let mut b = JacobianBuilder::new(&mut coo, &layout);
        b.add_block(0, &[], &[1.0, 2.0]);
        assert!(coo.vals.is_empty());
    }

    #[test]
    fn builder_keeps_explicit_zeros() {
        let vars = make_vars(1);
        let layout = TestLayout { vars: vars.clone() };
        let mut coo = Coo::default();
        let mut b = JacobianBuilder::new(&mut coo, &layout);
        b.add_block(0, &vars, &[0.0]);
        assert_eq!(coo.vals.len(), 1);
    }

    #[test]
    fn assemble_combines_blocks() {
        let vars = make_vars(2);
        let layout = TestLayout { vars: vars.clone() };
        let b0 = TestBlock {
            row0: 0,
            vars: vars.clone(),
            vals: vec![1.0, 2.0],
            fail: false,
        };
        let b1 = TestBlock {
            row0: 1,
            vars: vars.clone(),
            vals: vec![3.0, 4.0],
            fail: false,
        };
        let blocks: Vec<&dyn ResidualBlock> = vec![&b0, &b1];
        let mut coo = Coo::default();
        assert!(assemble(&blocks, &[0.0, 0.0], &layout, &mut coo).is_ok());
        assert_eq!(coo.rows, vec![0u32, 0, 1, 1]);
        assert_eq!(coo.vals, vec![1.0, 2.0, 3.0, 4.0]);
    }

    #[test]
    fn assemble_clears_output() {
        let vars = make_vars(1);
        let layout = TestLayout { vars: vars.clone() };
        let mut coo = Coo::default();
        coo.push(9, 9, 9.0);
        let blocks: Vec<&dyn ResidualBlock> = Vec::new();
        assert!(assemble(&blocks, &[0.0], &layout, &mut coo).is_ok());
        assert!(coo.vals.is_empty());
    }

    #[test]
    fn assemble_propagates_block_error() {
        let vars = make_vars(1);
        let layout = TestLayout { vars: vars.clone() };
        let bad = TestBlock {
            row0: 0,
            vars,
            vals: vec![1.0],
            fail: true,
        };
        let blocks: Vec<&dyn ResidualBlock> = vec![&bad];
        let mut coo = Coo::default();
        assert!(matches!(
            assemble(&blocks, &[0.0], &layout, &mut coo),
            Err(Error::Numerical { .. })
        ));
    }

    #[test]
    fn var_layout_reports_index_and_range() {
        let vars = make_vars(2);
        let layout = TestLayout { vars: vars.clone() };
        assert_eq!(layout.index_of(vars[1]), 1);
        let mut arena = Arena::<EntityTag>::new();
        let e: EntityId = arena.insert(EntityTag);
        assert_eq!(layout.entity_range(e), 0..2);
    }

    #[test]
    fn residual_block_reports_vars() {
        let vars = make_vars(2);
        let b = TestBlock {
            row0: 0,
            vars: vars.clone(),
            vals: vec![1.0, 2.0],
            fail: false,
        };
        assert_eq!(ResidualBlock::vars(&b).len(), 2);
    }
}
