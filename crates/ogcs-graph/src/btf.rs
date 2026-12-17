// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/btf.rs
// Назначение: блочно-треугольная форма хорошо определённой части системы.
// Purpose   : the block triangular form of the well-determined part.
//
// Математика: MATH.md §13 (BTF: SCC в топологическом порядке → последовательность
//             блоков), §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::bipartite::Bipartite;
use crate::dulmage_mendelsohn::DmDecomposition;

/// Блок блочно-треугольной формы: уравнения и их переменные.
/// A block of the block triangular form: equations and their variables.
///
/// # Математика / Math
/// `MATH.md` §13: BTF хорошо определённой части; квадратный блок решается
/// независимо в топологическом порядке.
/// `MATH.md` §13: the BTF of the well-determined part; a square block is solved
/// independently in topological order.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Block {
    /// Уравнения блока. / The block equations.
    pub eqs: Vec<u32>,
    /// Переменные блока. / The block variables.
    pub vars: Vec<u32>,
}

impl Block {
    /// Размер блока — число уравнений.
    /// The block size — the number of equations.
    pub fn size(&self) -> usize {
        self.eqs.len()
    }

    /// Квадратный ли блок (число уравнений равно числу переменных).
    /// Whether the block is square (equation count equals variable count).
    pub fn is_square(&self) -> bool {
        self.eqs.len() == self.vars.len()
    }
}

/// Блочно-треугольная форма: блоки в порядке решения.
/// The block triangular form: the blocks in solution order.
///
/// # Поля / Fields
/// `blocks` — укрупнённые блоки (уже в топологическом порядке, построенном
/// `dulmage_mendelsohn`); `order` — последовательность индексов блоков для
/// решения (тождественна `0..blocks.len()` при готовом порядке).
/// `blocks` — the coarse blocks (already in the topological order built by
/// `dulmage_mendelsohn`); `order` — the sequence of block indices to solve
/// (identical to `0..blocks.len()` when the order is ready).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Btf {
    /// Блоки. / The blocks.
    pub blocks: Vec<Block>,
    /// Порядок решения блоков. / The block solution order.
    pub order: Vec<u32>,
}

/// Строит блочно-треугольную форму из разложения Дюльмажа–Мендельсона.
/// Builds the block triangular form from a Dulmage–Mendelsohn decomposition.
///
/// # Математика / Math
/// `MATH.md` §13: SCC в топологическом порядке дают последовательность блоков;
/// порядок решения блоков уже построен в `dulmage_mendelsohn`.
/// `MATH.md` §13: the SCCs in topological order yield the block sequence; the
/// solution order is already produced by `dulmage_mendelsohn`.
///
/// # Сложность / Complexity
/// O(суммарного числа входов блоков); итеративно, без рекурсии.
/// O(total block entries); iterative, non-recursive.
///
/// # Ошибки / Errors
/// Паник нет; индексы вне диапазона графа отбрасываются.
/// No panics; indices outside the graph range are dropped.
pub fn block_triangular_form(g: &Bipartite, dm: &DmDecomposition) -> Btf {
    let mut blocks: Vec<Block> = Vec::with_capacity(dm.coarse_eq.len());
    for i in 0..dm.coarse_eq.len() {
        let eqs: Vec<u32> = dm
            .coarse_eq
            .get(i)
            .map(Vec::as_slice)
            .unwrap_or(&[])
            .iter()
            .copied()
            .filter(|&e| (e as usize) < g.n_eq)
            .collect();
        let vars: Vec<u32> = dm
            .coarse_var
            .get(i)
            .map(Vec::as_slice)
            .unwrap_or(&[])
            .iter()
            .copied()
            .filter(|&v| (v as usize) < g.n_var)
            .collect();
        blocks.push(Block { eqs, vars });
    }
    let order: Vec<u32> = (0..blocks.len()).map(|i| i as u32).collect();
    Btf { blocks, order }
}

#[cfg(test)]
mod tests {
    use super::{block_triangular_form, Block};
    use crate::bipartite::Bipartite;
    use crate::dulmage_mendelsohn::dulmage_mendelsohn;
    use crate::matching::hopcroft_karp::hopcroft_karp;

    fn chain_btf() -> crate::btf::Btf {
        // e0 использует v0 и v1; e1 использует v1. Решение: сначала блок e1.
        // e0 uses v0 and v1; e1 uses v1. Solution order: the block of e1 first.
        let g = Bipartite::from_edges(2, 2, &[(0, 0), (0, 1), (1, 1)]);
        let m = hopcroft_karp(&g);
        let dm = dulmage_mendelsohn(&g, &m);
        block_triangular_form(&g, &dm)
    }

    #[test]
    fn btf_blocks_are_square_for_well_determined_system() {
        let btf = chain_btf();
        assert_eq!(btf.blocks.len(), 2);
        for b in &btf.blocks {
            assert!(b.is_square());
        }
    }

    #[test]
    fn btf_order_respects_dependencies() {
        let btf = chain_btf();
        // Первый блок содержит уравнение 1 (поставщик переменной для e0).
        // The first block contains equation 1 (the supplier of e0's variable).
        assert_eq!(btf.blocks[0].eqs, vec![1u32]);
        assert_eq!(btf.blocks[1].eqs, vec![0u32]);
        assert_eq!(btf.order, vec![0u32, 1]);
    }

    #[test]
    fn btf_of_empty_decomposition_is_empty() {
        let g = Bipartite::from_edges(0, 0, &[]);
        let dm = dulmage_mendelsohn(&g, &hopcroft_karp(&g));
        let btf = block_triangular_form(&g, &dm);
        assert!(btf.blocks.is_empty());
        assert!(btf.order.is_empty());
    }

    #[test]
    fn btf_filters_out_of_range_entries() {
        let g = Bipartite::from_edges(1, 1, &[(0, 0)]);
        let mut dm = dulmage_mendelsohn(&g, &hopcroft_karp(&g));
        dm.coarse_eq.push(vec![99u32]);
        dm.coarse_var.push(vec![99u32]);
        let btf = block_triangular_form(&g, &dm);
        for b in &btf.blocks {
            for &e in &b.eqs {
                assert!((e as usize) < g.n_eq);
            }
            for &v in &b.vars {
                assert!((v as usize) < g.n_var);
            }
        }
    }

    #[test]
    fn block_size_is_equation_count() {
        let b = Block {
            eqs: vec![0, 1, 2],
            vars: vec![0, 1, 2],
        };
        assert_eq!(b.size(), 3);
        assert!(b.is_square());
        let r = Block {
            eqs: vec![0],
            vars: vec![],
        };
        assert!(!r.is_square());
    }
}
