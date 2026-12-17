// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/iterative/precond.rs
// Назначение: предобусловливатели Якоби, IC(0) и блочно-диагональный.
// Purpose   : Jacobi, IC(0) and block-diagonal preconditioners.
//
// Математика: MATH.md §10 (предобусловливание: Якоби, IC(0), блочный),
//             §9 (A = LLᵀ), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::at;
use ogcs_core::EPS_GUARD;
use ogcs_math::DenseMat;

/// Предобусловливатель: `z ← M⁻¹·r`. / Preconditioner: `z ← M⁻¹·r`.
///
/// # Математика / Math
/// `MATH.md` §10: Якоби, IC(0), блочный.
/// `MATH.md` §10: Jacobi, IC(0), block.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; несовпадение длин обрабатывается пересечением индексов.
/// No panics; length mismatches are handled by index intersection.
pub trait Precond {
    /// Применяет предобусловливатель. / Applies the preconditioner.
    fn apply(&self, r: &[f64], z: &mut [f64]);
}

/// Диагональный предобусловливатель Якоби.
/// Jacobi diagonal preconditioner.
///
/// # Математика / Math
/// `MATH.md` §10: `M = diag(A)`, `z_i = r_i / A_ii`.
/// `MATH.md` §10: `M = diag(A)`, `z_i = r_i / A_ii`.
///
/// # Единицы / Units
/// `inv_diag` безразмерный. / `inv_diag` is dimensionless.
///
/// # Ошибки / Errors
/// Отсутствующий или нулевой множитель трактуется как тождественный.
/// A missing or zero factor is treated as identity.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct JacobiPrecond {
    /// Обратные диагональные элементы. / Reciprocal diagonal entries.
    pub inv_diag: Vec<f64>,
}

impl Precond for JacobiPrecond {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        for (i, slot) in z.iter_mut().enumerate() {
            let ri = r.get(i).copied().unwrap_or(0.0);
            let d = self.inv_diag.get(i).copied().unwrap_or(1.0);
            *slot = if d.abs() > EPS_GUARD { ri * d } else { ri };
        }
    }
}

/// Неполный Холецкий IC(0): фактор `L·D·Lᵀ` с единичной диагональю `L`.
/// Incomplete Cholesky IC(0): the factor `L·D·Lᵀ` with unit diagonal of `L`.
///
/// Состав полей контрактом не задан; фактор хранится по столбцам (строго нижняя
/// часть) и обратной диагонали. Контракт не содержит построителя, поэтому фактор
/// передаётся вызывающим; применение не аллоцирует.
/// The field layout is not fixed by the contract; the factor is stored by columns
/// (strictly lower part) plus the reciprocal diagonal. The contract has no
/// builder, so the factor is supplied by the caller; application does not allocate.
///
/// # Математика / Math
/// `MATH.md` §10: IC(0); `MATH.md` §9: `A ≈ L·D·Lᵀ`.
/// `MATH.md` §10: IC(0); `MATH.md` §9: `A ≈ L·D·Lᵀ`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Нулевая диагональ трактуется как тождественная на соответствующей координате.
/// A zero diagonal is treated as identity on the corresponding coordinate.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ICholPrecond {
    /// Указатели столбцов строго нижней части `L`.
    /// Column pointers of the strictly lower part of `L`.
    pub col_ptr: Vec<u32>,
    /// Индексы строк. / Row indices.
    pub row_idx: Vec<u32>,
    /// Значения строго нижней части `L`. / Values of the strictly lower part of `L`.
    pub vals: Vec<f64>,
    /// Обратная диагональ `D`. / Reciprocal diagonal `D`.
    pub inv_diag: Vec<f64>,
}

impl Precond for ICholPrecond {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        let n = z.len();
        for (i, slot) in z.iter_mut().enumerate().take(n) {
            *slot = r.get(i).copied().unwrap_or(0.0);
        }
        // Прямой ход: L·y = r. / Forward: L·y = r.
        for j in 0..n {
            let zj = z.get(j).copied().unwrap_or(0.0);
            let s = at(&self.col_ptr, j);
            let e = at(&self.col_ptr, j.saturating_add(1));
            for t in s..e.min(self.vals.len()) {
                let i = at(&self.row_idx, t);
                let v = self.vals.get(t).copied().unwrap_or(0.0);
                if let Some(slot) = z.get_mut(i) {
                    *slot -= v * zj;
                }
            }
        }
        // Масштабирование D⁻¹. / Scaling by D⁻¹.
        for (i, slot) in z.iter_mut().enumerate().take(n) {
            let d = self.inv_diag.get(i).copied().unwrap_or(1.0);
            if d.abs() > EPS_GUARD {
                *slot *= d;
            }
        }
        // Обратный ход: Lᵀ·z = y. / Back: Lᵀ·z = y.
        for j in (0..n).rev() {
            let s = at(&self.col_ptr, j);
            let e = at(&self.col_ptr, j.saturating_add(1));
            let mut acc = 0.0;
            for t in s..e.min(self.vals.len()) {
                let i = at(&self.row_idx, t);
                let v = self.vals.get(t).copied().unwrap_or(0.0);
                acc += v * z.get(i).copied().unwrap_or(0.0);
            }
            if let Some(slot) = z.get_mut(j) {
                *slot -= acc;
            }
        }
    }
}

/// Блочно-диагональный предобусловливатель.
/// Block-diagonal preconditioner.
///
/// Состав полей контрактом не задан; блок — пара `(смещение, обратный плотный
/// блок)`. Контракт не содержит построителя, поэтому блоки передаются вызывающим.
/// The field layout is not fixed by the contract; a block is a pair
/// `(offset, inverse dense block)`. The contract has no builder, so blocks are
/// supplied by the caller.
///
/// # Математика / Math
/// `MATH.md` §10: блочный предобусловливатель; `MATH.md` §9: плотные блоки.
/// `MATH.md` §10: block preconditioner; `MATH.md` §9: dense blocks.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Вне блока применяется тождественный предобусловливатель.
/// Outside the blocks the identity preconditioner is applied.
#[derive(Clone, Debug, Default)]
pub struct BlockPrecond {
    /// Блоки `(смещение, обратный плотный блок)`.
    /// Blocks `(offset, inverse dense block)`.
    pub blocks: Vec<(usize, DenseMat)>,
}

impl Precond for BlockPrecond {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        for (i, slot) in z.iter_mut().enumerate() {
            *slot = r.get(i).copied().unwrap_or(0.0);
        }
        for (offset, inv) in &self.blocks {
            let n = inv.rows();
            let mut local_in: Vec<f64> = Vec::with_capacity(n);
            let mut local_out: Vec<f64> = Vec::with_capacity(n);
            for k in 0..n {
                local_in.push(r.get(offset.saturating_add(k)).copied().unwrap_or(0.0));
                local_out.push(0.0);
            }
            inv.mul_vec(&local_in, &mut local_out);
            for k in 0..n {
                let v = local_out.get(k).copied().unwrap_or(0.0);
                if let Some(slot) = z.get_mut(offset.saturating_add(k)) {
                    *slot = v;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{BlockPrecond, ICholPrecond, JacobiPrecond, Precond};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::DenseMat;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn jacobi_precond_scales_by_inverse_diagonal() {
        let p = JacobiPrecond {
            inv_diag: vec![0.5, 0.25],
        };
        let r = [2.0, 4.0];
        let mut z = [0.0; 2];
        p.apply(&r, &mut z);
        assert!(close(z[0], 1.0));
        assert!(close(z[1], 1.0));
    }

    #[test]
    fn jacobi_precond_missing_factor_is_identity() {
        let p = JacobiPrecond {
            inv_diag: vec![0.5],
        };
        let r = [2.0, 4.0];
        let mut z = [0.0; 2];
        p.apply(&r, &mut z);
        assert!(close(z[0], 1.0));
        assert!(close(z[1], 4.0));
    }

    #[test]
    fn ichol_precond_applies_ldlt_inverse() {
        // A = [[4,2],[2,3]] = L D Lᵀ, L = [[1,0],[0.5,1]], D = diag(4,2).
        let p = ICholPrecond {
            col_ptr: vec![0, 1, 1],
            row_idx: vec![1],
            vals: vec![0.5],
            inv_diag: vec![0.25, 0.5],
        };
        let r = [6.0, 5.0];
        let mut z = [0.0; 2];
        p.apply(&r, &mut z);
        assert!(close(z[0], 1.0));
        assert!(close(z[1], 1.0));
    }

    #[test]
    fn ichol_precond_empty_is_identity() {
        let p = ICholPrecond::default();
        let r = [1.0, 2.0];
        let mut z = [0.0; 2];
        p.apply(&r, &mut z);
        assert!(close(z[0], 1.0));
        assert!(close(z[1], 2.0));
    }

    #[test]
    fn ichol_precond_short_inv_diag_keeps_remaining_identity() {
        let p = ICholPrecond {
            inv_diag: vec![0.5],
            ..Default::default()
        };
        let r = [2.0, 4.0];
        let mut z = [0.0; 2];
        p.apply(&r, &mut z);
        assert!(close(z[0], 1.0));
        assert!(close(z[1], 4.0));
    }

    #[test]
    fn block_precond_applies_inverse_blocks() {
        let mut inv = DenseMat::new(2, 2);
        inv.set(0, 0, 0.5);
        inv.set(1, 1, 0.25);
        let p = BlockPrecond {
            blocks: vec![(0, inv)],
        };
        let r = [2.0, 4.0];
        let mut z = [0.0; 2];
        p.apply(&r, &mut z);
        assert!(close(z[0], 1.0));
        assert!(close(z[1], 1.0));
    }

    #[test]
    fn block_precond_outside_blocks_is_identity() {
        let mut inv = DenseMat::new(1, 1);
        inv.set(0, 0, 2.0);
        let p = BlockPrecond {
            blocks: vec![(1, inv)],
        };
        let r = [3.0, 4.0, 5.0];
        let mut z = [0.0; 3];
        p.apply(&r, &mut z);
        assert!(close(z[0], 3.0));
        assert!(close(z[1], 8.0));
        assert!(close(z[2], 5.0));
    }
}
