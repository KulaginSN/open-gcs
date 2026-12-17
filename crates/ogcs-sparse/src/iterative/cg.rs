// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/iterative/cg.rs
// Назначение: метод сопряжённых градиентов для SPD и общие типы итерационных методов.
// Purpose   : conjugate gradients for SPD and the shared iterative-method types.
//
// Математика: MATH.md §10 (CG для SPD; сходимость по ‖r‖/‖b‖), §8 (компенсированное
//             суммирование), §20 (TAU_RESIDUAL, EPS_GUARD, DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::csr::Csr;
use ogcs_core::{SmallVec, EPS_GUARD, TAU_RESIDUAL};
use ogcs_math::NeumaierSum;

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT) — inline-ёмкость буферов.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT) — inline buffer capacity.
const DENSE_LIMIT: usize = 64;

/// Линейный оператор: прямое применение и размеры.
/// Linear operator: forward application and dimensions.
///
/// # Математика / Math
/// `MATH.md` §10: итерационные методы работают через тонкую абстракцию оператора.
/// `MATH.md` §10: iterative methods work through a thin operator abstraction.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; несовпадение длин обрабатывается пересечением индексов.
/// No panics; length mismatches are handled by index intersection.
pub trait LinearOperator {
    /// Применяет оператор: `y ← A·x`. / Applies the operator: `y ← A·x`.
    fn apply(&self, x: &[f64], y: &mut [f64]);
    /// Размеры `(rows, cols)`. / Dimensions `(rows, cols)`.
    fn dims(&self) -> (usize, usize);
}

impl LinearOperator for Csr {
    fn apply(&self, x: &[f64], y: &mut [f64]) {
        self.spmv(x, y);
    }

    fn dims(&self) -> (usize, usize) {
        (self.rows(), self.cols())
    }
}

/// Параметры итерационного метода. / Iterative-method options.
///
/// # Математика / Math
/// `MATH.md` §10: останов по относительной невязке; `max_iter` — бюджет итераций.
/// `MATH.md` §10: stop on the relative residual; `max_iter` is the iteration budget.
///
/// # Единицы / Units
/// `tol` безразмерный относительный; `max_iter` — счётчик.
/// `tol` is dimensionless relative; `max_iter` is a counter.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IterOptions {
    /// Относительный порог невязки. / Relative residual threshold.
    pub tol: f64,
    /// Максимум итераций. / Maximum iterations.
    pub max_iter: u32,
}

/// Статистика итерационного метода. / Iterative-method statistics.
///
/// # Единицы / Units
/// `residual` — безразмерная норма невязки. / `residual` is a dimensionless residual norm.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IterStats {
    /// Выполнено итераций. / Iterations performed.
    pub iters: u32,
    /// Норма невязки. / Residual norm.
    pub residual: f64,
    /// Достигнут порог. / The threshold was reached.
    pub converged: bool,
}

/// Компенсированное скалярное произведение. / Compensated dot product.
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut acc = NeumaierSum::new();
    for (&x, &y) in a.iter().zip(b.iter()) {
        acc.add(x * y);
    }
    acc.total()
}

/// Евклидова норма. / Euclidean norm.
pub(crate) fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// `y ← y + α·x`. / `y ← y + α·x`.
pub(crate) fn axpy(y: &mut [f64], alpha: f64, x: &[f64]) {
    for (yi, &xi) in y.iter_mut().zip(x.iter()) {
        *yi += alpha * xi;
    }
}

/// Копирует срез в буфер, выравнивая длину. / Copies a slice into a buffer, matching length.
pub(crate) fn copy_into(src: &[f64], dst: &mut SmallVec<f64, DENSE_LIMIT>) {
    dst.clear();
    for &v in src {
        dst.push(v);
    }
}

/// Приводит порог к положительному конечному значению.
/// Clamps the threshold to a positive finite value.
pub(crate) fn sanitize_tol(tol: f64) -> f64 {
    if tol.is_finite() && tol > 0.0 {
        tol
    } else {
        TAU_RESIDUAL
    }
}

/// Плотный adjoint, построенный probing'ом базиса.
/// Dense adjoint built by basis probing.
///
/// Контракт `LinearOperator` не содержит `apply_transpose`, поэтому adjoint
/// восстанавливается как `(Aᵀy)_j = (A e_j)·y`. Построение — один раз до цикла;
/// итерации аллокаций не делают. Для больших блоков это консервативный откат.
/// The `LinearOperator` contract has no `apply_transpose`, so the adjoint is
/// recovered as `(Aᵀy)_j = (A e_j)·y`. Building happens once before the loop;
/// iterations do not allocate. For large blocks this is a conservative fallback.
pub(crate) struct DenseAdjoint {
    /// Столбцы `A`, полученные применением к базису. / Columns of `A` from basis applies.
    cols: Vec<Vec<f64>>,
    /// Строки оператора. / Operator rows.
    m: usize,
    /// Столбцы оператора. / Operator columns.
    n: usize,
}

impl DenseAdjoint {
    /// Строит adjoint probing'ом базисных векторов.
    /// Builds the adjoint by probing basis vectors.
    pub(crate) fn new(op: &dyn LinearOperator) -> Self {
        let (m, n) = op.dims();
        let mut cols: Vec<Vec<f64>> = Vec::with_capacity(n);
        let mut e = vec![0.0f64; n];
        let mut col = vec![0.0f64; m];
        for j in 0..n {
            for slot in e.iter_mut() {
                *slot = 0.0;
            }
            if let Some(slot) = e.get_mut(j) {
                *slot = 1.0;
            }
            op.apply(&e, &mut col);
            cols.push(col.clone());
        }
        Self { cols, m, n }
    }

    /// Применяет adjoint: `out ← Aᵀ·y`. / Applies the adjoint: `out ← Aᵀ·y`.
    pub(crate) fn apply(&self, y: &[f64], out: &mut [f64]) {
        for (j, slot) in out.iter_mut().enumerate().take(self.n) {
            let col = self.cols.get(j).map(Vec::as_slice).unwrap_or(&[]);
            *slot = dot(col, y);
        }
    }

    /// Размеры исходного оператора. / Dimensions of the original operator.
    pub(crate) fn dims(&self) -> (usize, usize) {
        (self.m, self.n)
    }
}

/// Метод сопряжённых градиентов для симметричной положительно определённой системы.
/// Conjugate gradients for a symmetric positive definite system.
///
/// # Математика / Math
/// `MATH.md` §10: CG для SPD; сходимость по `‖r‖/‖b‖`. Предобусловливание
/// `z = M⁻¹r`, направление `p ← z + βp`.
/// `MATH.md` §10: CG for SPD; convergence by `‖r‖/‖b‖`. Preconditioning
/// `z = M⁻¹r`, direction `p ← z + βp`.
///
/// # Бюджет / Budget
/// Контракт не принимает `Budget`/`Clock`; лимит — `opt.max_iter`.
/// The contract takes no `Budget`/`Clock`; the limit is `opt.max_iter`.
///
/// # Сложность / Complexity
/// O(max_iter·nnz) применений; итеративно, без рекурсии; буферы inline до
/// `DENSE_LIMIT`, аллокаций в цикле нет.
/// O(max_iter·nnz) applications; iterative, non-recursive; buffers are inline up
/// to `DENSE_LIMIT`, no allocations inside the loop.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; несовпадение размеров или не-SPD дают `converged = false`.
/// No panics; a size mismatch or non-SPD behaviour yields `converged = false`.
pub fn cg(
    op: &dyn LinearOperator,
    b: &[f64],
    x: &mut [f64],
    pre: &dyn crate::iterative::precond::Precond,
    opt: &IterOptions,
) -> IterStats {
    let (m, n) = op.dims();
    if m != n || b.len() != n || x.len() != n {
        return IterStats {
            iters: 0,
            residual: f64::INFINITY,
            converged: false,
        };
    }
    let tol = sanitize_tol(opt.tol);
    let bnorm = norm(b);
    let target = if bnorm > EPS_GUARD { tol * bnorm } else { tol };

    let mut r: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut z: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut p: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut ap: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    for _ in 0..n {
        r.push(0.0);
        z.push(0.0);
        p.push(0.0);
        ap.push(0.0);
    }
    op.apply(x, &mut ap);
    for i in 0..n {
        if let Some(slot) = r.get_mut(i) {
            *slot = b.get(i).copied().unwrap_or(0.0) - ap.get(i).copied().unwrap_or(0.0);
        }
    }
    pre.apply(&r, &mut z);
    copy_into(&z, &mut p);
    let mut rz = dot(&r, &z);
    let mut rnorm = norm(&r);
    let mut iters = 0u32;
    let mut converged = rnorm <= target;

    while iters < opt.max_iter && !converged {
        op.apply(&p, &mut ap);
        let pap = dot(&p, &ap);
        if !(pap > EPS_GUARD) {
            break;
        }
        let alpha = rz / pap;
        axpy(x, alpha, &p);
        axpy(&mut r, -alpha, &ap);
        rnorm = norm(&r);
        iters = iters.saturating_add(1);
        if rnorm <= target {
            converged = true;
            break;
        }
        pre.apply(&r, &mut z);
        let rz_new = dot(&r, &z);
        if !(rz.abs() > EPS_GUARD) {
            break;
        }
        let beta = rz_new / rz;
        for i in 0..n {
            let zi = z.get(i).copied().unwrap_or(0.0);
            let pi = p.get(i).copied().unwrap_or(0.0);
            if let Some(slot) = p.get_mut(i) {
                *slot = zi + beta * pi;
            }
        }
        rz = rz_new;
    }

    IterStats {
        iters,
        residual: rnorm,
        converged,
    }
}

#[cfg(test)]
mod tests {
    use super::{cg, IterOptions, LinearOperator};
    use crate::iterative::precond::JacobiPrecond;
    use crate::triplet::Coo;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn spd() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [(0, 0, 4.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    #[test]
    fn cg_solves_spd_system() {
        let a = spd();
        let b = [5.0, 4.0];
        let mut x = [0.0; 2];
        let pre = JacobiPrecond {
            inv_diag: vec![0.25, 1.0 / 3.0],
        };
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 20,
        };
        let stats = cg(&a, &b, &mut x, &pre, &opt);
        assert!(stats.converged);
        let mut back = [0.0; 2];
        a.spmv(&x, &mut back);
        for k in 0..2 {
            assert!(close(back[k], b[k]));
        }
    }

    #[test]
    fn cg_zero_rhs_converges_immediately() {
        let a = spd();
        let b = [0.0, 0.0];
        let mut x = [0.0; 2];
        let pre = JacobiPrecond {
            inv_diag: vec![1.0, 1.0],
        };
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 5,
        };
        let stats = cg(&a, &b, &mut x, &pre, &opt);
        assert!(stats.converged);
        assert_eq!(stats.iters, 0);
    }

    #[test]
    fn cg_non_square_is_not_converged() {
        let mut coo = Coo::default();
        coo.push(0, 1, 1.0);
        let a = coo.to_csr();
        let b = [0.0];
        let mut x = [0.0; 2];
        let pre = JacobiPrecond {
            inv_diag: vec![1.0, 1.0],
        };
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 5,
        };
        let stats = cg(&a, &b, &mut x, &pre, &opt);
        assert!(!stats.converged);
    }

    #[test]
    fn cg_respects_max_iter() {
        let a = spd();
        let b = [5.0, 4.0];
        let mut x = [0.0; 2];
        let pre = JacobiPrecond {
            inv_diag: vec![1.0, 1.0],
        };
        let opt = IterOptions {
            tol: 1.0e-15,
            max_iter: 1,
        };
        let stats = cg(&a, &b, &mut x, &pre, &opt);
        assert!(stats.iters <= 1);
    }

    #[test]
    fn csr_implements_linear_operator() {
        let a = spd();
        let x = [1.0, 1.0];
        let mut y = [0.0; 2];
        LinearOperator::apply(&a, &x, &mut y);
        assert_eq!(LinearOperator::dims(&a), (2, 2));
        assert!(close(y[0], 5.0));
        assert!(close(y[1], 4.0));
    }
}
