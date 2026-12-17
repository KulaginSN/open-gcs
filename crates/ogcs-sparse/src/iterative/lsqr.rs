// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/iterative/lsqr.rs
// Назначение: LSQR для МНК через бидиагонализацию Голуба–Кана.
// Purpose   : LSQR for least squares via Golub–Kahan bidiagonalization.
//
// Математика: MATH.md §10 (LSQR/LSMR: бидиагонализация Голуба–Кана для МНК),
//             §8 (компенсированное суммирование), §20 (TAU_RESIDUAL, EPS_GUARD, DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::iterative::cg::{
    axpy, copy_into, dot, norm, sanitize_tol, DenseAdjoint, IterOptions, IterStats, LinearOperator,
};
use ogcs_core::{SmallVec, EPS_GUARD};

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT).
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT).
const DENSE_LIMIT: usize = 64;

/// LSQR: итерационный МНК `min ‖A·x − b‖`.
/// LSQR: iterative least squares `min ‖A·x − b‖`.
///
/// # Математика / Math
/// `MATH.md` §10: бидиагонализация Голуба–Кана; останов по относительной
/// невязке. При `rows < cols` и старте с нуля даёт решение минимальной нормы.
/// `MATH.md` §10: Golub–Kahan bidiagonalization; stop on the relative residual.
/// With `rows < cols` and a zero start it yields the minimum-norm solution.
///
/// # Adjoint / Сопряжение
/// Контракт `LinearOperator` не содержит `apply_transpose`; adjoint строится
/// probing'ом базиса один раз до цикла (`DenseAdjoint`). Это консервативный
/// откат для малых блоков.
/// The `LinearOperator` contract has no `apply_transpose`; the adjoint is built
/// once before the loop by basis probing (`DenseAdjoint`). This is a
/// conservative fallback for small blocks.
///
/// # Бюджет / Budget
/// Контракт не принимает `Budget`/`Clock`; лимит — `opt.max_iter`.
/// The contract takes no `Budget`/`Clock`; the limit is `opt.max_iter`.
///
/// # Сложность / Complexity
/// O(max_iter·(nnz + m·n)) с плотным adjoint; итеративно, без рекурсии;
/// буферы inline до `DENSE_LIMIT`, аллокаций в цикле нет.
/// O(max_iter·(nnz + m·n)) with the dense adjoint; iterative, non-recursive;
/// buffers are inline up to `DENSE_LIMIT`, no allocations inside the loop.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; несовпадение размеров даёт `converged = false`.
/// No panics; a size mismatch yields `converged = false`.
pub fn lsqr(op: &dyn LinearOperator, b: &[f64], x: &mut [f64], opt: &IterOptions) -> IterStats {
    let adj = DenseAdjoint::new(op);
    let (m, n) = adj.dims();
    if b.len() != m || x.len() != n {
        return IterStats {
            iters: 0,
            residual: f64::INFINITY,
            converged: false,
        };
    }
    let tol = sanitize_tol(opt.tol);
    let bnorm = norm(b);
    let target = if bnorm > EPS_GUARD { tol * bnorm } else { tol };

    let mut u: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut v: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut w: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut tmp_m: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut tmp_n: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    for _ in 0..m {
        u.push(0.0);
        tmp_m.push(0.0);
    }
    for _ in 0..n {
        v.push(0.0);
        w.push(0.0);
        tmp_n.push(0.0);
    }

    op.apply(x, &mut tmp_m);
    for i in 0..m {
        let bi = b.get(i).copied().unwrap_or(0.0);
        let ti = tmp_m.get(i).copied().unwrap_or(0.0);
        if let Some(slot) = u.get_mut(i) {
            *slot = bi - ti;
        }
    }
    let mut beta = norm(&u);
    if !(beta > EPS_GUARD) {
        return IterStats {
            iters: 0,
            residual: beta,
            converged: true,
        };
    }
    for slot in u.iter_mut() {
        *slot /= beta;
    }
    adj.apply(&u, &mut v);
    let mut alpha = norm(&v);
    if !(alpha > EPS_GUARD) {
        return IterStats {
            iters: 0,
            residual: beta,
            converged: true,
        };
    }
    for slot in v.iter_mut() {
        *slot /= alpha;
    }
    copy_into(&v, &mut w);
    let mut phibar = beta;
    let mut rhobar = alpha;
    let mut iters = 0u32;
    let mut converged = phibar <= target;

    while iters < opt.max_iter && !converged {
        op.apply(&v, &mut tmp_m);
        axpy(&mut tmp_m, -alpha, &u);
        copy_into(&tmp_m, &mut u);
        beta = norm(&u);
        if beta > EPS_GUARD {
            for slot in u.iter_mut() {
                *slot /= beta;
            }
        }
        adj.apply(&u, &mut tmp_n);
        axpy(&mut tmp_n, -beta, &v);
        copy_into(&tmp_n, &mut v);
        alpha = norm(&v);
        if alpha > EPS_GUARD {
            for slot in v.iter_mut() {
                *slot /= alpha;
            }
        }
        let rho = rhobar.hypot(beta);
        if !(rho > EPS_GUARD) {
            break;
        }
        let c = rhobar / rho;
        let s = beta / rho;
        let theta = s * alpha;
        rhobar = -c * alpha;
        let phi = c * phibar;
        phibar = s * phibar;
        axpy(x, phi / rho, &w);
        for i in 0..n {
            let vi = v.get(i).copied().unwrap_or(0.0);
            let wi = w.get(i).copied().unwrap_or(0.0);
            if let Some(slot) = w.get_mut(i) {
                *slot = vi - (theta / rho) * wi;
            }
        }
        iters = iters.saturating_add(1);
        if phibar <= target || !(alpha > EPS_GUARD) || !(beta > EPS_GUARD) {
            converged = phibar <= target;
            break;
        }
    }

    op.apply(x, &mut tmp_m);
    for i in 0..m {
        let bi = b.get(i).copied().unwrap_or(0.0);
        let ti = tmp_m.get(i).copied().unwrap_or(0.0);
        if let Some(slot) = u.get_mut(i) {
            *slot = bi - ti;
        }
    }
    let residual = norm(&u);
    let _ = dot(&u, &u);
    IterStats {
        iters,
        residual,
        converged: converged || residual <= target,
    }
}

#[cfg(test)]
mod tests {
    use super::{lsqr, IterOptions};
    use crate::triplet::Coo;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn tall() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (1, 0, 3.0),
            (1, 1, 4.0),
            (2, 0, 5.0),
            (2, 1, 6.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    fn wide() -> crate::csr::Csr {
        let mut coo = Coo::default();
        for (i, j, v) in [
            (0, 0, 1.0),
            (0, 1, 2.0),
            (0, 2, 3.0),
            (1, 0, 4.0),
            (1, 1, 5.0),
            (1, 2, 6.0),
        ] {
            coo.push(i, j, v);
        }
        coo.to_csr()
    }

    #[test]
    fn lsqr_solves_overdetermined_system() {
        let a = tall();
        let x_true = [1.0, -1.0];
        let mut b = [0.0; 3];
        a.spmv(&x_true, &mut b);
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 50,
        };
        let stats = lsqr(&a, &b, &mut x, &opt);
        assert!(stats.converged);
        for k in 0..2 {
            assert!(close(x[k], x_true[k]));
        }
    }

    #[test]
    fn lsqr_underdetermined_reproduces_rhs() {
        let a = wide();
        let b = [1.0, 2.0];
        let mut x = [0.0; 3];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 50,
        };
        let stats = lsqr(&a, &b, &mut x, &opt);
        assert!(stats.converged);
        let mut back = [0.0; 2];
        a.spmv(&x, &mut back);
        for k in 0..2 {
            assert!(close(back[k], b[k]));
        }
    }

    #[test]
    fn lsqr_zero_rhs_converges() {
        let a = tall();
        let b = [0.0; 3];
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 5,
        };
        let stats = lsqr(&a, &b, &mut x, &opt);
        assert!(stats.converged);
    }

    #[test]
    fn lsqr_dimension_mismatch_is_not_converged() {
        let a = tall();
        let b = [0.0; 2];
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 5,
        };
        let stats = lsqr(&a, &b, &mut x, &opt);
        assert!(!stats.converged);
    }

    #[test]
    fn lsqr_respects_max_iter() {
        let a = tall();
        let b = [1.0, 2.0, 3.0];
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-15,
            max_iter: 1,
        };
        let stats = lsqr(&a, &b, &mut x, &opt);
        assert!(stats.iters <= 1);
    }
}
