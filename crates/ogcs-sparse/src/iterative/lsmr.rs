// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/iterative/lsmr.rs
// Назначение: LSMR-подобный МНК с остановом по ‖Aᵀr‖.
// Purpose   : LSMR-style least squares with a ‖Aᵀr‖ stopping criterion.
//
// Математика: MATH.md §10 (LSQR/LSMR: бидиагонализация Голуба–Кана; останов по
//             ‖Aᵀr‖, оценка обусловленности), §8, §20 (TAU_RESIDUAL, EPS_GUARD, DENSE_LIMIT)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::iterative::cg::{
    axpy, copy_into, norm, sanitize_tol, DenseAdjoint, IterOptions, IterStats, LinearOperator,
};
use ogcs_core::{SmallVec, EPS_GUARD};

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT).
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT).
const DENSE_LIMIT: usize = 64;

/// LSMR-подобный итерационный МНК с остановом по норме градиента `‖Aᵀr‖`.
/// LSMR-style iterative least squares stopping on the gradient norm `‖Aᵀr‖`.
///
/// # Математика / Math
/// `MATH.md` §10: бидиагонализация Голуба–Кана для МНК; останов по `‖Aᵀr‖`.
/// Полные рекуррентности LSMR в `MATH.md` не заданы, поэтому используется
/// консервативный вариант: обновления LSQR плюс явный контроль `‖Aᵀr‖`.
/// `MATH.md` §10: Golub–Kahan bidiagonalization for least squares; stop on
/// `‖Aᵀr‖`. The full LSMR recurrences are not given in `MATH.md`, so a
/// conservative variant is used: LSQR updates plus an explicit `‖Aᵀr‖` check.
///
/// # Adjoint / Сопряжение
/// `LinearOperator` не содержит `apply_transpose`; adjoint строится probing'ом
/// базиса один раз до цикла (`DenseAdjoint`).
/// `LinearOperator` has no `apply_transpose`; the adjoint is built once before
/// the loop by basis probing (`DenseAdjoint`).
///
/// # Бюджет / Budget
/// Контракт не принимает `Budget`/`Clock`; лимит — `opt.max_iter`.
/// The contract takes no `Budget`/`Clock`; the limit is `opt.max_iter`.
///
/// # Сложность / Complexity
/// O(max_iter·(nnz + m·n)); итеративно, без рекурсии; буферы inline до
/// `DENSE_LIMIT`, аллокаций в цикле нет.
/// O(max_iter·(nnz + m·n)); iterative, non-recursive; buffers are inline up to
/// `DENSE_LIMIT`, no allocations inside the loop.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; несовпадение размеров даёт `converged = false`.
/// No panics; a size mismatch yields `converged = false`.
pub fn lsmr(op: &dyn LinearOperator, b: &[f64], x: &mut [f64], opt: &IterOptions) -> IterStats {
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

    let mut u: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut v: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut w: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut r: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut g: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut tmp_m: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    let mut tmp_n: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
    for _ in 0..m {
        u.push(0.0);
        r.push(0.0);
        tmp_m.push(0.0);
    }
    for _ in 0..n {
        v.push(0.0);
        w.push(0.0);
        g.push(0.0);
        tmp_n.push(0.0);
    }

    adj.apply(b, &mut g);
    let g0 = norm(&g);
    let target = if g0 > EPS_GUARD { tol * g0 } else { tol };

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
    let mut converged = false;

    while iters < opt.max_iter {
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

        op.apply(x, &mut tmp_m);
        for i in 0..m {
            let bi = b.get(i).copied().unwrap_or(0.0);
            let ti = tmp_m.get(i).copied().unwrap_or(0.0);
            if let Some(slot) = r.get_mut(i) {
                *slot = bi - ti;
            }
        }
        adj.apply(&r, &mut g);
        let gnorm = norm(&g);
        if gnorm <= target {
            converged = true;
            break;
        }
        if !(alpha > EPS_GUARD) || !(beta > EPS_GUARD) {
            break;
        }
    }

    op.apply(x, &mut tmp_m);
    for i in 0..m {
        let bi = b.get(i).copied().unwrap_or(0.0);
        let ti = tmp_m.get(i).copied().unwrap_or(0.0);
        if let Some(slot) = r.get_mut(i) {
            *slot = bi - ti;
        }
    }
    let residual = norm(&r);
    IterStats {
        iters,
        residual,
        converged,
    }
}

#[cfg(test)]
mod tests {
    use super::{lsmr, IterOptions};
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
    fn lsmr_solves_overdetermined_system() {
        let a = tall();
        let x_true = [1.0, -1.0];
        let mut b = [0.0; 3];
        a.spmv(&x_true, &mut b);
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 50,
        };
        let stats = lsmr(&a, &b, &mut x, &opt);
        assert!(stats.converged);
        for k in 0..2 {
            assert!(close(x[k], x_true[k]));
        }
    }

    #[test]
    fn lsmr_underdetermined_reproduces_rhs() {
        let a = wide();
        let b = [1.0, 2.0];
        let mut x = [0.0; 3];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 50,
        };
        let stats = lsmr(&a, &b, &mut x, &opt);
        assert!(stats.converged);
        let mut back = [0.0; 2];
        a.spmv(&x, &mut back);
        for k in 0..2 {
            assert!(close(back[k], b[k]));
        }
    }

    #[test]
    fn lsmr_zero_rhs_converges() {
        let a = tall();
        let b = [0.0; 3];
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 5,
        };
        let stats = lsmr(&a, &b, &mut x, &opt);
        assert!(stats.converged);
    }

    #[test]
    fn lsmr_dimension_mismatch_is_not_converged() {
        let a = tall();
        let b = [0.0; 2];
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-12,
            max_iter: 5,
        };
        let stats = lsmr(&a, &b, &mut x, &opt);
        assert!(!stats.converged);
    }

    #[test]
    fn lsmr_respects_max_iter() {
        let a = tall();
        let b = [1.0, 2.0, 3.0];
        let mut x = [0.0; 2];
        let opt = IterOptions {
            tol: 1.0e-15,
            max_iter: 1,
        };
        let stats = lsmr(&a, &b, &mut x, &opt);
        assert!(stats.iters <= 1);
    }
}
