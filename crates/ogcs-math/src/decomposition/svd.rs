// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/decomposition/svd.rs
// Назначение: SVD малых плотных блоков односторонним Якоби — ранг, обусловленность,
//             нуль-пространство, псевдообратная.
// Purpose   : SVD of small dense blocks by one-sided Jacobi — rank, conditioning,
//             nullspace, pseudo-inverse.
//
// Математика: MATH.md §9 (SVD: для малых — односторонний Якоби; rank = #{σᵢ > τ_rank·σ₁};
//             N = V[:, rank:]; A⁺ = V Σ⁺ Uᵀ; κ = σ₁/σₙ), §8 (суммирование), §20 (TAU_RANK)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc, libm.

use crate::matrix::dense::DenseMat;
use crate::robust::summation::NeumaierSum;
use alloc::vec::Vec;
use core::cmp::Ordering;
use ogcs_core::{Result, EPS_GUARD, TAU_RANK};

/// Максимум развёрток одностороннего Якоби: сходимость квадратичная,
/// предел гарантирует завершение (значение по умолчанию, калибруется бенчмарком).
/// Maximum one-sided Jacobi sweeps: convergence is quadratic, the cap guarantees
/// termination (a default value, calibrated by benchmark).
const JACOBI_MAX_SWEEPS: usize = 60;

/// Относительный порог ортогональности столбцов (машинная точность).
/// Это относительный критерий `|γ| ≤ ε·√(αβ)`, не абсолютный допуск.
/// Relative column-orthogonality threshold (machine precision).
/// This is the relative criterion `|γ| ≤ ε·√(αβ)`, not an absolute tolerance.
const JACOBI_ORTH_REL: f64 = f64::EPSILON;

/// Порог численной зависимости направления при достройке базиса, ≈ √ε_machine.
/// Numerical-dependence threshold when completing the basis, ≈ √ε_machine.
const NULLSPACE_DEP_REL: f64 = 1.49e-8;

/// Приводит порог ранга к положительному конечному значению.
/// Clamps the rank threshold to a positive finite value.
fn sanitize_tol(tol: f64) -> f64 {
    if tol.is_finite() && tol > 0.0 {
        tol
    } else {
        TAU_RANK
    }
}

/// Евклидова норма среза с масштабированием. / Scaled Euclidean norm of a slice.
fn scaled_norm(xs: &[f64]) -> f64 {
    let mut scale = 0.0f64;
    for &x in xs {
        let a = x.abs();
        if a > scale {
            scale = a;
        }
    }
    if !(scale > EPS_GUARD) {
        return 0.0;
    }
    let mut acc = NeumaierSum::new();
    for &x in xs {
        let t = x / scale;
        acc.add(t * t);
    }
    scale * libm::sqrt(acc.total())
}

/// Норма столбца матрицы (шаговый доступ, без аллокаций).
/// Norm of a matrix column (strided access, allocation-free).
fn col_norm(a: &DenseMat, c: usize) -> f64 {
    let rows = a.rows();
    let mut scale = 0.0f64;
    for r in 0..rows {
        let v = a.get(r, c).abs();
        if v > scale {
            scale = v;
        }
    }
    if !(scale > EPS_GUARD) {
        return 0.0;
    }
    let mut acc = NeumaierSum::new();
    for r in 0..rows {
        let t = a.get(r, c) / scale;
        acc.add(t * t);
    }
    scale * libm::sqrt(acc.total())
}

/// SVD в экономной форме: `A = U·diag(s)·Vᵀ`.
/// Economy-size SVD: `A = U·diag(s)·Vᵀ`.
///
/// Размеры: `u` — `m×k`, `s` — `k`, `vt` — `k×n`, где `k = min(m, n)`;
/// сингулярные числа упорядочены по убыванию.
/// Sizes: `u` is `m×k`, `s` is `k`, `vt` is `k×n` with `k = min(m, n)`; the
/// singular values are sorted in descending order.
///
/// # Математика / Math
/// `MATH.md` §9: односторонний Якоби для малых блоков; ранг `#{σᵢ > τ·σ₁}`,
/// нуль-пространство — дополнение к строчному пространству, `A⁺ = V Σ⁺ Uᵀ`.
/// `MATH.md` §9: one-sided Jacobi for small blocks; rank `#{σᵢ > τ·σ₁}`, the
/// nullspace is the complement of the row space, `A⁺ = V Σ⁺ Uᵀ`.
///
/// # Вырождения / Degeneracies
/// При `σ ≈ 0` соответствующий столбец `u` остаётся нулевым: `UᵀU = I`
/// гарантируется только при полном ранге. На `rank`, `condition`,
/// `nullspace` и `pseudo_inverse` это не влияет.
/// For `σ ≈ 0` the corresponding column of `u` stays zero: `UᵀU = I` holds only
/// at full rank. This does not affect `rank`, `condition`, `nullspace` or
/// `pseudo_inverse`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
pub struct Svd {
    /// Левые сингулярные векторы (по столбцам), `m×k`.
    /// Left singular vectors (by columns), `m×k`.
    pub u: DenseMat,
    /// Сингулярные числа по убыванию. / Singular values in descending order.
    pub s: Vec<f64>,
    /// Транспонированные правые векторы (по строкам), `k×n`.
    /// Transposed right singular vectors (by rows), `k×n`.
    pub vt: DenseMat,
}

/// Односторонний Якоби (Хестенс) для матрицы с `rows ≥ cols`.
/// One-sided Jacobi (Hestenes) for a matrix with `rows ≥ cols`.
///
/// Возвращает нормы столбцов **по исходным индексам** и порядок позиций
/// по убыванию норм (при равенстве — по возрастанию индекса).
/// Returns column norms **indexed by the original columns** and the position
/// order by descending norm (ties broken by ascending index).
fn jacobi_columns(w: &mut DenseMat, v: &mut DenseMat) -> (Vec<f64>, Vec<usize>) {
    let m = w.rows();
    let n = w.cols();
    for _ in 0..JACOBI_MAX_SWEEPS {
        let mut rotated = false;
        for p in 0..n {
            for q in (p + 1)..n {
                let mut alpha = NeumaierSum::new();
                let mut beta = NeumaierSum::new();
                let mut gamma = NeumaierSum::new();
                for i in 0..m {
                    let a = w.get(i, p);
                    let b = w.get(i, q);
                    alpha.add(a * a);
                    beta.add(b * b);
                    gamma.add(a * b);
                }
                let al = alpha.total();
                let be = beta.total();
                let ga = gamma.total();
                let scale = libm::sqrt(al * be);
                if !(scale > EPS_GUARD) || !(ga.abs() > JACOBI_ORTH_REL * scale) {
                    continue;
                }
                let zeta = (be - al) / (2.0 * ga);
                let sign = if zeta >= 0.0 { 1.0 } else { -1.0 };
                let t = sign / (zeta.abs() + libm::hypot(1.0, zeta));
                if t == 0.0 {
                    continue;
                }
                let c = 1.0 / libm::hypot(1.0, t);
                let s = c * t;
                for i in 0..m {
                    let a = w.get(i, p);
                    let b = w.get(i, q);
                    w.set(i, p, c * a - s * b);
                    w.set(i, q, s * a + c * b);
                }
                for i in 0..n {
                    let a = v.get(i, p);
                    let b = v.get(i, q);
                    v.set(i, p, c * a - s * b);
                    v.set(i, q, s * a + c * b);
                }
                rotated = true;
            }
        }
        if !rotated {
            break;
        }
    }

    let mut sigma = Vec::with_capacity(n);
    for c in 0..n {
        let s = col_norm(w, c);
        if s > EPS_GUARD {
            for i in 0..m {
                let val = w.get(i, c) / s;
                w.set(i, c, val);
            }
        }
        sigma.push(s);
    }

    let mut order = Vec::with_capacity(n);
    for j in 0..n {
        order.push(j);
    }
    // Сортировка вставками: устойчива, полный порядок через total_cmp.
    // Insertion sort: stable, total order via total_cmp.
    for i in 1..n {
        let key = match order.get(i) {
            Some(&k) => k,
            None => continue,
        };
        let ks = sigma.get(key).copied().unwrap_or(0.0);
        let mut j = i;
        while j > 0 {
            let prev = match order.get(j - 1) {
                Some(&p) => p,
                None => break,
            };
            let ps = sigma.get(prev).copied().unwrap_or(0.0);
            let after = match ps.total_cmp(&ks) {
                Ordering::Less => true,
                Ordering::Greater => false,
                Ordering::Equal => prev > key,
            };
            if !after {
                break;
            }
            if let Some(slot) = order.get_mut(j) {
                *slot = prev;
            }
            j -= 1;
        }
        if let Some(slot) = order.get_mut(j) {
            *slot = key;
        }
    }
    (sigma, order)
}

/// SVD малого плотного блока односторонним Якоби.
/// One-sided Jacobi SVD of a small dense block.
///
/// # Математика / Math
/// `MATH.md` §9: для малых блоков — односторонний Якоби (вращения столбцов
/// до ортогональности), `σᵢ = ‖W[:,i]‖`, `A = U Σ Vᵀ`.
/// `MATH.md` §9: one-sided Jacobi for small blocks (column rotations until
/// orthogonality), `σᵢ = ‖W[:,i]‖`, `A = U Σ Vᵀ`.
///
/// # Сложность / Complexity
/// O(m·n²·sweeps), итеративно, без рекурсии; предназначено для `k ≤ DENSE_LIMIT`.
/// Аллокации — один раз на вызов.
/// O(m·n²·sweeps), iterative, non-recursive; intended for `k ≤ DENSE_LIMIT`.
/// Allocations happen once per call.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет; пустая матрица даёт пустой спектр. Ограничений на размер нет,
/// но кубическая стоимость — ответственность вызывающего (`MATH.md` §19).
/// No panics; an empty matrix yields an empty spectrum. There is no size limit,
/// but the cubic cost is the caller's responsibility (`MATH.md` §19).
pub fn svd_small(a: &DenseMat) -> Result<Svd> {
    let m = a.rows();
    let n = a.cols();
    let k = m.min(n);
    if k == 0 {
        return Ok(Svd {
            u: DenseMat::new(m, 0),
            s: Vec::new(),
            vt: DenseMat::new(0, n),
        });
    }

    if m >= n {
        let mut w = DenseMat::from_data(m, n, a.data().to_vec());
        let mut v = DenseMat::identity(n);
        let (sigma, order) = jacobi_columns(&mut w, &mut v);
        let mut u = DenseMat::new(m, k);
        let mut vt = DenseMat::new(k, n);
        let mut s = Vec::with_capacity(k);
        for (j, &orig) in order.iter().enumerate().take(k) {
            s.push(sigma.get(orig).copied().unwrap_or(0.0));
            for i in 0..m {
                u.set(i, j, w.get(i, orig));
            }
            for t in 0..n {
                vt.set(j, t, v.get(t, orig));
            }
        }
        Ok(Svd { u, s, vt })
    } else {
        // Aᵀ имеет rows ≥ cols: Aᵀ = U' Σ V'ᵀ ⇒ A = V' Σ U'ᵀ.
        // Aᵀ has rows ≥ cols: Aᵀ = U' Σ V'ᵀ ⇒ A = V' Σ U'ᵀ.
        let mut at = Vec::with_capacity(n.saturating_mul(m));
        for i in 0..n {
            for j in 0..m {
                at.push(a.get(j, i));
            }
        }
        let mut w = DenseMat::from_data(n, m, at);
        let mut v = DenseMat::identity(m);
        let (sigma, order) = jacobi_columns(&mut w, &mut v);
        let mut u = DenseMat::new(m, k);
        let mut vt = DenseMat::new(k, n);
        let mut s = Vec::with_capacity(k);
        for (j, &orig) in order.iter().enumerate().take(k) {
            s.push(sigma.get(orig).copied().unwrap_or(0.0));
            for i in 0..m {
                u.set(i, j, v.get(i, orig));
            }
            for t in 0..n {
                vt.set(j, t, w.get(t, orig));
            }
        }
        Ok(Svd { u, s, vt })
    }
}

impl Svd {
    /// Численный ранг: `#{σᵢ > tol·σ₁}`. / Numerical rank: `#{σᵢ > tol·σ₁}`.
    ///
    /// # Математика / Math
    /// `MATH.md` §9–§10: ранг только по SVD/RRQR, не по LU.
    /// `MATH.md` §9–§10: rank via SVD/RRQR only, never via LU.
    pub fn rank(&self, tol: f64) -> usize {
        let t = sanitize_tol(tol);
        let smax = self.s.first().copied().unwrap_or(0.0);
        if !(smax > EPS_GUARD) {
            return 0;
        }
        let thr = t * smax;
        let mut r = 0usize;
        for &s in &self.s {
            if s > thr {
                r = r.saturating_add(1);
            }
        }
        r
    }

    /// Обусловленность `κ = σ₁/σₙ`; при `σₙ ≈ 0` — бесконечность.
    /// Condition number `κ = σ₁/σₙ`; infinity when `σₙ ≈ 0`.
    ///
    /// # Вырождения / Degeneracies
    /// Пустой спектр → `1.0` (тривиальное отображение, нет информации о масштабе).
    /// An empty spectrum yields `1.0` (a trivial map, no scale information).
    pub fn condition(&self) -> f64 {
        let smax = self.s.first().copied().unwrap_or(0.0);
        let smin = self.s.last().copied().unwrap_or(0.0);
        if self.s.is_empty() {
            return 1.0;
        }
        if !smax.is_finite() || !(smin > EPS_GUARD) {
            return f64::INFINITY;
        }
        smax / smin
    }

    /// Ортонормированный базис нуль-пространства: `n × (n − rank)`.
    /// Orthonormal nullspace basis: `n × (n − rank)`.
    ///
    /// # Математика / Math
    /// `MATH.md` §9: `N = V[:, rank:]`. В экономной форме недостающие направления
    /// достраиваются Грамом–Шмидтом (двукратная реортогонализация) из канонического
    /// базиса; на каждом шаге берётся направление с максимальным остатком.
    /// `MATH.md` §9: `N = V[:, rank:]`. In the economy form the missing directions
    /// are completed by Gram–Schmidt (twice re-orthogonalised) from the canonical
    /// basis; each step picks the direction with the largest residual.
    ///
    /// # Сложность / Complexity
    /// O(n³), итеративно; буферы кандидата выделяются один раз.
    /// O(n³), iterative; candidate buffers are allocated once.
    pub fn nullspace(&self, tol: f64) -> DenseMat {
        let n = self.vt.cols();
        let r = self.rank(tol).min(n);
        let ncols = n.saturating_sub(r);
        let mut out = DenseMat::new(n, ncols);
        if ncols == 0 {
            return out;
        }
        let mut basis = DenseMat::new(n, n);
        let mut nb = 0usize;
        for i in 0..r {
            for t in 0..n {
                basis.set(i, t, self.vt.get(i, t));
            }
            nb = nb.saturating_add(1);
        }
        let mut cand = alloc::vec![0.0f64; n];
        let mut best = alloc::vec![0.0f64; n];
        for col in 0..ncols {
            let mut best_norm = 0.0f64;
            let mut found = false;
            for j in 0..n {
                for (t, slot) in cand.iter_mut().enumerate() {
                    *slot = if t == j { 1.0 } else { 0.0 };
                }
                for _ in 0..2 {
                    for b in 0..nb {
                        let mut dot = NeumaierSum::new();
                        for t in 0..n {
                            dot.add(basis.get(b, t) * cand[t]);
                        }
                        let d = dot.total();
                        for t in 0..n {
                            cand[t] -= d * basis.get(b, t);
                        }
                    }
                }
                let nrm = scaled_norm(&cand);
                if nrm > best_norm {
                    best_norm = nrm;
                    best.copy_from_slice(&cand);
                    found = true;
                }
            }
            if !found || !(best_norm > NULLSPACE_DEP_REL) {
                break;
            }
            for t in 0..n {
                let v = best[t] / best_norm;
                out.set(t, col, v);
                basis.set(nb, t, v);
            }
            nb = nb.saturating_add(1);
        }
        out
    }

    /// Псевдообратная Мура–Пенроуза `A⁺ = V Σ⁺ Uᵀ`, размер `n × m`.
    /// Moore–Penrose pseudo-inverse `A⁺ = V Σ⁺ Uᵀ`, size `n × m`.
    ///
    /// # Математика / Math
    /// `MATH.md` §9: обращения только сингулярных чисел выше порога ранга.
    /// `MATH.md` §9: only singular values above the rank threshold are inverted.
    ///
    /// # Сложность / Complexity
    /// O(rank·n·m), без рекурсии. / O(rank·n·m), non-recursive.
    pub fn pseudo_inverse(&self, tol: f64) -> DenseMat {
        let n = self.vt.cols();
        let m = self.u.rows();
        let r = self.rank(tol).min(self.s.len());
        let mut out = DenseMat::new(n, m);
        for i in 0..r {
            let s = self.s.get(i).copied().unwrap_or(0.0);
            if !(s > EPS_GUARD) {
                continue;
            }
            let inv = 1.0 / s;
            for a in 0..n {
                let va = self.vt.get(i, a);
                for b in 0..m {
                    let v = out.get(a, b) + inv * va * self.u.get(b, i);
                    out.set(a, b, v);
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::{svd_small, Svd};
    use crate::matrix::dense::DenseMat;
    use ogcs_core::{TAU_RANK, TAU_RELATIVE};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn from_rows(rows: usize, cols: usize, vals: &[f64]) -> DenseMat {
        let mut a = DenseMat::new(rows, cols);
        for (k, v) in vals.iter().enumerate() {
            a.set(k / cols, k % cols, *v);
        }
        a
    }

    fn mat_mul(a: &DenseMat, b: &DenseMat) -> DenseMat {
        let m = a.rows();
        let k = a.cols();
        let n = b.cols();
        let mut out = DenseMat::new(m, n);
        for i in 0..m {
            for j in 0..n {
                let mut s = 0.0;
                for t in 0..k {
                    s += a.get(i, t) * b.get(t, j);
                }
                out.set(i, j, s);
            }
        }
        out
    }

    fn reconstruct(f: &Svd) -> DenseMat {
        let m = f.u.rows();
        let k = f.s.len();
        let mut us = DenseMat::new(m, k);
        for i in 0..m {
            for j in 0..k {
                us.set(i, j, f.u.get(i, j) * f.s[j]);
            }
        }
        mat_mul(&us, &f.vt)
    }

    fn tall() -> DenseMat {
        from_rows(3, 2, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    }

    fn wide() -> DenseMat {
        from_rows(2, 3, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    }

    fn deficient() -> DenseMat {
        from_rows(3, 3, &[1.0, 2.0, 3.0, 2.0, 1.0, 3.0, 3.0, 0.0, 3.0])
    }

    #[test]
    fn svd_small_reconstructs_tall_matrix() {
        let a = tall();
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let back = reconstruct(&f);
            for i in 0..a.rows() {
                for j in 0..a.cols() {
                    assert!(close(back.get(i, j), a.get(i, j)));
                }
            }
        }
    }

    #[test]
    fn svd_small_reconstructs_wide_matrix() {
        let a = wide();
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.u.rows(), 2);
            assert_eq!(f.vt.cols(), 3);
            let back = reconstruct(&f);
            for i in 0..a.rows() {
                for j in 0..a.cols() {
                    assert!(close(back.get(i, j), a.get(i, j)));
                }
            }
        }
    }

    #[test]
    fn svd_small_singular_values_of_diagonal_are_sorted() {
        let mut a = DenseMat::new(3, 3);
        a.set(0, 0, 3.0);
        a.set(1, 1, 1.0);
        a.set(2, 2, 2.0);
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.s.len(), 3);
            assert!(close(f.s[0], 3.0));
            assert!(close(f.s[1], 2.0));
            assert!(close(f.s[2], 1.0));
        }
    }

    #[test]
    fn svd_small_u_columns_are_orthonormal_at_full_rank() {
        let a = tall();
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let k = f.s.len();
            for i in 0..k {
                for j in 0..k {
                    let mut s = 0.0;
                    for t in 0..f.u.rows() {
                        s += f.u.get(t, i) * f.u.get(t, j);
                    }
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!(close(s, want));
                }
            }
        }
    }

    #[test]
    fn svd_rank_detects_deficiency() {
        let a = deficient();
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.rank(TAU_RANK), 2);
        }
    }

    #[test]
    fn svd_condition_of_diagonal_matches_ratio() {
        let mut a = DenseMat::new(2, 2);
        a.set(0, 0, 1.0);
        a.set(1, 1, 1.0e-8);
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let k = f.condition();
            assert!((k - 1.0e8).abs() <= TAU_RELATIVE * (1.0 + k));
        }
    }

    #[test]
    fn svd_condition_of_zero_is_infinite() {
        let a = DenseMat::new(2, 2);
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.condition().is_infinite());
            assert_eq!(f.rank(TAU_RANK), 0);
        }
    }

    #[test]
    fn svd_nullspace_is_annihilated_and_orthonormal() {
        let a = deficient();
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let ns = f.nullspace(TAU_RANK);
            assert_eq!(ns.rows(), 3);
            assert_eq!(ns.cols(), 1);
            let prod = mat_mul(&a, &ns);
            for i in 0..prod.rows() {
                for j in 0..prod.cols() {
                    assert!(close(prod.get(i, j), 0.0));
                }
            }
            let mut norm = 0.0;
            for t in 0..ns.rows() {
                norm += ns.get(t, 0) * ns.get(t, 0);
            }
            assert!(close(norm, 1.0));
        }
    }

    #[test]
    fn svd_nullspace_of_wide_matrix_has_expected_dimension() {
        let a = wide();
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let ns = f.nullspace(TAU_RANK);
            assert_eq!(ns.cols(), 1);
            let prod = mat_mul(&a, &ns);
            for i in 0..prod.rows() {
                for j in 0..prod.cols() {
                    assert!(close(prod.get(i, j), 0.0));
                }
            }
        }
    }

    #[test]
    fn svd_pseudo_inverse_satisfies_moore_penrose_identity() {
        let a = tall();
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let pinv = f.pseudo_inverse(TAU_RANK);
            assert_eq!(pinv.rows(), 2);
            assert_eq!(pinv.cols(), 3);
            let apa = mat_mul(&mat_mul(&a, &pinv), &a);
            for i in 0..a.rows() {
                for j in 0..a.cols() {
                    assert!(close(apa.get(i, j), a.get(i, j)));
                }
            }
        }
    }

    #[test]
    fn svd_pseudo_inverse_of_invertible_matches_inverse() {
        let a = from_rows(2, 2, &[2.0, 1.0, 1.0, 3.0]);
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let pinv = f.pseudo_inverse(TAU_RANK);
            let prod = mat_mul(&a, &pinv);
            for i in 0..2 {
                for j in 0..2 {
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!(close(prod.get(i, j), want));
                }
            }
        }
    }

    #[test]
    fn svd_small_empty_matrix_is_ok() {
        let a = DenseMat::new(0, 0);
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert!(f.s.is_empty());
            assert_eq!(f.rank(TAU_RANK), 0);
            assert!(close(f.condition(), 1.0));
        }
    }

    #[test]
    fn svd_small_ill_conditioned_matrix_reconstructs() {
        let mut a = DenseMat::new(3, 3);
        a.set(0, 0, 1.0e6);
        a.set(1, 1, 1.0);
        a.set(2, 2, 1.0e-4);
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.rank(TAU_RANK), 3);
            let back = reconstruct(&f);
            for i in 0..3 {
                for j in 0..3 {
                    let want = a.get(i, j);
                    assert!((back.get(i, j) - want).abs() <= TAU_RELATIVE * (1.0 + want.abs()));
                }
            }
        }
    }

    #[test]
    fn svd_rank_excludes_singular_value_at_threshold() {
        let mut a = DenseMat::new(2, 2);
        a.set(0, 0, 1.0);
        a.set(1, 1, TAU_RANK);
        let f = svd_small(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            // Порог строгий: σ₂ == tol·σ₁ не входит в ранг.
            // The threshold is strict: σ₂ == tol·σ₁ is not counted.
            assert_eq!(f.rank(TAU_RANK), 1);
        }
    }
}
