// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/decomposition/qr.rs
// Назначение: QR Хаусхолдера и ранг-раскрывающий QR (Businger–Golub), МНК и нуль-пространство.
// Purpose   : Householder QR and rank-revealing QR (Businger–Golub), least squares, nullspace.
//
// Математика: MATH.md §9 (QR: v = x + sign(x₁)|x|e₁, H = I − 2vvᵀ/(vᵀv); RRQR;
//             ранг = #{|R_kk| > τ_rank·|R₁₁|}), §20 (TAU_RANK, DENSE_LIMIT, EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, alloc, libm.

use crate::matrix::dense::DenseMat;
use crate::robust::summation::NeumaierSum;
use alloc::vec::Vec;
use ogcs_core::{Error, Result, SmallVec, EPS_GUARD, TAU_RANK};

/// Порог плотного блока (`MATH.md` §20: DENSE_LIMIT = 64) — inline-ёмкость буферов.
/// Dense block threshold (`MATH.md` §20: DENSE_LIMIT = 64) — inline buffer capacity.
const DENSE_LIMIT: usize = 64;

/// Порог пересчёта остаточной нормы при сокращении, ≈ √ε_machine (`MATH.md` §11).
/// Recompute threshold for residual norms under cancellation, ≈ √ε_machine (`MATH.md` §11).
const NORM_UPDATE_GUARD: f64 = 1.49e-8;

/// Приводит порог ранга к положительному конечному значению.
/// Clamps the rank threshold to a positive finite value.
fn sanitize_tol(tol: f64) -> f64 {
    if tol.is_finite() && tol > 0.0 {
        tol
    } else {
        TAU_RANK
    }
}

/// Евклидова норма среза с масштабированием (без переполнения).
/// Scaled Euclidean norm of a slice (overflow-free).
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

/// Норма столбца `c` по строкам `r0..rows` (шаговый доступ, без аллокаций).
/// Norm of column `c` over rows `r0..rows` (strided access, allocation-free).
fn col_norm_from(a: &DenseMat, c: usize, r0: usize) -> f64 {
    let rows = a.rows();
    let mut scale = 0.0f64;
    for r in r0..rows {
        let v = a.get(r, c).abs();
        if v > scale {
            scale = v;
        }
    }
    if !(scale > EPS_GUARD) {
        return 0.0;
    }
    let mut acc = NeumaierSum::new();
    for r in r0..rows {
        let t = a.get(r, c) / scale;
        acc.add(t * t);
    }
    scale * libm::sqrt(acc.total())
}

/// QR-разложение: `A·P = Q·R`, `P` — перестановка столбцов `perm`.
/// QR factorisation: `A·P = Q·R`, where `P` is the column permutation `perm`.
///
/// `q` — ортогональная `m×m`, `r` — верхнетреугольная `m×n`,
/// `perm[i]` — исходный индекс столбца, стоящего на позиции `i`,
/// `rank` — число `|R_kk| > tol·|R₁₁|`.
/// `q` is orthogonal `m×m`, `r` is upper triangular `m×n`, `perm[i]` is the
/// original index of the column now at position `i`, and `rank` counts
/// `|R_kk| > tol·|R₁₁|`.
///
/// # Математика / Math
/// `MATH.md` §9: отражения Хаусхолдера `v = x + sign(x₁)|x|e₁`,
/// `H = I − 2vvᵀ/(vᵀv)` (вектор нормируется, что эквивалентно);
/// RRQR — выбор столбца с максимальной остаточной.normой (Businger–Golub).
/// `MATH.md` §9: Householder reflections `v = x + sign(x₁)|x|e₁`,
/// `H = I − 2vvᵀ/(vᵀv)` (the vector is normalised, which is equivalent);
/// RRQR picks the column with the largest residual norm (Businger–Golub).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// O(m·n·min(m,n)), итеративно, без рекурсии; буферы переиспользуются внутри
/// факторизации, аллокации — один раз на вызов.
/// O(m·n·min(m,n)), iterative, non-recursive; buffers are reused inside the
/// factorisation, allocations happen once per call.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размеров в `solve_least_squares`;
/// `Numerical` — нулевой ведущий элемент в ранговом блоке.
/// `InvalidModel` — size mismatch in `solve_least_squares`;
/// `Numerical` — a zero pivot inside the rank block.
pub struct Qr {
    /// Ортогональный множитель `m×m`. / The orthogonal factor `m×m`.
    pub q: DenseMat,
    /// Верхнетреугольный множитель `m×n`. / The upper-triangular factor `m×n`.
    pub r: DenseMat,
    /// Перестановка столбцов. / The column permutation.
    pub perm: Vec<usize>,
    /// Численный ранг по порогу. / The numerical rank by threshold.
    pub rank: usize,
}

/// Общий движок: отражения Хаусхолдера, опционально с выбором столбцов.
/// Shared engine: Householder reflections, optionally with column pivoting.
fn householder(a: &DenseMat, pivot: bool, tol: f64) -> Result<Qr> {
    let m = a.rows();
    let n = a.cols();
    let kmax = m.min(n);
    let mut r = DenseMat::from_data(m, n, a.data().to_vec());
    let mut q = DenseMat::identity(m);
    let mut perm = Vec::with_capacity(n);
    for j in 0..n {
        perm.push(j);
    }
    let mut cn = Vec::with_capacity(n);
    if pivot {
        for j in 0..n {
            cn.push(col_norm_from(&r, j, 0));
        }
    }
    let mut v = Vec::with_capacity(m);
    v.resize(m, 0.0);
    let mut rank = 0usize;
    let mut r00 = 0.0f64;

    for k in 0..kmax {
        if pivot {
            // Businger–Golub: столбец с максимальной остаточной нормой.
            // Businger–Golub: the column with the largest residual norm.
            let mut best = -1.0;
            let mut bj = k;
            for j in k..n {
                let c = cn.get(j).copied().unwrap_or(0.0);
                if c > best {
                    best = c;
                    bj = j;
                }
            }
            if !(best > EPS_GUARD) {
                break;
            }
            if bj != k {
                for i in 0..m {
                    let x = r.get(i, k);
                    let y = r.get(i, bj);
                    r.set(i, k, y);
                    r.set(i, bj, x);
                }
                perm.swap(k, bj);
                cn.swap(k, bj);
            }
        }

        let len = m.saturating_sub(k);
        for t in 0..len {
            if let Some(slot) = v.get_mut(t) {
                *slot = r.get(k.saturating_add(t), k);
            }
        }
        let nx = scaled_norm(&v[..len]);
        if nx > EPS_GUARD {
            let x0 = v[0];
            // Знак выбирается против x₀: сокращения нет.
            // The sign opposes x₀: no cancellation.
            let alpha = if x0 >= 0.0 { -nx } else { nx };
            v[0] = x0 - alpha;
            let nv = scaled_norm(&v[..len]);
            if nv > EPS_GUARD {
                for t in 0..len {
                    if let Some(slot) = v.get_mut(t) {
                        *slot /= nv;
                    }
                }
                // R ← H·R / apply H to R.
                for j in k..n {
                    let mut dot = NeumaierSum::new();
                    for t in 0..len {
                        dot.add(v[t] * r.get(k.saturating_add(t), j));
                    }
                    let d2 = 2.0 * dot.total();
                    for t in 0..len {
                        let i = k.saturating_add(t);
                        let val = r.get(i, j) - d2 * v[t];
                        r.set(i, j, val);
                    }
                }
                // Q ← Q·H / accumulate Q.
                for i in 0..m {
                    let mut dot = NeumaierSum::new();
                    for t in 0..len {
                        dot.add(q.get(i, k.saturating_add(t)) * v[t]);
                    }
                    let d2 = 2.0 * dot.total();
                    for t in 0..len {
                        let c = k.saturating_add(t);
                        let val = q.get(i, c) - d2 * v[t];
                        q.set(i, c, val);
                    }
                }
            }
            // Точная треугольная форма столбца k.
            // Exact triangular form of column k.
            r.set(k, k, alpha);
            for i in (k + 1)..m {
                r.set(i, k, 0.0);
            }
        }

        if k == 0 {
            r00 = r.get(0, 0).abs();
        }
        if r.get(k, k).abs() > tol * r00 {
            rank = rank.saturating_add(1);
        }

        if pivot {
            // Обновление остаточных норм с защитой от сокращения.
            // Residual norm update with a cancellation guard.
            for j in (k + 1)..n {
                let old = cn.get(j).copied().unwrap_or(0.0);
                let rkj = r.get(k, j);
                let mut sq = old * old - rkj * rkj;
                if sq < 0.0 {
                    sq = 0.0;
                }
                let mut next = libm::sqrt(sq);
                if next <= NORM_UPDATE_GUARD * old {
                    next = col_norm_from(&r, j, k.saturating_add(1));
                }
                if let Some(slot) = cn.get_mut(j) {
                    *slot = next;
                }
            }
        }
    }

    Ok(Qr { q, r, perm, rank })
}

impl Qr {
    /// QR без выбора столбцов; ранг считается по `TAU_RANK`.
    /// QR without column pivoting; the rank uses `TAU_RANK`.
    ///
    /// # Ошибки / Errors
    /// Паник нет; вырожденные столбцы просто не увеличивают ранг.
    /// No panics; degenerate columns simply do not increase the rank.
    pub fn factor(a: &DenseMat) -> Result<Self> {
        householder(a, false, TAU_RANK)
    }

    /// Ранг-раскрывающий QR с выбором столбцов и порогом `tol`.
    /// Rank-revealing QR with column pivoting and threshold `tol`.
    ///
    /// # Математика / Math
    /// `MATH.md` §9: ранг `= #{|R_kk| > tol·|R₁₁|}`; `tol ≤ 0` или неконечный
    /// заменяется на `TAU_RANK`.
    /// `MATH.md` §9: rank `= #{|R_kk| > tol·|R₁₁|}`; a non-positive or non-finite
    /// `tol` is replaced by `TAU_RANK`.
    pub fn rank_revealing(a: &DenseMat, tol: f64) -> Result<Self> {
        householder(a, true, sanitize_tol(tol))
    }

    /// Минимальная по норме поправка МНК: `min ‖A·x − b‖` через `R x = Qᵀb`.
    /// Least-squares solution: `min ‖A·x − b‖` via `R x = Qᵀb`.
    ///
    /// Компоненты вне рангового блока полагаются нулевыми (в переставленном
    /// базисе), затем перестановка снимается.
    /// Components outside the rank block are set to zero (in the permuted
    /// basis); the permutation is then undone.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — `b.len() != rows(A)` или `x.len() != cols(A)`;
    /// `Numerical` — нулевой диагональный элемент внутри рангового блока.
    /// `InvalidModel` — `b.len() != rows(A)` or `x.len() != cols(A)`;
    /// `Numerical` — a zero diagonal entry inside the rank block.
    pub fn solve_least_squares(&self, b: &[f64], x: &mut [f64]) -> Result<()> {
        let m = self.q.rows();
        let n = self.r.cols();
        if b.len() != m {
            return Err(Error::InvalidModel("QR least squares: rhs size mismatch"));
        }
        if x.len() != n {
            return Err(Error::InvalidModel(
                "QR least squares: solution size mismatch",
            ));
        }
        let rank = self.rank.min(m).min(n);
        // y = Qᵀ·b / y = Qᵀ·b.
        let mut y: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
        for i in 0..m {
            let mut acc = NeumaierSum::new();
            for t in 0..m {
                acc.add(self.q.get(t, i) * b[t]);
            }
            y.push(acc.total());
        }
        let mut xp: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
        for _ in 0..n {
            xp.push(0.0);
        }
        for i in (0..rank).rev() {
            let d = self.r.get(i, i);
            if !(d.abs() > EPS_GUARD) {
                return Err(Error::Numerical {
                    block: 0,
                    reason: "QR: zero diagonal in rank block",
                });
            }
            let mut s = y[i];
            for j in (i + 1)..rank {
                s -= self.r.get(i, j) * xp[j];
            }
            xp[i] = s / d;
        }
        for i in 0..n {
            let orig = self.perm.get(i).copied().unwrap_or(i);
            if let Some(slot) = x.get_mut(orig) {
                *slot = xp[i];
            }
        }
        Ok(())
    }

    /// Базис нуль-пространства: `n × (n − rank)`, столбцы получаются обратной
    /// подстановкой по свободным позициям `rank..n` и снятием перестановки.
    /// Nullspace basis: `n × (n − rank)`; columns come from back substitution
    /// over the free positions `rank..n` with the permutation undone.
    ///
    /// # Математика / Math
    /// `MATH.md` §9: нуль-пространство из QR; базис не ортонормирован
    /// (ортонормированный вариант — `Svd::nullspace`).
    /// `MATH.md` §9: nullspace from QR; the basis is not orthonormal (use
    /// `Svd::nullspace` for an orthonormal one).
    ///
    /// # Сложность / Complexity
    /// O(n²·(n − rank)), буфер столбца переиспользуется.
    /// O(n²·(n − rank)), the column buffer is reused.
    pub fn nullspace(&self, tol: f64) -> DenseMat {
        let n = self.r.cols();
        let kmax = self.q.rows().min(n);
        let t = sanitize_tol(tol);
        let r00 = self.r.get(0, 0).abs();
        let mut rank = 0usize;
        for k in 0..kmax {
            if self.r.get(k, k).abs() > t * r00 {
                rank = rank.saturating_add(1);
            }
        }
        let ncols = n.saturating_sub(rank);
        let mut out = DenseMat::new(n, ncols);
        let mut z: SmallVec<f64, DENSE_LIMIT> = SmallVec::new();
        for _ in 0..n {
            z.push(0.0);
        }
        let mut col = 0usize;
        for f in rank..n {
            for slot in z.iter_mut() {
                *slot = 0.0;
            }
            if let Some(slot) = z.get_mut(f) {
                *slot = 1.0;
            }
            for i in (0..rank).rev() {
                let d = self.r.get(i, i);
                if !(d.abs() > EPS_GUARD) {
                    continue;
                }
                let mut s = -self.r.get(i, f);
                for j in (i + 1)..rank {
                    s -= self.r.get(i, j) * z[j];
                }
                if let Some(slot) = z.get_mut(i) {
                    *slot = s / d;
                }
            }
            for i in 0..n {
                let orig = self.perm.get(i).copied().unwrap_or(i);
                out.set(orig, col, z[i]);
            }
            col = col.saturating_add(1);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::Qr;
    use crate::matrix::dense::DenseMat;
    use alloc::vec::Vec;
    use ogcs_core::{Error, TAU_RANK, TAU_RELATIVE};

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

    fn sample() -> DenseMat {
        from_rows(3, 2, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    }

    #[test]
    fn qr_factor_reconstructs_a() {
        let a = sample();
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let qr = mat_mul(&f.q, &f.r);
            for i in 0..a.rows() {
                for j in 0..a.cols() {
                    let orig = f.perm[j];
                    assert!(close(qr.get(i, j), a.get(i, orig)));
                }
            }
        }
    }

    #[test]
    fn qr_q_is_orthogonal() {
        let a = sample();
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let m = f.q.rows();
            for i in 0..m {
                for j in 0..m {
                    let mut s = 0.0;
                    for t in 0..m {
                        s += f.q.get(t, i) * f.q.get(t, j);
                    }
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!(close(s, want));
                }
            }
        }
    }

    #[test]
    fn qr_r_is_upper_triangular() {
        let a = from_rows(3, 3, &[2.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 4.0]);
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            for i in 0..f.r.rows() {
                for j in 0..i.min(f.r.cols()) {
                    assert!(close(f.r.get(i, j), 0.0));
                }
            }
        }
    }

    #[test]
    fn qr_rank_revealing_detects_deficiency() {
        // Третий столбец — сумма первых двух.
        // The third column is the sum of the first two.
        let a = from_rows(3, 3, &[1.0, 2.0, 3.0, 2.0, 1.0, 3.0, 3.0, 0.0, 3.0]);
        let f = Qr::rank_revealing(&a, TAU_RANK);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.rank, 2);
        }
    }

    #[test]
    fn qr_rank_revealing_permutation_is_valid() {
        let a = sample();
        let f = Qr::rank_revealing(&a, TAU_RANK);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut seen: Vec<bool> = alloc::vec![false; a.cols()];
            for &p in &f.perm {
                assert!(p < a.cols());
                seen[p] = true;
            }
            assert!(seen.iter().all(|s| *s));
        }
    }

    #[test]
    fn qr_rank_revealing_reconstructs_permuted_a() {
        let a = from_rows(3, 3, &[1.0, 2.0, 3.0, 2.0, 1.0, 3.0, 3.0, 0.0, 3.0]);
        let f = Qr::rank_revealing(&a, TAU_RANK);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let qr = mat_mul(&f.q, &f.r);
            for i in 0..a.rows() {
                for j in 0..a.cols() {
                    let orig = f.perm[j];
                    assert!(close(qr.get(i, j), a.get(i, orig)));
                }
            }
        }
    }

    #[test]
    fn qr_solve_least_squares_recovers_exact_solution() {
        let a = sample();
        let x_true = [1.0, -1.0];
        let mut b = [0.0; 3];
        a.mul_vec(&x_true, &mut b);
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let mut x = [0.0; 2];
            assert!(f.solve_least_squares(&b, &mut x).is_ok());
            assert!(close(x[0], x_true[0]));
            assert!(close(x[1], x_true[1]));
        }
    }

    #[test]
    fn qr_solve_least_squares_dimension_mismatch_returns_invalid_model() {
        let a = sample();
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let b = [0.0; 2];
            let mut x = [0.0; 2];
            assert!(matches!(
                f.solve_least_squares(&b, &mut x),
                Err(Error::InvalidModel(_))
            ));
            let b3 = [0.0; 3];
            let mut x3 = [0.0; 3];
            assert!(matches!(
                f.solve_least_squares(&b3, &mut x3),
                Err(Error::InvalidModel(_))
            ));
        }
    }

    #[test]
    fn qr_solve_least_squares_rank_deficient_stays_finite() {
        let a = from_rows(3, 3, &[1.0, 2.0, 3.0, 2.0, 1.0, 3.0, 3.0, 0.0, 3.0]);
        let f = Qr::rank_revealing(&a, TAU_RANK);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let b = [6.0, 6.0, 6.0];
            let mut x = [0.0; 3];
            assert!(f.solve_least_squares(&b, &mut x).is_ok());
            for v in x {
                assert!(v.is_finite());
            }
            let mut back = [0.0; 3];
            a.mul_vec(&x, &mut back);
            for k in 0..3 {
                assert!(close(back[k], b[k]));
            }
        }
    }

    #[test]
    fn qr_nullspace_is_annihilated_by_a() {
        let a = from_rows(3, 3, &[1.0, 2.0, 3.0, 2.0, 1.0, 3.0, 3.0, 0.0, 3.0]);
        let f = Qr::rank_revealing(&a, TAU_RANK);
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
        }
    }

    #[test]
    fn qr_nullspace_of_full_rank_is_empty() {
        let a = sample();
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            let ns = f.nullspace(TAU_RANK);
            assert_eq!(ns.cols(), 0);
        }
    }

    #[test]
    fn qr_factor_zero_matrix_has_zero_rank() {
        let a = DenseMat::new(3, 3);
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.rank, 0);
            let ns = f.nullspace(TAU_RANK);
            assert_eq!(ns.cols(), 3);
        }
    }

    #[test]
    fn qr_factor_empty_matrix_is_ok() {
        let a = DenseMat::new(0, 0);
        let f = Qr::factor(&a);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.rank, 0);
        }
    }

    #[test]
    fn qr_factor_ill_conditioned_matrix_reconstructs() {
        // Диагональ с разбросом 1e10: реконструкция обязана остаться точной.
        // A diagonal spanning 1e10: the reconstruction must stay accurate.
        let mut a = DenseMat::new(3, 3);
        a.set(0, 0, 1.0e5);
        a.set(1, 1, 1.0);
        a.set(2, 2, 1.0e-5);
        let f = Qr::rank_revealing(&a, TAU_RANK);
        assert!(f.is_ok());
        if let Ok(f) = f {
            assert_eq!(f.rank, 3);
            let qr = mat_mul(&f.q, &f.r);
            for i in 0..3 {
                for j in 0..3 {
                    let orig = f.perm[j];
                    let want = a.get(i, orig);
                    assert!((qr.get(i, j) - want).abs() <= TAU_RELATIVE * (1.0 + want.abs()));
                }
            }
        }
    }
}
