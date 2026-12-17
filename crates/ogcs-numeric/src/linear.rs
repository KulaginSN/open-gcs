// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/linear.rs
// Назначение: выбор линейного решателя для шага и решение линейных систем шага.
// Purpose   : linear solver selection for the step and solving of step linear systems.
//
// Математика: MATH.md §9 (LU, QR Хаусхолдера, RRQR, Холецкий, односторонний Якоби),
//             §10 (CG, LSQR, JᵀJ + λD, предобусловливание Якоби), §12.3, §20
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: DenseKind и SymbolicCache не объявлены во входных контрактах;
//              определены минимально работоспособно здесь (D-018, Q-001).
// Assumption 1: DenseKind and SymbolicCache are not declared in the input contracts;
//               they are defined minimally and workably here (D-018, Q-001).
// Допущение 2: минимальный контракт sparse — SymbolicChol::analyze(&Pattern),
//              SparseQr::analyze(&Pattern), IterOptions::default(), Pattern::hash(),
//              LinearOperator::apply(&[f64], &mut [f64]), DetMap::{new,get,insert}.
// Assumption 2: the minimal sparse contract is the API listed above.
// Допущение 3: численная фаза разреженных факторизаций не раскрыта контрактом,
//              поэтому для больших блоков шаг считается matrix-free CG по JᵀJ + λD
//              либо LSQR; символьный анализ используется для выбора и кэша.
// Assumption 3: the numeric phase of sparse factorizations is not exposed, so for large
//               blocks the step uses matrix-free CG on JᵀJ + λD or LSQR; the symbolic
//               analysis is used for selection and caching.
// Все обходы итеративны; кубическая сложность только при размере ≤ DENSE_LIMIT.
// All traversals are iterative; cubic complexity only for sizes ≤ DENSE_LIMIT.

use std::sync::Arc;

use ogcs_core::{DetMap, Error, Result};
use ogcs_sparse::{symbolic, Csr, IterOptions, Pattern, SparseQr, SymbolicChol};

use crate::problem::{
    all_finite, dot, norm2, numerical, DENSE_LIMIT, EPS_GUARD, TAU_RANK, TAU_RELATIVE,
};
use crate::workspace::{
    dense_from_csr, gram_dense, gram_diag, row_range, spmv, tspmv, validate_csr,
};

/// Хорошая обусловленность для LU (умолчание, калибруется).
/// Good conditioning for LU (a calibrated default).
const COND_WELL: f64 = 1.0e3;
/// Численная вырожденность: κ ≥ 1/τ_rank (`MATH.md` §20).
/// Numerical singularity: κ ≥ 1/τ_rank (`MATH.md` §20).
const COND_SINGULAR: f64 = 1.0 / TAU_RANK;
/// Размер, выше которого выбирается итерационный решатель (умолчание).
/// Size above which an iterative solver is chosen (a default).
const SPARSE_ITERATIVE_LIMIT: usize = 4096;
/// Лимит итераций CG (умолчание). / CG iteration cap (a default).
const CG_MAX_ITERS: u32 = 200;
/// Относительный допуск CG. / Relative CG tolerance.
const CG_TOL: f64 = TAU_RELATIVE;
/// Лимит итераций LSQR (умолчание). / LSQR iteration cap (a default).
const LSQR_MAX_ITERS: u32 = 200;
/// Лимит развёрток одностороннего Якоби (умолчание).
/// Sweep cap of one-sided Jacobi (a default).
const JACOBI_MAX_SWEEPS: u32 = 30;
/// Порог ортогональности столбцов в Якоби. / Column orthogonality threshold in Jacobi.
const JACOBI_ORTHO_TOL: f64 = 1.0e-15;
/// Демпфирование нулевого столбца. / Damping of a zero column.
const DAMPING_FLOOR: f64 = 1.0;

/// Вид плотного разложения. / Kind of dense decomposition.
///
/// # Математика / Math
/// `MATH.md` §9: LU с частичным выбором, QR Хаусхолдера, RRQR Бусингера–Голуба,
/// SVD односторонним Якоби для малых блоков.
/// `MATH.md` §9: LU with partial pivoting, Householder QR, Businger–Golub RRQR,
/// one-sided Jacobi SVD for small blocks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DenseKind {
    /// LU: только квадратные хорошо обусловленные. / LU: square well-conditioned only.
    Lu,
    /// QR без выбора столбцов. / QR without column pivoting.
    Qr,
    /// RRQR с выбором столбцов и отсечением ранга. / RRQR with pivoting and rank truncation.
    Rrqr,
    /// SVD-псевдообратная. / SVD pseudo-inverse.
    Svd,
}

/// Выбранный линейный решатель шага. / The selected linear step solver.
///
/// # Математика / Math
/// `MATH.md` §9–§10; символьная фаза кэшируется по `Pattern::hash` (ARCHITECTURE.md §9).
/// `MATH.md` §9–§10; the symbolic phase is cached by `Pattern::hash` (ARCHITECTURE.md §9).
#[derive(Clone, Debug)]
pub enum LinearSolver {
    /// Плотное разложение малого блока. / Dense decomposition of a small block.
    Dense(DenseKind),
    /// Разреженный Холецкий по `JᵀJ + λD`. / Sparse Cholesky on `JᵀJ + λD`.
    SparseChol(Arc<SymbolicChol>),
    /// Разреженный QR для прямоугольных/вырожденных. / Sparse QR for rectangular/degenerate.
    SparseQr(Arc<SparseQr>),
    /// Итерационный решатель очень больших блоков. / Iterative solver for very large blocks.
    Iterative(IterOptions),
}

/// Сведения о выполненном линейном шаге. / Facts about the performed linear step.
///
/// # Единицы / Units
/// step_norm — в единицах переменных; rank безразмерен.
/// step_norm is in variable units; rank is dimensionless.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepInfo {
    /// Норма шага ‖δ‖₂. / Step norm ‖δ‖₂.
    pub step_norm: f64,
    /// Имя фактически использованного решателя. / Name of the actually used solver.
    pub solver: &'static str,
    /// Оценка численного ранга. / Numerical rank estimate.
    pub rank: usize,
}

/// Кэш символьных анализов по хешу структуры.
/// Symbolic analysis cache keyed by the structure hash.
///
/// # Математика / Math
/// ARCHITECTURE.md §9: ключ — `Pattern::hash`, инвалидация при смене структуры.
/// ARCHITECTURE.md §9: the key is `Pattern::hash`, invalidated when the structure changes.
#[derive(Default)]
pub struct SymbolicCache {
    /// Символьные Холецкие. / Symbolic Cholesky analyses.
    chol: DetMap<u64, Arc<SymbolicChol>>,
    /// Символьные QR. / Symbolic QR analyses.
    qr: DetMap<u64, Arc<SparseQr>>,
    /// Попадания кэша. / Cache hits.
    hits: u64,
    /// Промахи кэша. / Cache misses.
    misses: u64,
}

impl SymbolicCache {
    /// Получение или построение символьного Холецкого.
    /// Getting or building the symbolic Cholesky.
    fn chol(&mut self, key: u64, p: &Pattern) -> Result<Arc<SymbolicChol>> {
        if let Some(hit) = self.chol.get(&key) {
            self.hits = self.hits.saturating_add(1);
            return Ok(Arc::clone(hit));
        }
        self.misses = self.misses.saturating_add(1);
        let sc = Arc::new(symbolic(p)?);
        self.chol.insert(key, Arc::clone(&sc));
        Ok(sc)
    }

    /// Получение или построение символьного QR.
    /// Getting or building the symbolic QR.
    fn qr(&mut self, key: u64, p: &Pattern) -> Result<Arc<SparseQr>> {
        if let Some(hit) = self.qr.get(&key) {
            self.hits = self.hits.saturating_add(1);
            return Ok(Arc::clone(hit));
        }
        self.misses = self.misses.saturating_add(1);
        let sq = Arc::new(SparseQr::symbolic(p)?);
        self.qr.insert(key, Arc::clone(&sq));
        Ok(sq)
    }
}

/// Выбор линейного решателя по размеру, форме и обусловленности блока.
/// Linear solver selection by block size, shape and conditioning.
///
/// # Математика / Math
/// `MATH.md` §9: ранг — RRQR/SVD, не LU; §19: кубическая сложность только при
/// размере ≤ `DENSE_LIMIT`; §10: разреженные и итерационные методы для больших.
/// `MATH.md` §9: rank via RRQR/SVD, not LU; §19: cubic cost only for sizes ≤ `DENSE_LIMIT`;
/// §10: sparse and iterative methods for large blocks.
///
/// # Единицы / Units
/// condition безразмерна; n, m — счётчики. / condition is dimensionless; n, m are counts.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевое число переменных; `Numerical` — отказ символьной фазы.
/// `InvalidModel` — zero variable count; `Numerical` — symbolic phase failure.
///
/// # Сложность / Complexity
/// O(1) плюс символьный анализ при промахе кэша. / O(1) plus symbolic analysis on a cache miss.
pub fn choose_linear_solver(
    p: &Pattern,
    n: usize,
    m: usize,
    condition: f64,
    cache: &mut SymbolicCache,
) -> Result<LinearSolver> {
    if n == 0 {
        return Err(Error::InvalidModel("numeric: block has no variables"));
    }
    let ill = !condition.is_finite() || condition >= COND_SINGULAR;
    if n <= DENSE_LIMIT && m <= DENSE_LIMIT {
        let kind = if ill {
            DenseKind::Svd
        } else if m == n && condition <= COND_WELL {
            DenseKind::Lu
        } else if m >= n {
            DenseKind::Rrqr
        } else {
            DenseKind::Qr
        };
        return Ok(LinearSolver::Dense(kind));
    }
    if n > SPARSE_ITERATIVE_LIMIT {
        return Ok(LinearSolver::Iterative(IterOptions {
            tol: CG_TOL,
            max_iter: CG_MAX_ITERS,
        }));
    }
    let key = p.hash();
    if m >= n && !ill {
        Ok(LinearSolver::SparseChol(cache.chol(key, p)?))
    } else {
        Ok(LinearSolver::SparseQr(cache.qr(key, p)?))
    }
}

/// Решение линейной системы шага выбранным решателем.
/// Solving the step linear system with the selected solver.
///
/// # Математика / Math
/// `λ = 0`: `J δ = −F` либо МНК; `λ > 0`: `(JᵀJ + λD)δ = −JᵀF`,
/// `D = diag(JᵀJ)` (`MATH.md` §12.3, §10).
/// `λ = 0`: `J δ = −F` or least squares; `λ > 0`: `(JᵀJ + λD)δ = −JᵀF`,
/// `D = diag(JᵀJ)` (`MATH.md` §12.3, §10).
///
/// # Единицы / Units
/// Внутренние безразмерные. / Internal dimensionless units.
///
/// # Ошибки / Errors
/// `InvalidModel` — несовпадение размерностей, неконечные данные, отрицательная λ;
/// `Numerical` — отказ факторизации или вырожденность.
/// `InvalidModel` — dimension mismatch, non-finite data, negative λ;
/// `Numerical` — factorization failure or degeneracy.
///
/// # Сложность / Complexity
/// O(k³) при k ≤ DENSE_LIMIT, иначе matrix-free итерации; без рекурсии.
/// O(k³) for k ≤ DENSE_LIMIT, otherwise matrix-free iterations; non-recursive.
pub fn solve_step(
    ls: &LinearSolver,
    j: &Csr,
    r: &[f64],
    lambda: f64,
    dx: &mut [f64],
) -> Result<StepInfo> {
    let n = dx.len();
    let m = r.len();
    validate_csr(j, n)?;
    if j.rows() != m {
        return Err(Error::InvalidModel(
            "numeric: solve_step dimension mismatch",
        ));
    }
    if !all_finite(r) || !lambda.is_finite() || lambda < 0.0 {
        return Err(Error::InvalidModel("numeric: solve_step non-finite input"));
    }
    for v in dx.iter_mut() {
        *v = 0.0;
    }
    if n == 0 || m == 0 {
        return Ok(StepInfo {
            step_norm: 0.0,
            solver: "empty",
            rank: 0,
        });
    }
    let mut s = LinScratch::new(m, n);
    if lambda > 0.0 {
        return damped_normal_step(j, r, lambda, true, dx, &mut s);
    }
    let name = match ls {
        LinearSolver::Dense(kind) => return solve_dense(*kind, j, r, dx, &mut s),
        LinearSolver::SparseChol(_) => "sparse-chol-cg",
        LinearSolver::SparseQr(_) => "sparse-qr-lsqr",
        LinearSolver::Iterative(_) => "iterative",
    };
    if m >= n {
        gram_diag(j, &mut s.diag);
        tspmv(j, r, &mut s.rhs);
        negate(&mut s.rhs);
        cg_normal(j, 0.0, dx, &mut s)?;
    } else {
        lsqr_step(j, r, dx, &mut s)?;
    }
    Ok(StepInfo {
        step_norm: norm2(dx),
        solver: name,
        rank: n,
    })
}

/// Буферы линейной алгебры: выделяются до горячего цикла и переиспользуются.
/// Linear algebra buffers: allocated before the hot loop and reused.
pub(crate) struct LinScratch {
    /// Плотная матрица. / Dense matrix.
    pub(crate) a: Vec<f64>,
    /// Ортогональный множитель SVD. / Orthogonal SVD factor.
    pub(crate) u: Vec<f64>,
    /// Правый множитель SVD или полное Q. / Right SVD factor or full Q.
    pub(crate) v: Vec<f64>,
    /// Сингулярные числа. / Singular values.
    pub(crate) sigma: Vec<f64>,
    /// Перестановка столбцов. / Column permutation.
    pub(crate) piv: Vec<usize>,
    /// Вектор Хаусхолдера / общий буфер. / Householder vector / general buffer.
    pub(crate) work: Vec<f64>,
    /// Правая часть. / Right-hand side.
    pub(crate) rhs: Vec<f64>,
    /// Диагональ `D`. / The diagonal `D`.
    pub(crate) diag: Vec<f64>,
    /// Вспомогательный n-вектор. / Auxiliary n-vector.
    pub(crate) p: Vec<f64>,
    /// Второй вспомогательный n-вектор (LSQR, `v`). / Second auxiliary n-vector (LSQR, `v`).
    pub(crate) q: Vec<f64>,
    /// Вспомогательный m-вектор. / Auxiliary m-vector.
    pub(crate) y: Vec<f64>,
    /// Второй m-вектор. / Second m-vector.
    pub(crate) z: Vec<f64>,
    /// Третий m-вектор (геодезика). / Third m-vector (geodesic).
    pub(crate) rm: Vec<f64>,
    /// Пробная точка `x + hδ`. / Trial point `x + hδ`.
    pub(crate) xp: Vec<f64>,
    /// Пробная точка `x − hδ`. / Trial point `x − hδ`.
    pub(crate) xm: Vec<f64>,
    /// Второй шаг геодезики. / The second geodesic step.
    pub(crate) dx2: Vec<f64>,
    /// Буферы CG. / CG buffers.
    pub(crate) cg: CgWork,
}

impl LinScratch {
    /// Создание буферов; плотные выделяются только для малых блоков.
    /// Buffer creation; dense ones are allocated only for small blocks.
    pub(crate) fn new(m: usize, n: usize) -> Self {
        let k = m.max(n);
        let dense = k <= DENSE_LIMIT;
        let cells = if dense {
            m.saturating_mul(n)
                .max(n.saturating_mul(n))
                .max(m.saturating_mul(m))
        } else {
            0
        };
        let sq = if dense { k.saturating_mul(k) } else { 0 };
        Self {
            a: vec![0.0; cells],
            u: vec![0.0; cells],
            v: vec![0.0; sq],
            sigma: vec![0.0; if dense { k } else { 0 }],
            piv: vec![0; if dense { k } else { 0 }],
            work: vec![0.0; k],
            rhs: vec![0.0; k],
            diag: vec![0.0; n],
            p: vec![0.0; n],
            q: vec![0.0; n],
            y: vec![0.0; m],
            z: vec![0.0; m],
            rm: vec![0.0; m],
            xp: vec![0.0; n],
            xm: vec![0.0; n],
            dx2: vec![0.0; n],
            cg: CgWork::new(n),
        }
    }
}

/// Буферы CG. / CG buffers.
pub(crate) struct CgWork {
    /// Остаток. / Residual.
    r: Vec<f64>,
    /// Предобусловленный остаток. / Preconditioned residual.
    z: Vec<f64>,
    /// Направление. / Direction.
    p: Vec<f64>,
    /// Произведение A·p. / The product A·p.
    ap: Vec<f64>,
}

impl CgWork {
    /// Создание буферов длины n. / Creating buffers of length n.
    pub(crate) fn new(n: usize) -> Self {
        Self {
            r: vec![0.0; n],
            z: vec![0.0; n],
            p: vec![0.0; n],
            ap: vec![0.0; n],
        }
    }
}

/// Чтение элемента плотной матрицы. / Reading a dense matrix element.
#[inline]
pub(crate) fn at(a: &[f64], i: usize, j: usize, n: usize) -> f64 {
    a.get(i.saturating_mul(n).saturating_add(j))
        .copied()
        .unwrap_or(0.0)
}

/// Запись элемента плотной матрицы. / Writing a dense matrix element.
#[inline]
pub(crate) fn set(a: &mut [f64], i: usize, j: usize, n: usize, v: f64) {
    if let Some(s) = a.get_mut(i.saturating_mul(n).saturating_add(j)) {
        *s = v;
    }
}

/// Чтение элемента вектора. / Reading a vector element.
#[inline]
pub(crate) fn v_at(a: &[f64], i: usize) -> f64 {
    a.get(i).copied().unwrap_or(0.0)
}

/// Запись элемента вектора. / Writing a vector element.
#[inline]
pub(crate) fn v_set(a: &mut [f64], i: usize, v: f64) {
    if let Some(s) = a.get_mut(i) {
        *s = v;
    }
}

/// Прибавление к элементу вектора. / Adding to a vector element.
#[inline]
pub(crate) fn v_add(a: &mut [f64], i: usize, v: f64) {
    if let Some(s) = a.get_mut(i) {
        *s += v;
    }
}

/// Смена знака вектора. / Negating a vector.
fn negate(a: &mut [f64]) {
    for v in a.iter_mut() {
        *v = -*v;
    }
}

/// LU с частичным выбором ведущего (`MATH.md` §9); rhs перезаписывается решением.
/// LU with partial pivoting (`MATH.md` §9); rhs is overwritten with the solution.
fn lu_solve(a: &mut [f64], n: usize, b: &mut [f64]) -> Result<usize> {
    let mut max_piv: f64 = 0.0;
    for k in 0..n {
        let mut best = k;
        let mut bestv = 0.0;
        for i in k..n {
            let v = at(a, i, k, n).abs();
            if v > bestv {
                bestv = v;
                best = i;
            }
        }
        if bestv <= EPS_GUARD {
            continue;
        }
        if bestv > max_piv {
            max_piv = bestv;
        }
        if best != k {
            for j in 0..n {
                let t = at(a, k, j, n);
                let u = at(a, best, j, n);
                set(a, k, j, n, u);
                set(a, best, j, n, t);
            }
            let t = v_at(b, k);
            let u = v_at(b, best);
            v_set(b, k, u);
            v_set(b, best, t);
        }
        let pivot = at(a, k, k, n);
        for i in (k.saturating_add(1))..n {
            let f = at(a, i, k, n) / pivot;
            set(a, i, k, n, f);
            for j in (k.saturating_add(1))..n {
                let cur = at(a, i, j, n);
                let akj = at(a, k, j, n);
                set(a, i, j, n, cur - f * akj);
            }
            let cur = v_at(b, i);
            v_set(b, i, cur - f * v_at(b, k));
        }
    }
    let thr = TAU_RANK * max_piv;
    let mut rank = 0usize;
    for k in 0..n {
        if at(a, k, k, n).abs() > thr.max(EPS_GUARD) {
            rank = rank.saturating_add(1);
        }
    }
    for i in (0..n).rev() {
        let mut acc = v_at(b, i);
        for j in (i.saturating_add(1))..n {
            acc -= at(a, i, j, n) * v_at(b, j);
        }
        let d = at(a, i, i, n);
        v_set(b, i, if d.abs() > EPS_GUARD { acc / d } else { 0.0 });
    }
    Ok(rank)
}

/// Холецкий для SPD (`MATH.md` §9); rhs перезаписывается решением.
/// Cholesky for SPD (`MATH.md` §9); rhs is overwritten with the solution.
fn chol_solve(a: &mut [f64], n: usize, b: &mut [f64]) -> Result<()> {
    for i in 0..n {
        for j in 0..=i {
            let mut acc = at(a, i, j, n);
            for k in 0..j {
                acc -= at(a, i, k, n) * at(a, j, k, n);
            }
            if i == j {
                if acc <= EPS_GUARD {
                    return Err(numerical("numeric: cholesky pivot is not positive"));
                }
                set(a, i, i, n, acc.sqrt());
            } else {
                let d = at(a, j, j, n).max(EPS_GUARD);
                set(a, i, j, n, acc / d);
            }
        }
    }
    for i in 0..n {
        let mut acc = v_at(b, i);
        for k in 0..i {
            acc -= at(a, i, k, n) * v_at(b, k);
        }
        v_set(b, i, acc / at(a, i, i, n).max(EPS_GUARD));
    }
    for i in (0..n).rev() {
        let mut acc = v_at(b, i);
        for k in (i.saturating_add(1))..n {
            acc -= at(a, k, i, n) * v_at(b, k);
        }
        v_set(b, i, acc / at(a, i, i, n).max(EPS_GUARD));
    }
    Ok(())
}

/// QR Хаусхолдера для МНК, опционально с выбором столбцов (RRQR).
/// Householder QR for least squares, optionally with column pivoting (RRQR).
///
/// Матрица — `s.a` (m×n, m ≥ n), правая часть — `s.rhs`; решение пишется в `out`.
/// The matrix is `s.a` (m×n, m ≥ n), the rhs is `s.rhs`; the solution is written to `out`.
fn qr_ls(s: &mut LinScratch, m: usize, n: usize, out: &mut [f64], pivot: bool) -> Result<usize> {
    for j in 0..n {
        if let Some(slot) = s.piv.get_mut(j) {
            *slot = j;
        }
    }
    for k in 0..n {
        if pivot {
            let mut best = k;
            let mut bestn = -1.0;
            for j in k..n {
                let mut acc = 0.0;
                for i in k..m {
                    let t = at(&s.a, i, j, n);
                    acc += t * t;
                }
                if acc > bestn {
                    bestn = acc;
                    best = j;
                }
            }
            if best != k {
                for i in 0..m {
                    let t = at(&s.a, i, k, n);
                    let u = at(&s.a, i, best, n);
                    set(&mut s.a, i, k, n, u);
                    set(&mut s.a, i, best, n, t);
                }
                let t = s.piv.get(k).copied().unwrap_or(k);
                let u = s.piv.get(best).copied().unwrap_or(best);
                if let Some(slot) = s.piv.get_mut(k) {
                    *slot = u;
                }
                if let Some(slot) = s.piv.get_mut(best) {
                    *slot = t;
                }
            }
        }
        let mut norm = 0.0;
        for i in k..m {
            let t = at(&s.a, i, k, n);
            norm += t * t;
        }
        let norm = norm.sqrt();
        if norm <= EPS_GUARD {
            continue;
        }
        let x0 = at(&s.a, k, k, n);
        let sign = if x0 >= 0.0 { 1.0 } else { -1.0 };
        let alpha = -sign * norm;
        for i in k..m {
            let t = at(&s.a, i, k, n);
            v_set(&mut s.work, i, if i == k { t - alpha } else { t });
        }
        let mut vv = 0.0;
        for i in k..m {
            let t = v_at(&s.work, i);
            vv += t * t;
        }
        if vv <= EPS_GUARD {
            continue;
        }
        let beta = 2.0 / vv;
        for j in k..n {
            let mut d = 0.0;
            for i in k..m {
                d += v_at(&s.work, i) * at(&s.a, i, j, n);
            }
            let f = beta * d;
            for i in k..m {
                let cur = at(&s.a, i, j, n);
                set(&mut s.a, i, j, n, cur - f * v_at(&s.work, i));
            }
        }
        let mut db = 0.0;
        for i in k..m {
            db += v_at(&s.work, i) * v_at(&s.rhs, i);
        }
        let fb = beta * db;
        for i in k..m {
            let cur = v_at(&s.rhs, i);
            v_set(&mut s.rhs, i, cur - fb * v_at(&s.work, i));
        }
    }
    let r00 = at(&s.a, 0, 0, n).abs();
    let thr = (TAU_RANK * r00).max(EPS_GUARD);
    let mut rank = 0usize;
    for k in 0..n {
        if at(&s.a, k, k, n).abs() > thr {
            rank = rank.saturating_add(1);
        } else {
            break;
        }
    }
    for i in (0..rank).rev() {
        let mut acc = v_at(&s.rhs, i);
        for j in (i.saturating_add(1))..rank {
            acc -= at(&s.a, i, j, n) * v_at(&s.rhs, j);
        }
        let d = at(&s.a, i, i, n);
        v_set(
            &mut s.rhs,
            i,
            if d.abs() > EPS_GUARD { acc / d } else { 0.0 },
        );
    }
    for j in rank..n {
        v_set(&mut s.rhs, j, 0.0);
    }
    for v in out.iter_mut() {
        *v = 0.0;
    }
    for j in 0..n {
        let p = s.piv.get(j).copied().unwrap_or(j);
        v_set(out, p, v_at(&s.rhs, j));
    }
    Ok(rank)
}

/// Односторонний Якоби: SVD малого блока (`MATH.md` §9).
/// One-sided Jacobi: SVD of a small block (`MATH.md` §9).
///
/// Вход — `s.a` (m×n, m ≥ n); выход — `s.u`, `s.sigma`, `s.v`; возвращается ранг.
/// Input is `s.a` (m×n, m ≥ n); outputs are `s.u`, `s.sigma`, `s.v`; the rank is returned.
fn svd_onesided(s: &mut LinScratch, m: usize, n: usize) -> Result<usize> {
    let cells = m.saturating_mul(n);
    for k in 0..cells {
        let v = s.a.get(k).copied().unwrap_or(0.0);
        v_set(&mut s.u, k, v);
    }
    for i in 0..n {
        for j in 0..n {
            set(&mut s.v, i, j, n, if i == j { 1.0 } else { 0.0 });
        }
    }
    let mut sweep: u32 = 0;
    while sweep < JACOBI_MAX_SWEEPS {
        let mut rotated = false;
        for p in 0..n {
            for q in (p.saturating_add(1))..n {
                let mut alpha = 0.0;
                let mut beta = 0.0;
                let mut gamma = 0.0;
                for i in 0..m {
                    let up = at(&s.u, i, p, n);
                    let uq = at(&s.u, i, q, n);
                    alpha += up * up;
                    beta += uq * uq;
                    gamma += up * uq;
                }
                let scale = (alpha * beta).sqrt();
                if scale <= EPS_GUARD || gamma.abs() <= JACOBI_ORTHO_TOL * scale {
                    continue;
                }
                let zeta = (beta - alpha) / (2.0 * gamma);
                let sign = if zeta >= 0.0 { 1.0 } else { -1.0 };
                let t = sign / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let sn = c * t;
                for i in 0..m {
                    let up = at(&s.u, i, p, n);
                    let uq = at(&s.u, i, q, n);
                    set(&mut s.u, i, p, n, c * up - sn * uq);
                    set(&mut s.u, i, q, n, sn * up + c * uq);
                }
                for i in 0..n {
                    let vp = at(&s.v, i, p, n);
                    let vq = at(&s.v, i, q, n);
                    set(&mut s.v, i, p, n, c * vp - sn * vq);
                    set(&mut s.v, i, q, n, sn * vp + c * vq);
                }
                rotated = true;
            }
        }
        sweep = sweep.saturating_add(1);
        if !rotated {
            break;
        }
    }
    let mut smax: f64 = 0.0;
    for j in 0..n {
        let mut acc = 0.0;
        for i in 0..m {
            let t = at(&s.u, i, j, n);
            acc += t * t;
        }
        let sg = acc.sqrt();
        v_set(&mut s.sigma, j, sg);
        if sg > smax {
            smax = sg;
        }
        if sg > EPS_GUARD {
            for i in 0..m {
                let cur = at(&s.u, i, j, n);
                set(&mut s.u, i, j, n, cur / sg);
            }
        }
    }
    let thr = (TAU_RANK * smax).max(EPS_GUARD);
    let mut rank = 0usize;
    for j in 0..n {
        if v_at(&s.sigma, j) > thr {
            rank = rank.saturating_add(1);
        }
    }
    Ok(rank)
}

/// Шаг через SVD-псевдообратную (`MATH.md` §9: `A⁺ = V Σ⁺ Uᵀ`).
/// Step via the SVD pseudo-inverse (`MATH.md` §9: `A⁺ = V Σ⁺ Uᵀ`).
fn svd_step(j: &Csr, r: &[f64], dx: &mut [f64], s: &mut LinScratch) -> Result<StepInfo> {
    let m = r.len();
    let n = dx.len();
    if m >= n {
        dense_from_csr(j, n, &mut s.a);
        let rank = svd_onesided(s, m, n)?;
        for j2 in 0..n {
            let sg = v_at(&s.sigma, j2);
            if sg <= EPS_GUARD {
                v_set(&mut s.work, j2, 0.0);
                continue;
            }
            let mut d = 0.0;
            for i in 0..m {
                d += at(&s.u, i, j2, n) * (-v_at(r, i));
            }
            v_set(&mut s.work, j2, d / sg);
        }
        for j2 in 0..n {
            let t = v_at(&s.work, j2);
            if t == 0.0 {
                continue;
            }
            for i in 0..n {
                v_add(dx, i, t * at(&s.v, i, j2, n));
            }
        }
        Ok(StepInfo {
            step_norm: norm2(dx),
            solver: "dense-svd",
            rank,
        })
    } else {
        for i in 0..m {
            for k in 0..n {
                let v = j_value(j, i, k);
                set(&mut s.a, k, i, m, v);
            }
        }
        let rank = svd_onesided(s, n, m)?;
        for j2 in 0..m {
            let sg = v_at(&s.sigma, j2);
            if sg <= EPS_GUARD {
                v_set(&mut s.work, j2, 0.0);
                continue;
            }
            let mut d = 0.0;
            for i in 0..m {
                d += at(&s.v, i, j2, m) * (-v_at(r, i));
            }
            v_set(&mut s.work, j2, d / sg);
        }
        for j2 in 0..m {
            let t = v_at(&s.work, j2);
            if t == 0.0 {
                continue;
            }
            for i in 0..n {
                v_add(dx, i, t * at(&s.u, i, j2, m));
            }
        }
        Ok(StepInfo {
            step_norm: norm2(dx),
            solver: "dense-svd",
            rank,
        })
    }
}

/// Значение элемента CSR. / Value of a CSR element.
fn j_value(j: &Csr, row: usize, col: usize) -> f64 {
    let (a, b) = row_range(j, row);
    for k in a..b {
        if j.col_idx.get(k).copied().unwrap_or(u32::MAX) as usize == col {
            return j.vals.get(k).copied().unwrap_or(0.0);
        }
    }
    0.0
}

/// Скалярное произведение строк CSR. / Dot product of two CSR rows.
fn row_dot(j: &Csr, a: usize, b: usize) -> f64 {
    let (sa, ea) = row_range(j, a);
    let (sb, eb) = row_range(j, b);
    let mut i = sa;
    let mut k = sb;
    let mut acc = 0.0;
    while i < ea && k < eb {
        let ci = j.col_idx.get(i).copied().unwrap_or(u32::MAX);
        let ck = j.col_idx.get(k).copied().unwrap_or(u32::MAX);
        if ci == ck {
            acc += j.vals.get(i).copied().unwrap_or(0.0) * j.vals.get(k).copied().unwrap_or(0.0);
            i = i.saturating_add(1);
            k = k.saturating_add(1);
        } else if ci < ck {
            i = i.saturating_add(1);
        } else {
            k = k.saturating_add(1);
        }
    }
    acc
}

/// Двойственный шаг для недоопределённых: `(J Jᵀ)μ = −F`, `δ = Jᵀμ`.
/// Dual step for underdetermined systems: `(J Jᵀ)μ = −F`, `δ = Jᵀμ`.
fn dual_step(j: &Csr, r: &[f64], dx: &mut [f64], s: &mut LinScratch) -> Result<StepInfo> {
    let m = r.len();
    for a in 0..m {
        for b in 0..m {
            let v = row_dot(j, a, b);
            set(&mut s.a, a, b, m, v);
        }
    }
    for i in 0..m {
        v_set(&mut s.rhs, i, -v_at(r, i));
    }
    let mut mu = vec![0.0; m];
    let rank = qr_ls(s, m, m, &mut mu, true)?;
    tspmv(j, &mu, dx);
    Ok(StepInfo {
        step_norm: norm2(dx),
        solver: "dense-dual",
        rank,
    })
}

/// Плотный шаг при `λ = 0` согласно виду разложения.
/// Dense step at `λ = 0` according to the decomposition kind.
pub(crate) fn solve_dense(
    kind: DenseKind,
    j: &Csr,
    r: &[f64],
    dx: &mut [f64],
    s: &mut LinScratch,
) -> Result<StepInfo> {
    let m = r.len();
    let n = dx.len();
    if n > DENSE_LIMIT || m > DENSE_LIMIT {
        lsqr_step(j, r, dx, s)?;
        return Ok(StepInfo {
            step_norm: norm2(dx),
            solver: "lsqr",
            rank: n.min(m),
        });
    }
    match kind {
        DenseKind::Lu if m == n => {
            dense_from_csr(j, n, &mut s.a);
            for i in 0..n {
                v_set(&mut s.rhs, i, -v_at(r, i));
            }
            let rank = lu_solve(&mut s.a, n, &mut s.rhs)?;
            for (i, v) in dx.iter_mut().enumerate() {
                *v = v_at(&s.rhs, i);
            }
            Ok(StepInfo {
                step_norm: norm2(dx),
                solver: "dense-lu",
                rank,
            })
        }
        DenseKind::Svd => svd_step(j, r, dx, s),
        DenseKind::Qr | DenseKind::Rrqr | DenseKind::Lu if m >= n => {
            dense_from_csr(j, n, &mut s.a);
            for i in 0..m {
                v_set(&mut s.rhs, i, -v_at(r, i));
            }
            let rank = qr_ls(s, m, n, dx, kind != DenseKind::Qr)?;
            Ok(StepInfo {
                step_norm: norm2(dx),
                solver: if kind == DenseKind::Qr {
                    "dense-qr"
                } else {
                    "dense-rrqr"
                },
                rank,
            })
        }
        _ => dual_step(j, r, dx, s),
    }
}

/// Демпфированные нормальные уравнения `(JᵀJ + λD)δ = −JᵀF`.
/// Damped normal equations `(JᵀJ + λD)δ = −JᵀF`.
///
/// # Математика / Math
/// `MATH.md` §12.3, §10: `D = diag(JᵀJ)`; Холецкий для малых, CG с Якоби для больших.
/// `MATH.md` §12.3, §10: `D = diag(JᵀJ)`; Cholesky for small, Jacobi-preconditioned CG for large.
pub(crate) fn damped_normal_step(
    j: &Csr,
    r: &[f64],
    lambda: f64,
    marquardt: bool,
    dx: &mut [f64],
    s: &mut LinScratch,
) -> Result<StepInfo> {
    let n = dx.len();
    tspmv(j, r, &mut s.rhs);
    negate(&mut s.rhs);
    if marquardt {
        gram_diag(j, &mut s.diag);
        // Слабый столбец (диагональ меньше единичного веса) демпфируется
        // единичным весом, как точный ноль: иначе `λ·D` у почти-нулевого
        // столбца даёт взрывной шаг по почти плоскому направлению.
        // A weak column (diagonal below the unit weight) is damped with the
        // unit weight, as an exact zero: otherwise `λ·D` on a near-zero column
        // yields an exploding step along a nearly flat direction.
        for v in s.diag.iter_mut() {
            if !v.is_finite() || *v < DAMPING_FLOOR {
                *v = DAMPING_FLOOR;
            }
        }
    } else {
        for v in s.diag.iter_mut() {
            *v = DAMPING_FLOOR;
        }
    }
    if n <= DENSE_LIMIT {
        gram_dense(j, n, &mut s.a);
        for i in 0..n {
            let cur = at(&s.a, i, i, n);
            set(&mut s.a, i, i, n, cur + lambda * v_at(&s.diag, i));
        }
        chol_solve(&mut s.a, n, &mut s.rhs)?;
        for (i, v) in dx.iter_mut().enumerate() {
            *v = v_at(&s.rhs, i);
        }
        Ok(StepInfo {
            step_norm: norm2(dx),
            solver: "damped-normal-chol",
            rank: n,
        })
    } else {
        cg_normal(j, lambda, dx, s)?;
        Ok(StepInfo {
            step_norm: norm2(dx),
            solver: "damped-normal-cg",
            rank: n,
        })
    }
}

/// Общий CG с предобусловливанием Якоби (`MATH.md` §10).
/// Generic CG with Jacobi preconditioning (`MATH.md` §10).
pub(crate) fn cg_solver(
    apply: &mut dyn FnMut(&[f64], &mut [f64]),
    b: &[f64],
    diag: &[f64],
    x: &mut [f64],
    w: &mut CgWork,
) -> Result<usize> {
    let n = x.len();
    for v in x.iter_mut() {
        *v = 0.0;
    }
    for i in 0..n {
        v_set(&mut w.r, i, v_at(b, i));
        let d = v_at(diag, i);
        let d = if d.abs() > EPS_GUARD {
            d
        } else {
            DAMPING_FLOOR
        };
        v_set(&mut w.z, i, v_at(&w.r, i) / d);
        v_set(&mut w.p, i, v_at(&w.z, i));
    }
    let bn = norm2(b);
    let mut rz = dot(&w.r, &w.z);
    let mut it: u32 = 0;
    while it < CG_MAX_ITERS {
        if norm2(&w.r) <= CG_TOL * bn.max(EPS_GUARD) {
            break;
        }
        apply(&w.p, &mut w.ap);
        let pap = dot(&w.p, &w.ap);
        if !pap.is_finite() || pap.abs() <= EPS_GUARD {
            break;
        }
        let alpha = rz / pap;
        for i in 0..n {
            v_add(x, i, alpha * v_at(&w.p, i));
            let cur = v_at(&w.r, i);
            v_set(&mut w.r, i, cur - alpha * v_at(&w.ap, i));
            let d = v_at(diag, i);
            let d = if d.abs() > EPS_GUARD {
                d
            } else {
                DAMPING_FLOOR
            };
            v_set(&mut w.z, i, v_at(&w.r, i) / d);
        }
        let rz_new = dot(&w.r, &w.z);
        if !rz_new.is_finite() || rz.abs() <= EPS_GUARD {
            break;
        }
        let beta = rz_new / rz;
        for i in 0..n {
            let z = v_at(&w.z, i);
            let p = v_at(&w.p, i);
            v_set(&mut w.p, i, z + beta * p);
        }
        rz = rz_new;
        it = it.saturating_add(1);
    }
    Ok(it as usize)
}

/// CG по нормальным уравнениям `JᵀJ + λD`. / CG on the normal equations `JᵀJ + λD`.
fn cg_normal(j: &Csr, lambda: f64, dx: &mut [f64], s: &mut LinScratch) -> Result<usize> {
    let LinScratch {
        y, diag, cg, rhs, ..
    } = s;
    let mut apply = |v: &[f64], out: &mut [f64]| {
        spmv(j, v, y);
        tspmv(j, y, out);
        for (i, o) in out.iter_mut().enumerate() {
            *o += lambda * v_at(diag, i) * v_at(v, i);
        }
    };
    cg_solver(&mut apply, rhs, diag, dx, cg)
}

/// LSQR для МНК (`MATH.md` §10, бидиагонализация Голуба–Кана).
/// LSQR for least squares (`MATH.md` §10, Golub–Kahan bidiagonalization).
pub(crate) fn lsqr_step(j: &Csr, r: &[f64], dx: &mut [f64], s: &mut LinScratch) -> Result<usize> {
    let m = r.len();
    let n = dx.len();
    for i in 0..m {
        v_set(&mut s.y, i, -v_at(r, i));
    }
    let mut beta = norm2(&s.y);
    if beta <= EPS_GUARD {
        return Ok(0);
    }
    for i in 0..m {
        let cur = v_at(&s.y, i);
        v_set(&mut s.y, i, cur / beta);
    }
    tspmv(j, &s.y, &mut s.p);
    let mut alpha = norm2(&s.p);
    if alpha <= EPS_GUARD {
        return Ok(0);
    }
    for i in 0..n {
        let cur = v_at(&s.p, i);
        v_set(&mut s.p, i, cur / alpha);
        v_set(&mut s.q, i, cur / alpha);
    }
    let mut rho_bar = alpha;
    let mut phi_bar = beta;
    let beta1 = beta;
    let mut it: u32 = 0;
    while it < LSQR_MAX_ITERS {
        spmv(j, &s.p, &mut s.z);
        for i in 0..m {
            let cur = v_at(&s.z, i);
            v_set(&mut s.z, i, cur - alpha * v_at(&s.y, i));
        }
        beta = norm2(&s.z);
        if beta > EPS_GUARD {
            for i in 0..m {
                let cur = v_at(&s.z, i);
                v_set(&mut s.y, i, cur / beta);
            }
        }
        tspmv(j, &s.y, &mut s.work);
        for i in 0..n {
            let cur = v_at(&s.work, i);
            v_set(&mut s.work, i, cur - beta * v_at(&s.p, i));
        }
        alpha = norm2(&s.work);
        if alpha > EPS_GUARD {
            for i in 0..n {
                let cur = v_at(&s.work, i);
                v_set(&mut s.p, i, cur / alpha);
            }
        }
        let rho = (rho_bar * rho_bar + beta * beta).sqrt();
        if rho <= EPS_GUARD {
            break;
        }
        let c = rho_bar / rho;
        let sn = beta / rho;
        let theta = sn * alpha;
        rho_bar = -c * alpha;
        let phi = c * phi_bar;
        phi_bar *= sn;
        for i in 0..n {
            v_add(dx, i, (phi / rho) * v_at(&s.q, i));
            let cur = v_at(&s.q, i);
            let pv = v_at(&s.p, i);
            v_set(&mut s.q, i, pv - (theta / rho) * cur);
        }
        it = it.saturating_add(1);
        if phi_bar.abs() <= CG_TOL * beta1.max(EPS_GUARD) || alpha <= EPS_GUARD {
            break;
        }
    }
    Ok(it as usize)
}

/// Полное Q QR через Хаусхолдера; возвращает ранг, Q пишется в `s.v`.
/// Full-Q Householder QR; returns the rank, Q is written into `s.v`.
fn full_q_qr(s: &mut LinScratch, rows: usize, cols: usize) -> Result<usize> {
    for i in 0..rows {
        for j in 0..rows {
            set(&mut s.v, i, j, rows, if i == j { 1.0 } else { 0.0 });
        }
    }
    for k in 0..cols.min(rows) {
        let mut norm = 0.0;
        for i in k..rows {
            let t = at(&s.a, i, k, cols);
            norm += t * t;
        }
        let norm = norm.sqrt();
        if norm <= EPS_GUARD {
            continue;
        }
        let x0 = at(&s.a, k, k, cols);
        let sign = if x0 >= 0.0 { 1.0 } else { -1.0 };
        let alpha = -sign * norm;
        for i in k..rows {
            let t = at(&s.a, i, k, cols);
            v_set(&mut s.work, i, if i == k { t - alpha } else { t });
        }
        let mut vv = 0.0;
        for i in k..rows {
            let t = v_at(&s.work, i);
            vv += t * t;
        }
        if vv <= EPS_GUARD {
            continue;
        }
        let beta = 2.0 / vv;
        for j in k..cols {
            let mut d = 0.0;
            for i in k..rows {
                d += v_at(&s.work, i) * at(&s.a, i, j, cols);
            }
            let f = beta * d;
            for i in k..rows {
                let cur = at(&s.a, i, j, cols);
                set(&mut s.a, i, j, cols, cur - f * v_at(&s.work, i));
            }
        }
        for i in 0..rows {
            let mut d = 0.0;
            for j in k..rows {
                d += at(&s.v, i, j, rows) * v_at(&s.work, j);
            }
            let f = beta * d;
            for j in k..rows {
                let cur = at(&s.v, i, j, rows);
                set(&mut s.v, i, j, rows, cur - f * v_at(&s.work, j));
            }
        }
    }
    let r00 = at(&s.a, 0, 0, cols).abs();
    let thr = (TAU_RANK * r00).max(EPS_GUARD);
    let mut rank = 0usize;
    for k in 0..cols.min(rows) {
        if at(&s.a, k, k, cols).abs() > thr {
            rank = rank.saturating_add(1);
        } else {
            break;
        }
    }
    Ok(rank)
}

/// Нуль-пространство якобиана: столбцы Q после ранга (`MATH.md` §9, `N = V[:, rank:]`).
/// Jacobian null space: the Q columns after the rank (`MATH.md` §9, `N = V[:, rank:]`).
///
/// Выделяет память; вызывается вне горячего цикла (лексикографика, гомотопия).
/// Allocates memory; called outside the hot loop (lexicographic ordering, homotopy).
pub(crate) fn null_space_basis(j: &Csr, n: usize, basis: &mut Vec<f64>) -> Result<usize> {
    let m = j.rows();
    basis.clear();
    if n == 0 {
        return Ok(0);
    }
    if n > DENSE_LIMIT || m > DENSE_LIMIT {
        return Err(numerical(
            "numeric: null space requires a small dense block",
        ));
    }
    let mut s = LinScratch::new(m, n);
    for i in 0..m {
        for k in 0..n {
            let v = j_value(j, i, k);
            set(&mut s.a, k, i, m, v);
        }
    }
    let rank = full_q_qr(&mut s, n, m)?;
    let k = n.saturating_sub(rank);
    for i in 0..n {
        for c in 0..k {
            basis.push(at(&s.v, i, rank.saturating_add(c), n));
        }
    }
    Ok(k)
}

/// Один вектор ортогонального дополнения к строкам (касательная гомотопии).
/// One vector of the orthogonal complement of the rows (the homotopy tangent).
///
/// `s.a` содержит `B` (rows×cols, rows > cols); результат — последний столбец Q.
/// `s.a` holds `B` (rows×cols, rows > cols); the result is the last Q column.
pub(crate) fn orth_complement_last(
    s: &mut LinScratch,
    rows: usize,
    cols: usize,
    out: &mut [f64],
) -> Result<()> {
    if rows == 0 || out.len() != rows {
        return Err(Error::InvalidModel(
            "numeric: complement dimension mismatch",
        ));
    }
    let _rank = full_q_qr(s, rows, cols)?;
    for (i, v) in out.iter_mut().enumerate() {
        *v = at(&s.v, i, rows.saturating_sub(1), rows);
    }
    let nn = norm2(out);
    if nn > EPS_GUARD {
        for v in out.iter_mut() {
            *v /= nn;
        }
    }
    Ok(())
}

/// Проверка сходимости итераций не используется здесь; сумма с компенсацией.
/// Compensated summation helper re-exported for dense accumulation.
#[cfg(test)]
pub(crate) fn sum(values: &[f64]) -> f64 {
    crate::problem::compensated_sum(values.iter().copied())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::Fixture;

    use crate::workspace::{assemble, Workspace};

    fn make_csr(rows: &[Vec<(usize, f64)>]) -> Csr {
        let mut j = Csr::default();
        j.row_ptr.push(0);
        for row in rows {
            for &(c, v) in row {
                j.col_idx.push(c as u32);
                j.vals.push(v);
            }
            j.row_ptr.push(j.vals.len() as u32);
        }
        j
    }

    fn diag_j() -> Csr {
        make_csr(&[vec![(0, 2.0)], vec![(1, 3.0)]])
    }

    fn assembled(f: &Fixture) -> (Workspace, Vec<usize>) {
        let mut ws = f.ws();
        let mut order = Vec::new();
        assemble(f, &f.start(1.0), &mut ws, &mut order).unwrap();
        (ws, order)
    }

    #[test]
    fn small_square_well_conditioned_selects_lu() {
        let mut cache = SymbolicCache::default();
        let p = Pattern::default();
        let ls = choose_linear_solver(&p, 4, 4, 10.0, &mut cache).unwrap();
        assert!(matches!(ls, LinearSolver::Dense(DenseKind::Lu)));
    }

    #[test]
    fn ill_conditioned_selects_svd() {
        let mut cache = SymbolicCache::default();
        let p = Pattern::default();
        let ls = choose_linear_solver(&p, 4, 4, 1.0e14, &mut cache).unwrap();
        assert!(matches!(ls, LinearSolver::Dense(DenseKind::Svd)));
        let ls2 = choose_linear_solver(&p, 4, 4, f64::NAN, &mut cache).unwrap();
        assert!(matches!(ls2, LinearSolver::Dense(DenseKind::Svd)));
    }

    #[test]
    fn empty_block_is_rejected() {
        let mut cache = SymbolicCache::default();
        let p = Pattern::default();
        assert!(choose_linear_solver(&p, 0, 0, 1.0, &mut cache).is_err());
    }

    #[test]
    fn symbolic_cache_reuses_analysis() {
        let mut cache = SymbolicCache::default();
        let p = Pattern::default();
        let n = DENSE_LIMIT + 1;
        let _a = choose_linear_solver(&p, n, n, 10.0, &mut cache).unwrap();
        let _b = choose_linear_solver(&p, n, n, 10.0, &mut cache).unwrap();
        assert_eq!(cache.misses, 1);
        assert_eq!(cache.hits, 1);
    }

    #[test]
    fn lu_step_solves_diagonal_system() {
        let j = diag_j();
        let r = [-4.0, -9.0];
        let mut dx = [0.0; 2];
        let info = solve_step(&LinearSolver::Dense(DenseKind::Lu), &j, &r, 0.0, &mut dx).unwrap();
        assert!((dx[0] - 2.0).abs() <= 1.0e-12);
        assert!((dx[1] - 3.0).abs() <= 1.0e-12);
        assert_eq!(info.rank, 2);
        assert_eq!(info.solver, "dense-lu");
    }

    #[test]
    fn damped_step_is_shorter_than_undamped() {
        let j = diag_j();
        let r = [-4.0, -9.0];
        let mut a = [0.0; 2];
        let mut b = [0.0; 2];
        solve_step(&LinearSolver::Dense(DenseKind::Lu), &j, &r, 0.0, &mut a).unwrap();
        solve_step(&LinearSolver::Dense(DenseKind::Lu), &j, &r, 1.0, &mut b).unwrap();
        assert!(norm2(&b) < norm2(&a));
    }

    #[test]
    fn weak_column_step_stays_bounded_under_marquardt_scaling() {
        // Слабый столбец (единичный вес, не ноль) не даёт взрывного шага.
        // A weak (unit weight, not zero) column yields no exploding step.
        let j = make_csr(&[vec![(0, 1.0)], vec![(1, 1.0e-6)]]);
        let r = [2.0, 3.0e-6];
        let mut dx = [0.0; 2];
        let mut s = LinScratch::new(2, 2);
        damped_normal_step(&j, &r, 1.0e-3, true, &mut dx, &mut s).unwrap();
        assert!(all_finite(&dx));
        assert!(dx[1].abs() <= 1.0, "weak column step exploded: {dx:?}");
    }

    #[test]
    fn nearly_singular_system_stays_finite_with_svd() {
        let j = make_csr(&[vec![(0, 1.0), (1, 1.0)], vec![(0, 1.0), (1, 1.0 + 1.0e-14)]]);
        let r = [-2.0, -2.0];
        let mut dx = [0.0; 2];
        let info = solve_step(&LinearSolver::Dense(DenseKind::Svd), &j, &r, 0.0, &mut dx).unwrap();
        assert!(all_finite(&dx));
        assert!(info.rank <= 2);
    }

    #[test]
    fn overdetermined_least_squares_matches_mean() {
        let j = make_csr(&[vec![(0, 1.0)], vec![(0, 1.0)], vec![(0, 1.0)]]);
        let r = [-1.0, -2.0, -3.0];
        let mut dx = [0.0];
        solve_step(&LinearSolver::Dense(DenseKind::Rrqr), &j, &r, 0.0, &mut dx).unwrap();
        assert!((dx[0] - 2.0).abs() <= 1.0e-9);
    }

    #[test]
    fn underdetermined_step_moves_only_needed_coordinate() {
        let j = make_csr(&[vec![(0, 1.0)]]);
        let r = [-5.0];
        let mut dx = [0.0; 3];
        solve_step(&LinearSolver::Dense(DenseKind::Svd), &j, &r, 0.0, &mut dx).unwrap();
        assert!((dx[0] - 5.0).abs() <= 1.0e-9);
        assert!(dx[1].abs() <= 1.0e-9);
        assert!(dx[2].abs() <= 1.0e-9);
    }

    #[test]
    fn dimension_mismatch_is_rejected() {
        // `Csr` не хранит число столбцов: несоответствие видно по индексу столбца ≥ n.
        // `Csr` does not store the column count: a mismatch shows as a column index ≥ n.
        let j = diag_j();
        let r = [-4.0, -9.0];
        let mut dx = [0.0; 1];
        assert!(solve_step(&LinearSolver::Dense(DenseKind::Lu), &j, &r, 0.0, &mut dx).is_err());
    }

    #[test]
    fn solve_is_bitwise_deterministic() {
        let f = Fixture::square();
        let (ws, _) = assembled(&f);
        let r = [-4.0, -9.0];
        let mut a = [0.0; 2];
        let mut b = [0.0; 2];
        solve_step(
            &LinearSolver::Dense(DenseKind::Rrqr),
            &ws.csr,
            &r,
            0.0,
            &mut a,
        )
        .unwrap();
        solve_step(
            &LinearSolver::Dense(DenseKind::Rrqr),
            &ws.csr,
            &r,
            0.0,
            &mut b,
        )
        .unwrap();
        assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
    }

    #[test]
    fn null_space_is_orthogonal_to_jacobian() {
        let j = make_csr(&[vec![(0, 1.0)]]);
        let mut basis = Vec::new();
        let k = null_space_basis(&j, 3, &mut basis).unwrap();
        assert_eq!(k, 2);
        for c in 0..k {
            let v0 = basis.get(c).copied().unwrap_or(0.0);
            assert!(v0.abs() <= 1.0e-9);
            let mut nn = 0.0;
            for i in 0..3 {
                let t = basis.get(i * k + c).copied().unwrap_or(0.0);
                nn += t * t;
            }
            assert!((nn.sqrt() - 1.0).abs() <= 1.0e-9);
        }
    }

    #[test]
    fn compensated_sum_helper_is_accurate() {
        assert!((sum(&[1.0e16, 1.0, -1.0e16]) - 1.0).abs() <= 1.0e-9);
    }
}
