// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-numeric (уровень 5)
// Файл   : src/workspace.rs
// Назначение: переиспользуемые буферы итераций и сборка COO → CSR без аллокаций в цикле.
// Purpose   : reusable iteration buffers and COO → CSR assembly without allocations in the loop.
//
// Математика: MATH.md §10 (COO → CSR: сортировка по (row, col), суммирование дубликатов;
//             SpMV; JᵀF; diag(JᵀJ))
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Контракт ogcs-sparse: Coo { rows, cols: Vec<u32>, vals: Vec<f64> } без размеров;
//   Csr { row_ptr, col_idx: Vec<u32>, vals: Vec<f64> }, число строк — row_ptr.len() − 1,
//   число столбцов восстанавливается методом cols(). Размеры блоков m, n известны
//   решателю и передаются явно. Вся внешняя работа с Csr/Coo локализована здесь.
// ogcs-sparse contract: Coo { rows, cols: Vec<u32>, vals: Vec<f64> } carries no sizes;
//   Csr { row_ptr, col_idx: Vec<u32>, vals: Vec<f64> }, rows = row_ptr.len() − 1, columns
//   are recovered by cols(). Block sizes m, n are known to the solver and passed explicitly.
//   All foreign access to Csr/Coo is localised here.

use ogcs_core::{Error, Result};
use ogcs_sparse::{Coo, Csr};

use crate::problem::{all_finite, compensated_sum, numerical, Problem};

/// Буферы итераций решателя: ноль аллокаций в горячем цикле.
/// Solver iteration buffers: zero allocations in the hot loop.
///
/// # Математика / Math
/// `MATH.md` §10: сборка CSR и произведения с якобианом.
/// `MATH.md` §10: CSR assembly and products with the Jacobian.
///
/// # Единицы / Units
/// Внутренние безразмерные величины. / Internal dimensionless quantities.
///
/// # Ошибки / Errors
/// Тип не возвращает ошибок; проверки выполняют решатели.
/// The type returns no errors; the solvers perform the checks.
#[derive(Clone, Debug)]
pub struct Workspace {
    /// Текущая точка. / The current point.
    pub x: Vec<f64>,
    /// Невязки в текущей точке. / Residuals at the current point.
    pub r: Vec<f64>,
    /// Шаг δ. / The step δ.
    pub dx: Vec<f64>,
    /// Градиент мерита `g = JᵀF`. / The merit gradient `g = JᵀF`.
    pub g: Vec<f64>,
    /// Пробная точка при поиске шага. / The trial point used by the line search.
    pub trial: Vec<f64>,
    /// Буфер якобиана в COO. / The Jacobian buffer in COO.
    pub coo: Coo,
    /// Буфер якобиана в CSR. / The Jacobian buffer in CSR.
    pub csr: Csr,
}

impl Workspace {
    /// Создание буферов с запасом ёмкости; вызывается до итераций.
    /// Buffer creation with reserved capacity; called before the iterations.
    ///
    /// # Математика / Math
    /// `MATH.md` §19: память пропорциональна размеру блока, не всей системы.
    /// `MATH.md` §19: memory is proportional to the block size, not the whole system.
    ///
    /// # Единицы / Units
    /// `n` — переменные, `m` — невязки, `nnz` — ненулевые элементы.
    /// `n` — variables, `m` — residuals, `nnz` — nonzeros.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет: ёмкости — подсказки, векторы растут при необходимости.
    /// No errors: capacities are hints, the vectors grow when needed.
    pub fn with_capacity(n: usize, m: usize, nnz: usize) -> Self {
        let mut coo = Coo::default();
        coo.rows.reserve(nnz);
        coo.cols.reserve(nnz);
        coo.vals.reserve(nnz);
        let mut csr = Csr::default();
        csr.row_ptr.resize(m.saturating_add(1), 0);
        csr.col_idx.reserve(nnz);
        csr.vals.reserve(nnz);
        Self {
            x: vec![0.0; n],
            r: vec![0.0; m],
            dx: vec![0.0; n],
            g: vec![0.0; n],
            trial: vec![0.0; n],
            coo,
            csr,
        }
    }

    /// Очистка буферов с сохранением ёмкости.
    /// Clearing the buffers while keeping the capacity.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn reset(&mut self) {
        for v in self.x.iter_mut() {
            *v = 0.0;
        }
        for v in self.r.iter_mut() {
            *v = 0.0;
        }
        for v in self.dx.iter_mut() {
            *v = 0.0;
        }
        for v in self.g.iter_mut() {
            *v = 0.0;
        }
        for v in self.trial.iter_mut() {
            *v = 0.0;
        }
        self.coo.clear();
        self.csr.col_idx.clear();
        self.csr.vals.clear();
        for v in self.csr.row_ptr.iter_mut() {
            *v = 0;
        }
    }
}

impl Default for Workspace {
    /// Пустое рабочее пространство: буферы растут по мере надобности.
    /// An empty workspace: buffers grow on demand.
    fn default() -> Self {
        Self {
            x: Vec::new(),
            r: Vec::new(),
            dx: Vec::new(),
            g: Vec::new(),
            trial: Vec::new(),
            coo: Coo::default(),
            csr: Csr::default(),
        }
    }
}

/// Проверка структурной корректности CSR. / Structural validity check of a CSR matrix.
///
/// `n_cols` — число столбцов блока; в `Csr` оно не хранится.
/// `n_cols` is the block column count; `Csr` does not store it.
pub(crate) fn validate_csr(j: &Csr, n_cols: usize) -> Result<()> {
    if j.row_ptr.is_empty() {
        return Err(Error::InvalidModel("numeric: csr row_ptr is empty"));
    }
    if j.col_idx.len() != j.vals.len() {
        return Err(Error::InvalidModel("numeric: csr value length mismatch"));
    }
    let mut prev = 0u32;
    for (i, &p) in j.row_ptr.iter().enumerate() {
        if p < prev || p as usize > j.vals.len() {
            return Err(Error::InvalidModel("numeric: csr row_ptr is not monotone"));
        }
        if i == 0 && p != 0 {
            return Err(Error::InvalidModel(
                "numeric: csr row_ptr must start at zero",
            ));
        }
        prev = p;
    }
    if j.col_idx.iter().any(|&c| c as usize >= n_cols) {
        return Err(Error::InvalidModel(
            "numeric: csr column index out of range",
        ));
    }
    if !all_finite(&j.vals) {
        return Err(numerical("numeric: non-finite jacobian values"));
    }
    Ok(())
}

/// Сборка якобиана: COO очищается, заполняется задачей и переводится в CSR.
/// Jacobian assembly: the COO is cleared, filled by the problem and converted to CSR.
///
/// Сортировка стабильная по полному ключу (row, col); дубликаты суммируются в порядке
/// появления — результат детерминирован.
/// The sort is stable on the full key (row, col); duplicates are summed in arrival order —
/// the result is deterministic.
pub(crate) fn assemble(
    p: &dyn Problem,
    x: &[f64],
    ws: &mut Workspace,
    order: &mut Vec<usize>,
) -> Result<()> {
    let n = p.n_vars();
    let m = p.n_residuals();
    ws.coo.clear();
    p.jacobian(x, &mut ws.coo)?;
    let nnz = ws.coo.vals.len();
    if ws.coo.rows.len() != nnz || ws.coo.cols.len() != nnz {
        return Err(Error::InvalidModel("numeric: coo array length mismatch"));
    }
    order.clear();
    order.extend(0..nnz);
    let rows = &ws.coo.rows;
    let cols = &ws.coo.cols;
    order.sort_by(|&a, &b| {
        let ra = rows.get(a).copied().unwrap_or(u32::MAX);
        let rb = rows.get(b).copied().unwrap_or(u32::MAX);
        let ca = cols.get(a).copied().unwrap_or(u32::MAX);
        let cb = cols.get(b).copied().unwrap_or(u32::MAX);
        (ra, ca).cmp(&(rb, cb))
    });

    ws.csr.row_ptr.clear();
    ws.csr.row_ptr.resize(m.saturating_add(1), 0);
    ws.csr.col_idx.clear();
    ws.csr.vals.clear();

    let vals = &ws.coo.vals;
    let mut k = 0usize;
    while k < nnz {
        let idx = order.get(k).copied().unwrap_or(0);
        let row = rows.get(idx).copied().unwrap_or(u32::MAX) as usize;
        let col = cols.get(idx).copied().unwrap_or(u32::MAX);
        if row >= m || col as usize >= n {
            return Err(Error::InvalidModel("numeric: coo index out of range"));
        }
        let mut acc = vals.get(idx).copied().unwrap_or(0.0);
        let mut t = k.saturating_add(1);
        while t < nnz {
            let j2 = order.get(t).copied().unwrap_or(0);
            let r2 = rows.get(j2).copied().unwrap_or(u32::MAX) as usize;
            let c2 = cols.get(j2).copied().unwrap_or(u32::MAX);
            if r2 != row || c2 != col {
                break;
            }
            acc += vals.get(j2).copied().unwrap_or(0.0);
            t = t.saturating_add(1);
        }
        ws.csr.col_idx.push(col);
        ws.csr.vals.push(acc);
        if let Some(slot) = ws.csr.row_ptr.get_mut(row.saturating_add(1)) {
            *slot = slot.saturating_add(1);
        }
        k = t;
    }
    for i in 1..ws.csr.row_ptr.len() {
        let prev = ws
            .csr
            .row_ptr
            .get(i.saturating_sub(1))
            .copied()
            .unwrap_or(0);
        if let Some(slot) = ws.csr.row_ptr.get_mut(i) {
            *slot = slot.saturating_add(prev);
        }
    }
    validate_csr(&ws.csr, n)
}

/// Границы строки CSR. / CSR row bounds.
pub(crate) fn row_range(j: &Csr, i: usize) -> (usize, usize) {
    let a = j.row_ptr.get(i).copied().unwrap_or(0) as usize;
    let b = j
        .row_ptr
        .get(i.saturating_add(1))
        .copied()
        .unwrap_or(a as u32) as usize;
    (a.min(j.vals.len()), b.min(j.vals.len()))
}

/// `y = J·v` (`MATH.md` §10, SpMV). / `y = J·v` (`MATH.md` §10, SpMV).
pub(crate) fn spmv(j: &Csr, v: &[f64], y: &mut [f64]) {
    for (i, slot) in y.iter_mut().enumerate().take(j.rows()) {
        let (a, b) = row_range(j, i);
        let mut acc = 0.0;
        for k in a..b {
            let c = j.col_idx.get(k).copied().unwrap_or(0) as usize;
            let w = j.vals.get(k).copied().unwrap_or(0.0);
            acc += w * v.get(c).copied().unwrap_or(0.0);
        }
        *slot = acc;
    }
}

/// `y = Jᵀ·v`. / `y = Jᵀ·v`.
pub(crate) fn tspmv(j: &Csr, v: &[f64], y: &mut [f64]) {
    for slot in y.iter_mut() {
        *slot = 0.0;
    }
    for i in 0..j.rows() {
        let (a, b) = row_range(j, i);
        let vi = v.get(i).copied().unwrap_or(0.0);
        for k in a..b {
            let c = j.col_idx.get(k).copied().unwrap_or(0) as usize;
            let w = j.vals.get(k).copied().unwrap_or(0.0);
            if let Some(slot) = y.get_mut(c) {
                *slot += w * vi;
            }
        }
    }
}

/// Нормы столбцов ‖J[:,j]‖₂. / Column norms ‖J[:,j]‖₂.
pub(crate) fn col_norms(j: &Csr, out: &mut [f64]) {
    for slot in out.iter_mut() {
        *slot = 0.0;
    }
    for i in 0..j.rows() {
        let (a, b) = row_range(j, i);
        for k in a..b {
            let c = j.col_idx.get(k).copied().unwrap_or(0) as usize;
            let w = j.vals.get(k).copied().unwrap_or(0.0);
            if let Some(slot) = out.get_mut(c) {
                *slot += w * w;
            }
        }
    }
    for slot in out.iter_mut() {
        *slot = slot.sqrt();
    }
}

/// Нормы строк ‖J[i,:]‖₂. / Row norms ‖J[i,:]‖₂.
pub(crate) fn row_norms(j: &Csr, out: &mut [f64]) {
    for (i, slot) in out.iter_mut().enumerate().take(j.rows()) {
        let (a, b) = row_range(j, i);
        *slot = compensated_sum((a..b).map(|k| {
            let w = j.vals.get(k).copied().unwrap_or(0.0);
            w * w
        }))
        .sqrt();
    }
}

/// Диагональ `D = diag(JᵀJ)` (масштабирование Марквардта, `MATH.md` §10).
/// The diagonal `D = diag(JᵀJ)` (Marquardt scaling, `MATH.md` §10).
pub(crate) fn gram_diag(j: &Csr, out: &mut [f64]) {
    col_norms(j, out);
    for slot in out.iter_mut() {
        *slot = *slot * *slot;
    }
}

/// Плотная матрица `JᵀJ` (n×n, по строкам). / The dense matrix `JᵀJ` (n×n, row-major).
///
/// `n` — число столбцов блока: в `Csr` оно не хранится, а `cols()` занижает его при
/// полностью нулевом столбце, что исказило бы шаг строки.
/// `n` is the block column count: `Csr` does not store it, and `cols()` underestimates it
/// for an all-zero column, which would corrupt the row stride.
pub(crate) fn gram_dense(j: &Csr, n: usize, out: &mut [f64]) {
    for slot in out.iter_mut() {
        *slot = 0.0;
    }
    for i in 0..j.rows() {
        let (a, b) = row_range(j, i);
        for ka in a..b {
            let ci = j.col_idx.get(ka).copied().unwrap_or(0) as usize;
            let vi = j.vals.get(ka).copied().unwrap_or(0.0);
            for kb in a..b {
                let cj = j.col_idx.get(kb).copied().unwrap_or(0) as usize;
                let vj = j.vals.get(kb).copied().unwrap_or(0.0);
                if let Some(slot) = out.get_mut(ci.saturating_mul(n).saturating_add(cj)) {
                    *slot += vi * vj;
                }
            }
        }
    }
}

/// Плотная матрица `J` (m×n, по строкам). / The dense matrix `J` (m×n, row-major).
///
/// `n` — число столбцов блока (см. `gram_dense`). / `n` is the block column count.
pub(crate) fn dense_from_csr(j: &Csr, n: usize, out: &mut [f64]) {
    for slot in out.iter_mut() {
        *slot = 0.0;
    }
    for i in 0..j.rows() {
        let (a, b) = row_range(j, i);
        for k in a..b {
            let c = j.col_idx.get(k).copied().unwrap_or(0) as usize;
            let w = j.vals.get(k).copied().unwrap_or(0.0);
            if let Some(slot) = out.get_mut(i.saturating_mul(n).saturating_add(c)) {
                *slot = w;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::tests::Fixture;

    #[test]
    fn with_capacity_sizes_all_buffers() {
        let ws = Workspace::with_capacity(3, 2, 6);
        assert_eq!(ws.x.len(), 3);
        assert_eq!(ws.r.len(), 2);
        assert_eq!(ws.dx.len(), 3);
        assert_eq!(ws.g.len(), 3);
        assert_eq!(ws.trial.len(), 3);
        assert_eq!(ws.csr.row_ptr.len(), 3);
    }

    #[test]
    fn reset_clears_values_and_keeps_capacity() {
        let mut ws = Workspace::with_capacity(2, 2, 4);
        ws.x[0] = 1.0;
        let cap = ws.csr.vals.capacity();
        ws.reset();
        assert_eq!(ws.x[0], 0.0);
        assert!(ws.csr.vals.is_empty());
        assert_eq!(ws.csr.vals.capacity(), cap);
    }

    #[test]
    fn assemble_sums_duplicates_and_sorts() {
        let p = Fixture::square();
        let mut ws = p.ws();
        let mut order = Vec::new();
        let x = p.start(1.0);
        assemble(&p, &x, &mut ws, &mut order).unwrap();
        assert_eq!(ws.csr.rows(), 2);
        assert_eq!(ws.csr.cols(), 2);
        assert_eq!(ws.csr.vals, vec![2.0, 3.0]);
        assert_eq!(ws.csr.col_idx, vec![0, 1]);
        assert_eq!(ws.csr.row_ptr, vec![0, 1, 2]);
    }

    #[test]
    fn assemble_reuses_buffers_without_growth() {
        let p = Fixture::square();
        let mut ws = p.ws();
        let mut order = Vec::new();
        let x = p.start(1.0);
        assemble(&p, &x, &mut ws, &mut order).unwrap();
        let cap = ws.csr.vals.capacity();
        for _ in 0..8 {
            assemble(&p, &x, &mut ws, &mut order).unwrap();
        }
        assert_eq!(ws.csr.vals.capacity(), cap);
    }

    #[test]
    fn spmv_and_tspmv_match_dense_products() {
        let p = Fixture::over();
        let mut ws = p.ws();
        let mut order = Vec::new();
        assemble(&p, &p.start(0.0), &mut ws, &mut order).unwrap();
        let mut y = vec![0.0; 3];
        spmv(&ws.csr, &[2.0], &mut y);
        assert_eq!(y, vec![2.0, 2.0, 2.0]);
        let mut z = vec![0.0; 1];
        tspmv(&ws.csr, &[1.0, 2.0, 3.0], &mut z);
        assert_eq!(z, vec![6.0]);
    }

    #[test]
    fn norms_and_gram_diagonal_are_correct() {
        let p = Fixture::square();
        let mut ws = p.ws();
        let mut order = Vec::new();
        assemble(&p, &p.start(0.0), &mut ws, &mut order).unwrap();
        let mut cn = vec![0.0; 2];
        col_norms(&ws.csr, &mut cn);
        assert_eq!(cn, vec![2.0, 3.0]);
        let mut rn = vec![0.0; 2];
        row_norms(&ws.csr, &mut rn);
        assert_eq!(rn, vec![2.0, 3.0]);
        let mut d = vec![0.0; 2];
        gram_diag(&ws.csr, &mut d);
        assert_eq!(d, vec![4.0, 9.0]);
        let mut g = vec![0.0; 4];
        gram_dense(&ws.csr, 2, &mut g);
        assert_eq!(g, vec![4.0, 0.0, 0.0, 9.0]);
    }

    #[test]
    fn validate_csr_rejects_broken_structure() {
        let mut j = Csr::default();
        j.row_ptr = vec![0, 1];
        j.col_idx = vec![5];
        j.vals = vec![1.0];
        assert!(validate_csr(&j, 1).is_err());
    }
}
