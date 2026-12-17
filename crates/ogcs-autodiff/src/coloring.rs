// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-autodiff (уровень 1)
// Файл   : src/coloring.rs
// Назначение: CPR-раскраска столбцов и сжатое вычисление якобиана по цветам.
// Purpose   : CPR column coloring and compressed Jacobian evaluation by colors.
//
// Математика: MATH.md §11 (CPR: столбцы с непересекающимися паттернами строк —
//             один цвет; сжатое вычисление якобиана; прямая разность h = √ε),
//             §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-sparse.

use ogcs_sparse::{Coo, Pattern};

/// Шаг прямой разности: `√ε_machine` (`MATH.md` §11).
/// Forward-difference step: `√ε_machine` (`MATH.md` §11).
const FD_H_FWD: f64 = 1.49e-8;

/// Множитель роста буфера при определении числа невязок.
/// Growth factor of the buffer while discovering the residual count.
const PROBE_GROWTH: usize = 2;

/// Максимум раундов определения числа невязок (ограничение работы).
/// Maximum rounds of residual-count discovery (a work bound).
const PROBE_MAX_ROUNDS: usize = 8;

/// Раскраска столбцов: группы одного цвета и число цветов.
/// Column coloring: same-color groups and the number of colors.
///
/// # Математика / Math
/// `MATH.md` §11 (Curtis–Powell–Reid): столбцы, чьи паттерны строк не
/// пересекаются, получают один цвет.
/// `MATH.md` §11 (Curtis–Powell–Reid): columns whose row patterns are disjoint
/// share a color.
///
/// # Единицы / Units
/// Индексы и цвета безразмерные. / Indices and colors are dimensionless.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Coloring {
    /// Группы столбцов по цветам. / Column groups by color.
    pub groups: Vec<Vec<usize>>,
    /// Число цветов. / Number of colors.
    pub n_colors: usize,
}

/// Число столбцов паттерна: максимальный индекс + 1.
/// Pattern column count: the largest index + 1.
fn pattern_cols(p: &Pattern) -> usize {
    let mut max_col = 0usize;
    let mut any = false;
    for &c in &p.col_idx {
        any = true;
        let cu = c as usize;
        if cu > max_col {
            max_col = cu;
        }
    }
    if any {
        max_col.saturating_add(1)
    } else {
        0
    }
}

/// Число строк паттерна. / Pattern row count.
fn pattern_rows(p: &Pattern) -> usize {
    p.row_ptr.len().saturating_sub(1)
}

/// Границы строки паттерна. / Row bounds of the pattern.
fn row_bounds(p: &Pattern, r: usize) -> (usize, usize) {
    let s = p.row_ptr.get(r).copied().unwrap_or(0) as usize;
    let e = p.row_ptr.get(r.saturating_add(1)).copied().unwrap_or(0) as usize;
    (s, e.min(p.col_idx.len()))
}

/// CPR-раскраска: жадная, детерминированная, тай-брейк по индексу столбца.
/// CPR coloring: greedy, deterministic, ties broken by column index.
///
/// # Математика / Math
/// `MATH.md` §11: столбцы с непересекающимися паттернами строк — один цвет;
/// столбцу назначается наименьший цвет, не занятый соседями по строкам.
/// `MATH.md` §11: columns with disjoint row patterns share a color; a column
/// gets the smallest color not used by its row neighbours.
///
/// # Детерминизм / Determinism
/// Обход столбцов и строк — по возрастанию индексов.
/// Columns and rows are traversed in ascending index order.
///
/// # Сложность / Complexity
/// O(Σ по столбцам Σ по строкам nnz(строки)); итеративно, без рекурсии.
/// Аллокации — на структуру, вне горячего цикла.
/// O(Σ over columns Σ over rows nnz(row)); iterative, non-recursive.
/// Allocations belong to the structure phase, outside the hot loop.
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Вырождения / Degeneracies
/// Пустой паттерн → нулевое число цветов; пустой столбец получает цвет 0.
/// An empty pattern yields zero colors; an empty column gets color 0.
pub fn cpr_coloring(p: &Pattern) -> Coloring {
    let n = pattern_cols(p);
    let m = pattern_rows(p);
    if n == 0 {
        return Coloring::default();
    }
    let mut rows_of_col: Vec<Vec<usize>> = Vec::with_capacity(n);
    for _ in 0..n {
        rows_of_col.push(Vec::new());
    }
    for r in 0..m {
        let (s, e) = row_bounds(p, r);
        for k in s..e {
            let c = p.col_idx.get(k).copied().unwrap_or(0) as usize;
            if let Some(list) = rows_of_col.get_mut(c) {
                list.push(r);
            }
        }
    }

    let mut color = vec![usize::MAX; n];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut used: Vec<u32> = Vec::new();
    for j in 0..n {
        let stamp = u32::try_from(j).unwrap_or(u32::MAX).saturating_add(1);
        for &r in rows_of_col.get(j).map(Vec::as_slice).unwrap_or(&[]) {
            let (s, e) = row_bounds(p, r);
            for k in s..e {
                let other = p.col_idx.get(k).copied().unwrap_or(0) as usize;
                if other >= j {
                    continue;
                }
                let c = color.get(other).copied().unwrap_or(usize::MAX);
                if c == usize::MAX {
                    continue;
                }
                if used.len() <= c {
                    used.resize(c.saturating_add(1), 0);
                }
                if let Some(slot) = used.get_mut(c) {
                    *slot = stamp;
                }
            }
        }
        let mut c = 0usize;
        while c < used.len() && used.get(c).copied().unwrap_or(0) == stamp {
            c = c.saturating_add(1);
        }
        if let Some(slot) = color.get_mut(j) {
            *slot = c;
        }
        if groups.len() <= c {
            groups.resize_with(c.saturating_add(1), Vec::new);
        }
        if let Some(group) = groups.get_mut(c) {
            group.push(j);
        }
    }
    let n_colors = groups.len();
    Coloring { groups, n_colors }
}

/// Определяет число невязок probing'ом: буфер заполняется NaN, `f` перезаписывает
/// свой префикс.
/// Discovers the residual count by probing: the buffer is filled with NaN and
/// `f` overwrites its prefix.
fn probe_len(f: &dyn Fn(&[f64], &mut [f64]), x: &[f64]) -> usize {
    let mut len = x.len().max(1);
    let mut known = 0usize;
    let mut buf: Vec<f64> = Vec::new();
    for _ in 0..PROBE_MAX_ROUNDS {
        buf.clear();
        buf.resize(len, f64::NAN);
        f(x, &mut buf);
        let mut last = usize::MAX;
        for (i, &v) in buf.iter().enumerate() {
            if !v.is_nan() {
                last = i;
            }
        }
        if last == usize::MAX {
            return known;
        }
        known = last.saturating_add(1);
        if known < len {
            return known;
        }
        len = len.saturating_mul(PROBE_GROWTH);
    }
    known
}

/// Сжатое вычисление якобиана по цветам конечными разностями.
/// Compressed Jacobian evaluation by colors using finite differences.
///
/// # Математика / Math
/// `MATH.md` §11: сжатое вычисление якобиана по цветам; прямая разность
/// `h = √ε_machine·max(1, max|xᵢ|)`, одно оценивание на цвет плюс базовое.
/// `MATH.md` §11: compressed Jacobian evaluation by colors; the forward step is
/// `h = √ε_machine·max(1, max|xᵢ|)`, one evaluation per color plus the base.
///
/// # Формат результата / Result format
/// `out` содержит **сжатую** матрицу: столбцы — цвета (`0..n_colors`), строки —
/// невязки. Разжатие в исходные столбцы выполняет вызывающий по `Pattern`.
/// `out` holds the **compressed** matrix: columns are colors (`0..n_colors`),
/// rows are residuals. The caller expands it back to original columns using `Pattern`.
///
/// # Сложность / Complexity
/// O(n_colors) оцениваний `f`; буферы выделяются до цикла, в цикле аллокаций нет.
/// O(n_colors) evaluations of `f`; buffers are allocated before the loop, no
/// allocations inside it.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Вырождения / Degeneracies
/// Нулевая разность не порождает элемент; пустая раскраска очищает `out`.
/// A zero difference produces no entry; an empty coloring clears `out`.
pub fn compressed_jacobian(f: &dyn Fn(&[f64], &mut [f64]), c: &Coloring, x: &[f64], out: &mut Coo) {
    out.clear();
    if x.is_empty() || c.n_colors == 0 {
        return;
    }
    let m = probe_len(f, x);
    if m == 0 {
        return;
    }
    let mut scale = 1.0f64;
    for &v in x {
        let a = v.abs();
        if a > scale {
            scale = a;
        }
    }
    let h = FD_H_FWD * scale;
    if !(h > 0.0) || !h.is_finite() {
        return;
    }

    let mut f0 = vec![0.0f64; m];
    let mut fp = vec![0.0f64; m];
    let mut xp = vec![0.0f64; x.len()];
    f(x, &mut f0);
    for (color, group) in c.groups.iter().enumerate() {
        xp.copy_from_slice(x);
        for &j in group {
            if let Some(slot) = xp.get_mut(j) {
                *slot += h;
            }
        }
        f(&xp, &mut fp);
        for r in 0..m {
            let a = f0.get(r).copied().unwrap_or(0.0);
            let b = fp.get(r).copied().unwrap_or(0.0);
            let d = (b - a) / h;
            if d != 0.0 && d.is_finite() {
                out.push(r, color, d);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{compressed_jacobian, cpr_coloring, Coloring};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_sparse::{Coo, Pattern};

    /// Допуск сверки прямых разностей. / Tolerance for forward-difference checks.
    const FD_TOL: f64 = 1.0e-5;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= FD_TOL * (1.0 + b.abs())
    }

    fn matrix_pattern() -> Pattern {
        // A = [[1,0,2],[0,3,0],[4,0,5]]
        let mut coo = Coo::default();
        for (r, c, v) in [
            (0usize, 0usize, 1.0),
            (0, 2, 2.0),
            (1, 1, 3.0),
            (2, 0, 4.0),
            (2, 2, 5.0),
        ] {
            coo.push(r, c, v);
        }
        Pattern::of(&coo.to_csr())
    }

    fn has_entry(p: &Pattern, r: usize, c: usize) -> bool {
        let s = p.row_ptr[r] as usize;
        let e = p.row_ptr[r + 1] as usize;
        for k in s..e {
            if p.col_idx[k] as usize == c {
                return true;
            }
        }
        false
    }

    fn expand(p: &Pattern, c: &Coloring, coo: &Coo, n: usize) -> Vec<Vec<f64>> {
        let m = p.row_ptr.len().saturating_sub(1);
        let mut out = vec![vec![0.0f64; n]; m];
        for t in 0..coo.vals.len() {
            let r = coo.rows[t] as usize;
            let color = coo.cols[t] as usize;
            let v = coo.vals[t];
            for &col in &c.groups[color] {
                if has_entry(p, r, col) {
                    out[r][col] = v;
                }
            }
        }
        out
    }

    #[test]
    fn cpr_coloring_of_empty_pattern_has_no_colors() {
        let c = cpr_coloring(&Pattern::default());
        assert_eq!(c.n_colors, 0);
        assert!(c.groups.is_empty());
    }

    #[test]
    fn cpr_coloring_of_diagonal_uses_one_color() {
        let mut coo = Coo::default();
        coo.push(0, 0, 1.0);
        coo.push(1, 1, 1.0);
        coo.push(2, 2, 1.0);
        let c = cpr_coloring(&Pattern::of(&coo.to_csr()));
        assert_eq!(c.n_colors, 1);
        assert_eq!(c.groups[0], vec![0usize, 1, 2]);
    }

    #[test]
    fn cpr_coloring_of_dense_row_uses_n_colors() {
        let mut coo = Coo::default();
        for j in 0..4usize {
            coo.push(0, j, 1.0);
        }
        let c = cpr_coloring(&Pattern::of(&coo.to_csr()));
        assert_eq!(c.n_colors, 4);
    }

    #[test]
    fn cpr_coloring_groups_have_disjoint_row_patterns() {
        let p = matrix_pattern();
        let c = cpr_coloring(&p);
        for group in &c.groups {
            for (i, &a) in group.iter().enumerate() {
                for &b in group.iter().skip(i.saturating_add(1)) {
                    let mut shared = false;
                    for r in 0..p.row_ptr.len().saturating_sub(1) {
                        if has_entry(&p, r, a) && has_entry(&p, r, b) {
                            shared = true;
                        }
                    }
                    assert!(!shared);
                }
            }
        }
    }

    #[test]
    fn cpr_coloring_is_deterministic() {
        let p = matrix_pattern();
        assert_eq!(cpr_coloring(&p), cpr_coloring(&p));
    }

    #[test]
    fn cpr_coloring_covers_every_column_once() {
        let p = matrix_pattern();
        let c = cpr_coloring(&p);
        let mut seen = [false; 3];
        for group in &c.groups {
            for &j in group {
                assert!(!seen[j]);
                seen[j] = true;
            }
        }
        assert!(seen.iter().all(|s| *s));
    }

    #[test]
    fn compressed_jacobian_matches_analytic_matrix() {
        let p = matrix_pattern();
        let c = cpr_coloring(&p);
        let a = [[1.0, 0.0, 2.0], [0.0, 3.0, 0.0], [4.0, 0.0, 5.0]];
        let f = |x: &[f64], y: &mut [f64]| {
            for (r, row) in a.iter().enumerate() {
                let mut s = 0.0;
                for (j, &v) in row.iter().enumerate() {
                    s += v * x.get(j).copied().unwrap_or(0.0);
                }
                if let Some(slot) = y.get_mut(r) {
                    *slot = s;
                }
            }
        };
        let x = [1.0, 2.0, 3.0];
        let mut coo = Coo::default();
        compressed_jacobian(&f, &c, &x, &mut coo);
        let got = expand(&p, &c, &coo, 3);
        for r in 0..3 {
            for j in 0..3 {
                assert!(close(got[r][j], a[r][j]));
            }
        }
    }

    #[test]
    fn compressed_jacobian_uses_fewer_evaluations_than_columns() {
        let p = matrix_pattern();
        let c = cpr_coloring(&p);
        assert!(c.n_colors < 3);
    }

    #[test]
    fn compressed_jacobian_clears_output() {
        let c = Coloring::default();
        let f = |_x: &[f64], y: &mut [f64]| {
            for slot in y.iter_mut() {
                *slot = 1.0;
            }
        };
        let mut coo = Coo::default();
        coo.push(0, 0, 7.0);
        compressed_jacobian(&f, &c, &[1.0], &mut coo);
        assert!(coo.vals.is_empty());
    }

    #[test]
    fn compressed_jacobian_of_zero_function_is_empty() {
        let p = matrix_pattern();
        let c = cpr_coloring(&p);
        let f = |_x: &[f64], y: &mut [f64]| {
            for slot in y.iter_mut() {
                *slot = 0.0;
            }
        };
        let mut coo = Coo::default();
        compressed_jacobian(&f, &c, &[1.0, 2.0, 3.0], &mut coo);
        assert!(coo.vals.is_empty());
    }

    #[test]
    fn compressed_jacobian_handles_more_residuals_than_variables() {
        let mut coo_pat = Coo::default();
        coo_pat.push(0, 0, 1.0);
        coo_pat.push(1, 0, 1.0);
        coo_pat.push(2, 0, 1.0);
        let p = Pattern::of(&coo_pat.to_csr());
        let c = cpr_coloring(&p);
        let f = |x: &[f64], y: &mut [f64]| {
            let v = x.first().copied().unwrap_or(0.0);
            for (r, slot) in y.iter_mut().enumerate().take(3) {
                *slot = v * (r as f64 + 1.0);
            }
        };
        let mut coo = Coo::default();
        compressed_jacobian(&f, &c, &[2.0], &mut coo);
        assert_eq!(coo.vals.len(), 3);
        assert!(close(coo.vals[0], 1.0));
        assert!(close(coo.vals[2], 3.0));
        let _ = TAU_RELATIVE;
    }
}
