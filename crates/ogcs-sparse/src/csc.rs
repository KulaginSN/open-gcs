// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-sparse (уровень 1)
// Файл   : src/csc.rs
// Назначение: разреженное хранение по столбцам (CSC) — результат транспонирования CSR.
// Purpose   : compressed sparse column storage (CSC) — the result of transposing CSR.
//
// Математика: MATH.md §10 (COO/CSR/CSC, SpMV, символьные структуры)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

/// Разреженная матрица в формате CSC (по столбцам).
/// Sparse matrix in CSC (column-major) format.
///
/// Состав полей контрактом не задан (`/* ... */`) и принят минимально
/// работоспособным по D-018 — зеркально `Csr`.
/// The field layout is not fixed by the contract (`/* ... */`) and is taken
/// minimal-workable per D-018, mirroring `Csr`.
///
/// # Математика / Math
/// `MATH.md` §10: столбцовое хранение — транспонирование `Csr`; используется
/// символьным произведением `AᵀA` и разреженными факторизациями.
/// `MATH.md` §10: column storage is the transpose of `Csr`; used by the symbolic
/// `AᵀA` product and by sparse factorizations.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Инварианты / Invariants
/// `col_ptr.len() == cols + 1`, индексы строк внутри столбца возрастают.
/// `col_ptr.len() == cols + 1`, row indices inside a column are ascending.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Csc {
    /// Указатели столбцов, длина `cols + 1`. / Column pointers, length `cols + 1`.
    pub col_ptr: Vec<u32>,
    /// Индексы строк по столбцам. / Row indices by columns.
    pub row_idx: Vec<u32>,
    /// Значения по столбцам. / Values by columns.
    pub vals: Vec<f64>,
}

#[cfg(test)]
mod tests {
    use super::Csc;
    use crate::csr::Csr;
    use crate::triplet::Coo;

    #[test]
    fn csc_default_is_empty() {
        let c = Csc::default();
        assert!(c.col_ptr.is_empty());
        assert!(c.row_idx.is_empty());
        assert!(c.vals.is_empty());
    }

    #[test]
    fn csc_fields_are_assignable() {
        let mut c = Csc::default();
        c.col_ptr = vec![0, 1, 2];
        c.row_idx = vec![0, 1];
        c.vals = vec![2.0, 3.0];
        assert_eq!(c.col_ptr.len(), 3);
        assert_eq!(c.vals.len(), 2);
    }

    #[test]
    fn csc_from_transpose_has_sorted_rows() {
        let mut coo = Coo::default();
        coo.push(0, 1, 5.0);
        coo.push(1, 0, 7.0);
        let csr: Csr = coo.to_csr();
        let csc = csr.transpose();
        assert_eq!(csc.col_ptr.len(), 3);
        assert_eq!(csc.row_idx, vec![1u32, 0u32]);
        assert_eq!(csc.vals, vec![7.0, 5.0]);
    }

    #[test]
    fn csc_is_cloneable() {
        let c = Csc {
            col_ptr: vec![0, 1],
            row_idx: vec![0],
            vals: vec![1.0],
        };
        let d = c.clone();
        assert_eq!(c, d);
    }
}
