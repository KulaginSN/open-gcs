// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-diagnostics (сквозной, базовый уровень 0)
// Файл   : src/iteration_log.rs
// Назначение: история итераций блока для диагностики и дампов.
// Purpose   : per-block iteration history for diagnostics and dumps.
//
// Математика: MATH.md §12.12 (сходимость/стагнация), §19 (бюджеты) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

/// Одна запись итерации решателя. / One solver iteration entry.
///
/// # Единицы / Units
/// `residual`, `lambda`, `step` — безразмерные внутренние величины.
/// `residual`, `lambda`, `step` are dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IterEntry {
    /// Идентификатор блока. / Block identifier.
    pub block: u32,
    /// Номер итерации. / Iteration number.
    pub iter: u32,
    /// Норма/мера невязки. / Residual norm/measure.
    pub residual: f64,
    /// Параметр LM. / LM parameter.
    pub lambda: f64,
    /// Длина шага. / Step length.
    pub step: f64,
    /// Хеш состояния x. / Hash of the x state.
    pub x_hash: u64,
}

/// Журнал итераций в порядке поступления. / Iteration log in arrival order.
///
/// # Детерминизм / Determinism
/// Порядок вставки сохраняется; фильтрация по блоку не переупорядочивает.
/// Insertion order is preserved; per-block filtering does not reorder.
///
/// # Единицы / Units
/// См. `IterEntry`. / See `IterEntry`.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IterationLog {
    /// Записи в порядке поступления. / Entries in arrival order.
    pub entries: Vec<IterEntry>,
}

impl IterationLog {
    /// Добавляет запись в конец журнала. / Appends an entry to the log.
    ///
    /// # Сложность / Complexity
    /// O(1) амортизированно. / Amortised O(1).
    pub fn push(&mut self, e: IterEntry) {
        self.entries.push(e);
    }

    /// Возвращает записи блока в порядке поступления.
    /// Returns entries of a block in arrival order.
    ///
    /// # Сложность / Complexity
    /// O(n), один проход. / O(n), one pass.
    pub fn for_block(&self, id: u32) -> Vec<&IterEntry> {
        self.entries.iter().filter(|e| e.block == id).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::{IterEntry, IterationLog};

    fn entry(block: u32, iter: u32) -> IterEntry {
        IterEntry {
            block,
            iter,
            residual: 1.0,
            lambda: 0.01,
            step: 0.5,
            x_hash: u64::from(block) ^ u64::from(iter),
        }
    }

    #[test]
    fn iteration_log_push_appends_in_order() {
        let mut log = IterationLog::default();
        log.push(entry(1, 0));
        log.push(entry(2, 0));
        assert_eq!(log.entries.len(), 2);
        assert_eq!(log.entries[0].block, 1);
        assert_eq!(log.entries[1].block, 2);
    }

    #[test]
    fn iteration_log_for_block_filters_and_preserves_order() {
        let mut log = IterationLog::default();
        log.push(entry(1, 0));
        log.push(entry(2, 0));
        log.push(entry(1, 1));
        let got = log.for_block(1);
        assert_eq!(got.len(), 2);
        assert_eq!(got[0].iter, 0);
        assert_eq!(got[1].iter, 1);
    }

    #[test]
    fn iteration_log_for_missing_block_is_empty() {
        let log = IterationLog::default();
        assert!(log.for_block(9).is_empty());
    }

    #[test]
    fn iter_entry_fields_are_copy() {
        let a = entry(3, 4);
        let b = a;
        assert_eq!(a, b);
        assert_eq!(a.x_hash, b.x_hash);
    }
}
