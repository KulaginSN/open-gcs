// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/bitset.rs
// Назначение: компактное множество индексов на словах u64 с детерминированным обходом.
// Purpose   : compact index set over u64 words with deterministic iteration.
//
// Математика: MATH.md — (структуры данных, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0 — alloc.

use alloc::vec::Vec;

/// Битов в машинном слове. / Bits per machine word.
const BITS_PER_WORD: usize = 64;

/// Компактное множество индексов: рост по словам, обход по возрастанию.
/// Compact index set: word-wise growth, ascending iteration.
///
/// # Сложность / Complexity
/// `insert`/`remove`/`contains` — O(1) (рост — амортизированный), `iter` — O(слов).
/// `insert`/`remove`/`contains` — O(1) (amortised growth), `iter` — O(words).
///
/// # Единицы / Units
/// Индексы безразмерные. / Indices are dimensionless.
///
/// # Ошибки / Errors
/// Паник нет: выход за границы даёт `false`. / No panics: out-of-range yields `false`.
#[derive(Debug, Clone, Default)]
pub struct BitSet {
    /// Слова битов. / Bit words.
    words: Vec<u64>,
    /// Ёмкость в битах (максимум когда-либо установленного индекса + 1).
    /// Bit capacity (highest ever inserted index + 1).
    len: usize,
}

impl BitSet {
    /// Пустое множество без аллокаций. / Empty set without allocations.
    #[inline]
    pub fn new() -> Self {
        Self {
            words: Vec::new(),
            len: 0,
        }
    }

    /// Множество с заранее выделенной ёмкостью на `len` бит (для горячих циклов).
    /// Set with pre-allocated capacity for `len` bits (for hot loops).
    pub fn with_len(len: usize) -> Self {
        let words = alloc::vec![0u64; len.div_ceil(BITS_PER_WORD)];
        Self { words, len }
    }

    /// Текущая ёмкость в битах: максимум когда-либо установленного индекса + 1.
    /// The current bit capacity: the highest index ever inserted plus one.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    ///
    /// # Вырождения / Degeneracies
    /// Пустое множество и множество после `remove` без вставок дают `0`.
    /// An empty set, and a set whose inserts were removed, yields `0`.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Множество пусто (ни одного индекса установлено не было).
    /// Whether the set is empty (no index has ever been inserted).
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Добавляет индекс; `true`, если индекса раньше не было.
    /// Inserts an index; `true` if it was not present before.
    pub fn insert(&mut self, i: usize) -> bool {
        let wi = i / BITS_PER_WORD;
        let bit = i % BITS_PER_WORD;
        let need = wi.saturating_add(1);
        if self.words.len() < need {
            self.words.resize(need, 0u64);
        }
        let Some(word) = self.words.get_mut(wi) else {
            return false;
        };
        let mask = 1u64 << bit;
        let was = (*word & mask) != 0;
        *word |= mask;
        self.len = self.len.max(i.saturating_add(1));
        !was
    }

    /// Устанавливает бит (синоним `insert`; значение результата отбрасывается).
    /// Sets a bit (an `insert` alias; the result flag is dropped).
    #[inline]
    pub fn set(&mut self, i: usize) {
        let _ = self.insert(i);
    }

    /// Удаляет индекс; `true`, если он был установлен.
    /// Removes an index; `true` if it was set.
    pub fn remove(&mut self, i: usize) -> bool {
        let wi = i / BITS_PER_WORD;
        let bit = i % BITS_PER_WORD;
        let Some(word) = self.words.get_mut(wi) else {
            return false;
        };
        let mask = 1u64 << bit;
        let was = (*word & mask) != 0;
        *word &= !mask;
        was
    }

    /// Принадлежность индекса множеству. / Membership test.
    #[inline]
    pub fn contains(&self, i: usize) -> bool {
        let wi = i / BITS_PER_WORD;
        let bit = i % BITS_PER_WORD;
        self.words
            .get(wi)
            .is_some_and(|w| (w >> bit) & 1u64 == 1u64)
    }

    /// Объединение с другим множеством (поразрядное ИЛИ по словам).
    /// Union with another set (word-wise bitwise OR).
    pub fn union_with(&mut self, o: &BitSet) {
        if self.words.len() < o.words.len() {
            self.words.resize(o.words.len(), 0u64);
        }
        for (dst, &src) in self.words.iter_mut().zip(o.words.iter()) {
            *dst |= src;
        }
        self.len = self.len.max(o.len);
    }

    /// Обход установленных индексов по возрастанию, без аллокаций.
    /// Iterates set indices in ascending order, allocation-free.
    pub fn iter(&self) -> impl Iterator<Item = usize> + '_ {
        self.words.iter().enumerate().flat_map(|(wi, &word)| {
            let base = wi.saturating_mul(BITS_PER_WORD);
            let mut rest = word;
            core::iter::from_fn(move || {
                if rest == 0 {
                    return None;
                }
                let bit = rest.trailing_zeros() as usize;
                rest &= rest.wrapping_sub(1);
                Some(base.saturating_add(bit))
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::BitSet;
    use alloc::vec;
    use alloc::vec::Vec;

    #[test]
    fn bitset_insert_reports_change_once() {
        let mut s = BitSet::new();
        assert!(s.insert(3));
        assert!(!s.insert(3));
        assert!(s.contains(3));
    }

    #[test]
    fn bitset_remove_reports_previous_membership() {
        let mut s = BitSet::new();
        assert!(s.insert(70));
        assert!(s.remove(70));
        assert!(!s.remove(70));
        assert!(!s.contains(70));
    }

    #[test]
    fn bitset_out_of_range_is_absent() {
        let s = BitSet::new();
        assert!(!s.contains(0));
        assert!(!s.contains(10_000));
        let mut t = BitSet::new();
        assert!(!t.remove(10_000));
    }

    #[test]
    fn bitset_union_merges_bits() {
        let mut a = BitSet::with_len(128);
        assert!(a.insert(1));
        let mut b = BitSet::new();
        assert!(b.insert(200));
        a.union_with(&b);
        assert!(a.contains(1));
        assert!(a.contains(200));
    }

    #[test]
    fn bitset_iter_yields_ascending_indices() {
        let mut s = BitSet::new();
        for i in [65usize, 2, 63, 64, 0] {
            assert!(s.insert(i));
        }
        let got: Vec<usize> = s.iter().collect();
        assert_eq!(got, vec![0usize, 2, 63, 64, 65]);
    }

    #[test]
    fn bitset_default_is_empty() {
        let s = BitSet::default();
        assert_eq!(s.iter().count(), 0);
    }

    #[test]
    fn bitset_with_len_accepts_bits_without_growth() {
        let mut s = BitSet::with_len(256);
        assert!(s.insert(255));
        assert!(s.contains(255));
        assert!(!s.contains(256));
    }

    #[test]
    fn bitset_len_tracks_highest_inserted_index() {
        let mut s = BitSet::new();
        assert_eq!(s.len(), 0);
        assert!(s.is_empty());
        s.insert(5);
        assert_eq!(s.len(), 6);
        s.insert(70);
        assert_eq!(s.len(), 71);
        s.remove(70);
        assert_eq!(s.len(), 71);
        assert!(!s.is_empty());
    }

    #[test]
    fn bitset_with_len_reports_requested_capacity() {
        let s = BitSet::with_len(100);
        assert_eq!(s.len(), 100);
        assert!(!s.is_empty());
        assert_eq!(s.iter().count(), 0);
    }
}
