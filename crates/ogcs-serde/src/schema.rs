// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/schema.rs
// Назначение: описание схемы форматов, метка формата и лимиты документов.
// Purpose   : description of the format schema, the format tag and document limits.
//
// Математика: MATH.md — (формат данных; численных формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Schema — непрозрачный тип контракта (DECISIONS.md Q-001); поля определены минимально
// работоспособно и без аллокаций: статические срезы описателей.
// Schema is an opaque contract type (DECISIONS.md Q-001); the fields are defined minimally,
// workably and without allocations: static slices of descriptors.

use crate::versioning::{JOURNAL_MAGIC, MIN_SUPPORTED_VERSION, MODEL_MAGIC, SCHEMA_VERSION};

/// Метка формата JSON-конверта модели. / Format tag of the JSON model envelope.
pub(crate) const FORMAT_TAG: &str = "ogcs-model";

/// Максимальная глубина вложенности документа (совпадает с лимитом serde_json).
/// Maximum document nesting depth (matches the serde_json limit).
pub(crate) const MAX_DEPTH: usize = 128;
/// Максимальное число узлов дерева: защита от враждебных документов.
/// Maximum number of tree nodes: protection against hostile documents.
pub(crate) const MAX_NODES: usize = 1_000_000;
/// Максимальный размер полезного груза кадра, байт (64 МиБ).
/// Maximum frame payload size in bytes (64 MiB).
pub(crate) const MAX_PAYLOAD_BYTES: usize = 64 * 1024 * 1024;

/// Поля конверта и кадра: (имя, тип, версия появления).
/// Envelope and frame fields: (name, type, since-version).
const FIELDS: &[(&str, &str, u32)] = &[
    ("schema_version", "u32", 1),
    ("format", "string", 1),
    ("model", "object", 1),
    ("magic", "bytes8", 1),
    ("payload_len", "u32", 1),
    ("checksum", "u32", 1),
];

/// Типы полезной нагрузки: (имя, кодировка, версия появления).
/// Payload types: (name, encoding, since-version).
const TYPES: &[(&str, &str, u32)] = &[
    ("null", "tag0", 1),
    ("bool", "tag1|tag2", 1),
    ("u64", "tag3 uleb128", 1),
    ("i64", "tag4 zigzag+uleb128", 1),
    ("f64", "tag5 ieee754-le", 1),
    ("string", "tag6 len+utf8", 1),
    ("array", "tag7 len+items", 1),
    ("object", "tag8 len+(key,value)", 1),
];

/// Описание схемы форматов OGCS: имя, версии, магии, поля и типы.
/// Description of the OGCS format schema: name, versions, magics, fields and types.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; схема фиксирует кодировку чисел и порядок ключей.
/// `MATH.md` — no numerical formulas; the schema fixes the number encoding and key order.
///
/// # Единицы / Units
/// Версии и длины — безразмерные счётчики; размеры — в байтах.
/// Versions and lengths are dimensionless counters; sizes are in bytes.
///
/// # Ошибки / Errors
/// Тип не возвращает ошибок; он описывает ограничения, проверяемые кодеками.
/// The type returns no errors; it describes the constraints enforced by the codecs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Schema {
    /// Имя схемы. / Schema name.
    pub name: &'static str,
    /// Текущая версия схемы. / Current schema version.
    pub version: u32,
    /// Минимальная читаемая версия. / Minimum readable version.
    pub min_supported_version: u32,
    /// Магия кадра модели. / Model frame magic.
    pub model_magic: &'static [u8; 8],
    /// Магия кадра журнала. / Journal frame magic.
    pub journal_magic: &'static [u8; 8],
    /// Поля: (имя, тип, версия появления). / Fields: (name, type, since-version).
    pub fields: &'static [(&'static str, &'static str, u32)],
    /// Типы: (имя, кодировка, версия появления). / Types: (name, encoding, since-version).
    pub types: &'static [(&'static str, &'static str, u32)],
}

/// Текущая схема форматов.
/// The current format schema.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; версия берётся из `SCHEMA_VERSION`.
/// `MATH.md` — no numerical formulas; the version is taken from `SCHEMA_VERSION`.
///
/// # Единицы / Units
/// Безразмерные версии и счётчики. / Dimensionless versions and counters.
///
/// # Ошибки / Errors
/// Ошибок нет: функция тотальна и не аллоцирует.
/// No errors: the function is total and allocation-free.
///
/// # Сложность / Complexity
/// O(1). / O(1).
pub fn schema() -> Schema {
    Schema {
        name: FORMAT_TAG,
        version: SCHEMA_VERSION,
        min_supported_version: MIN_SUPPORTED_VERSION,
        model_magic: &MODEL_MAGIC,
        journal_magic: &JOURNAL_MAGIC,
        fields: FIELDS,
        types: TYPES,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schema_version_matches_constant() {
        let s = schema();
        assert_eq!(s.version, SCHEMA_VERSION);
        assert_eq!(s.min_supported_version, MIN_SUPPORTED_VERSION);
        assert!(s.min_supported_version <= s.version);
    }

    #[test]
    fn schema_exposes_both_magics() {
        let s = schema();
        assert_eq!(s.model_magic, &MODEL_MAGIC);
        assert_eq!(s.journal_magic, &JOURNAL_MAGIC);
        assert_ne!(s.model_magic, s.journal_magic);
    }

    #[test]
    fn schema_fields_are_non_empty_and_unique() {
        let s = schema();
        assert!(!s.fields.is_empty());
        let mut names: Vec<&str> = s.fields.iter().map(|f| f.0).collect();
        names.sort_unstable();
        names.dedup();
        assert_eq!(names.len(), s.fields.len());
    }

    #[test]
    fn schema_types_are_non_empty_and_unique() {
        let s = schema();
        assert!(!s.types.is_empty());
        let mut names: Vec<&str> = s.types.iter().map(|t| t.0).collect();
        names.sort_unstable();
        names.dedup();
        assert_eq!(names.len(), s.types.len());
    }

    #[test]
    fn schema_descriptors_never_exceed_current_version() {
        let s = schema();
        assert!(s.fields.iter().all(|f| f.2 <= s.version));
        assert!(s.types.iter().all(|t| t.2 <= s.version));
    }

    #[test]
    fn schema_is_deterministic() {
        assert_eq!(schema(), schema());
    }

    #[test]
    fn limits_are_ordered_and_positive() {
        assert!(MAX_DEPTH > 0);
        assert!(MAX_NODES > 0);
        assert!(MAX_PAYLOAD_BYTES > 0);
    }
}
