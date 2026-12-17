// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/versioning.rs
// Назначение: версия схемы, layout заголовка кадра и чтение версии из бинарных/JSON данных.
// Purpose   : schema version, frame header layout and version reading from binary/JSON data.
//
// Математика: MATH.md — (формат данных; численных формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Заголовок кадра: магия 8 байт, версия u32 LE, длина u32 LE, CRC-32 u32 LE.
// Frame header: 8-byte magic, version u32 LE, length u32 LE, CRC-32 u32 LE.

use serde::Deserialize;

use ogcs_core::{Error, Result};

/// Версия схемы форматов OGCS. / Version of the OGCS format schema.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; версия задаёт путь миграции документов.
/// `MATH.md` — no numerical formulas; the version defines the document migration path.
///
/// # Единицы / Units
/// Безразмерный счётчик. / A dimensionless counter.
pub const SCHEMA_VERSION: u32 = 1;

/// Минимальная поддерживаемая версия чтения (первая выпущенная схема).
/// Minimum supported read version (the first released schema).
pub(crate) const MIN_SUPPORTED_VERSION: u32 = 1;

/// Магия кадра модели. / Model frame magic.
pub(crate) const MODEL_MAGIC: [u8; 8] = *b"OGCSBIN\0";
/// Магия кадра журнала. / Journal frame magic.
pub(crate) const JOURNAL_MAGIC: [u8; 8] = *b"OGCSJRN\0";

/// Длина магии в байтах. / Magic length in bytes.
pub(crate) const MAGIC_LEN: usize = 8;
/// Смещение версии в заголовке. / Version offset in the header.
pub(crate) const VERSION_OFFSET: usize = MAGIC_LEN;
/// Смещение длины полезного груза. / Payload length offset.
pub(crate) const LEN_OFFSET: usize = VERSION_OFFSET + 4;
/// Смещение контрольной суммы. / Checksum offset.
pub(crate) const CRC_OFFSET: usize = LEN_OFFSET + 4;
/// Полная длина заголовка кадра. / Full frame header length.
pub(crate) const FRAME_HEADER_LEN: usize = CRC_OFFSET + 4;
/// Размер поля u32 в байтах. / Size of a u32 field in bytes.
const U32_BYTES: usize = 4;

/// Минимальный JSON-пробник: только версия схемы.
/// Minimal JSON probe: the schema version only.
#[derive(Debug, Deserialize)]
struct VersionProbe {
    /// Версия схемы документа. / Schema version of the document.
    schema_version: u32,
}

/// Чтение версии схемы из бинарного кадра или JSON-документа.
/// Reading the schema version from a binary frame or a JSON document.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; версия читается как u32 little-endian по смещению 8
/// либо из поля `schema_version` JSON-конверта.
/// `MATH.md` — no numerical formulas; the version is read as a little-endian u32 at offset 8
/// or from the `schema_version` field of the JSON envelope.
///
/// # Единицы / Units
/// Байты входа; результат — безразмерный счётчик версии.
/// Input bytes; the result is a dimensionless version counter.
///
/// # Ошибки / Errors
/// `InvalidModel` — вход короче заголовка, чужая магия и это не JSON, повреждённый JSON,
/// отсутствие поля версии.
/// `InvalidModel` — the input is shorter than the header, foreign magic and not JSON,
/// malformed JSON, missing version field.
///
/// # Вырождения / Degeneracies
/// Пустой вход — ошибка, а не паника; ведущие пробелы JSON пропускаются.
/// An empty input is an error, not a panic; leading JSON whitespace is skipped.
///
/// # Сложность / Complexity
/// O(1) для бинарного кадра; O(N) для JSON (разбор документа).
/// O(1) for a binary frame; O(N) for JSON (document parsing).
pub fn read_version(b: &[u8]) -> Result<u32> {
    if b.len() >= LEN_OFFSET {
        let magic = b
            .get(0..MAGIC_LEN)
            .ok_or(Error::InvalidModel("serde: truncated header magic"))?;
        if magic == MODEL_MAGIC.as_slice() || magic == JOURNAL_MAGIC.as_slice() {
            return le_u32_at(b, VERSION_OFFSET);
        }
    }
    match b.iter().position(|c| !c.is_ascii_whitespace()) {
        Some(i) if b.get(i) == Some(&b'{') => {
            let probe: VersionProbe = serde_json::from_slice(b)
                .map_err(|_| Error::InvalidModel("serde: malformed json version probe"))?;
            Ok(probe.schema_version)
        }
        _ => Err(Error::InvalidModel("serde: unknown document header")),
    }
}

/// Чтение u32 little-endian по смещению с проверкой границ.
/// Bounds-checked little-endian u32 read at an offset.
pub(crate) fn le_u32_at(buf: &[u8], off: usize) -> Result<u32> {
    let end = off
        .checked_add(U32_BYTES)
        .ok_or(Error::InvalidModel("serde: header offset overflow"))?;
    let s = buf
        .get(off..end)
        .ok_or(Error::InvalidModel("serde: truncated header field"))?;
    let a: [u8; U32_BYTES] = s
        .try_into()
        .map_err(|_| Error::InvalidModel("serde: truncated header field"))?;
    Ok(u32::from_le_bytes(a))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frame(magic: &[u8; 8], version: u32) -> Vec<u8> {
        let mut v: Vec<u8> = Vec::new();
        v.extend_from_slice(magic);
        v.extend_from_slice(&version.to_le_bytes());
        v.extend_from_slice(&0u32.to_le_bytes());
        v.extend_from_slice(&0u32.to_le_bytes());
        v
    }

    #[test]
    fn schema_version_is_the_first_release() {
        assert_eq!(SCHEMA_VERSION, 1);
        assert_eq!(MIN_SUPPORTED_VERSION, 1);
    }

    #[test]
    fn header_layout_is_consistent() {
        assert_eq!(VERSION_OFFSET, MAGIC_LEN);
        assert_eq!(FRAME_HEADER_LEN, 20);
    }

    #[test]
    fn read_version_accepts_model_frame() {
        let b = frame(&MODEL_MAGIC, SCHEMA_VERSION);
        assert_eq!(read_version(&b).unwrap(), SCHEMA_VERSION);
    }

    #[test]
    fn read_version_accepts_journal_frame() {
        let b = frame(&JOURNAL_MAGIC, SCHEMA_VERSION);
        assert_eq!(read_version(&b).unwrap(), SCHEMA_VERSION);
    }

    #[test]
    fn read_version_returns_future_version_without_rejecting() {
        let b = frame(&MODEL_MAGIC, SCHEMA_VERSION.saturating_add(5));
        assert_eq!(read_version(&b).unwrap(), SCHEMA_VERSION.saturating_add(5));
    }

    #[test]
    fn read_version_rejects_short_input() {
        assert!(read_version(&[]).is_err());
        assert!(read_version(b"OGCS").is_err());
    }

    #[test]
    fn read_version_rejects_foreign_magic() {
        let b = frame(b"NOTOGCS\0", SCHEMA_VERSION);
        assert!(read_version(&b).is_err());
    }

    #[test]
    fn read_version_accepts_json_envelope() {
        let s = br#"{"schema_version":1,"format":"ogcs-model","model":{}}"#;
        assert_eq!(read_version(s).unwrap(), 1);
    }

    #[test]
    fn read_version_skips_leading_whitespace() {
        let s = b"  \n\t {\"schema_version\":1}";
        assert_eq!(read_version(s).unwrap(), 1);
    }

    #[test]
    fn read_version_rejects_json_without_version() {
        assert!(read_version(b"{\"format\":\"ogcs-model\"}").is_err());
    }

    #[test]
    fn read_version_rejects_malformed_json() {
        assert!(read_version(b"{oops").is_err());
    }

    #[test]
    fn le_u32_at_checks_bounds() {
        assert!(le_u32_at(&[0, 1, 2], 0).is_err());
        assert!(le_u32_at(&[1, 0, 0, 0], usize::MAX).is_err());
        assert_eq!(le_u32_at(&[1, 0, 0, 0], 0).unwrap(), 1);
    }
}
