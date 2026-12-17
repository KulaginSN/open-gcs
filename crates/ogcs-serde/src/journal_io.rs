// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/journal_io.rs
// Назначение: запись и чтение журнала операций в потоковом бинарном кадре.
// Purpose   : writing and reading the operation journal in a streamed binary frame.
//
// Математика: MATH.md — (формат данных; численных формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `Read`/`Write` в контракте — `std::io::Read`/`std::io::Write`;
//            `Journal` сериализуется через serde-derive в ogcs-model (feature `serde`).
// Assumption: `Read`/`Write` in the contract are `std::io::Read`/`std::io::Write`;
//             `Journal` is serialized via serde-derive in ogcs-model (feature `serde`).
// Журнал использует тот же кадр, что и модель, но собственную магию.
// The journal uses the same frame as the model but its own magic.

use std::io::{Read, Write};

use serde::de::DeserializeOwned;
use serde::Serialize;

use ogcs_core::{Error, Result};
use ogcs_model::Journal;

use crate::binary::{decode_value, encode_value, read_frame, write_frame};
use crate::dto::JournalDto;
use crate::migration::{migrate, validate_document, Document};
use crate::versioning::{JOURNAL_MAGIC, MIN_SUPPORTED_VERSION, SCHEMA_VERSION};

/// Запись журнала операций в поток.
/// Writing the operation journal into a stream.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; журнал кодируется тем же тегированным деревом,
/// что и модель, и защищён CRC-32 кадра.
/// `MATH.md` — no numerical formulas; the journal is encoded with the same tagged tree
/// as the model and protected by the frame CRC-32.
///
/// # Единицы / Units
/// Байты потока. / Stream bytes.
///
/// # Ошибки / Errors
/// `InvalidModel` — журнал не сериализуется, превышены лимиты схемы или размера,
/// сбой ввода-вывода потока.
/// `InvalidModel` — the journal is not serializable, schema/size limits exceeded,
/// or a stream I/O failure.
///
/// # Сложность / Complexity
/// O(N) по числу узлов журнала, итеративно, без рекурсии.
/// O(N) in the number of journal nodes, iterative, non-recursive.
pub fn write_journal(j: &Journal, w: &mut dyn Write) -> Result<()> {
    let dto = JournalDto::from_journal(j);
    write_value(&dto, w)
}

/// Чтение журнала операций из потока.
/// Reading the operation journal from a stream.
///
/// # Математика / Math
/// Проверяются магия журнала, версия, длина и CRC-32; затем миграция до текущей версии.
/// The journal magic, version, length and CRC-32 are checked; then migration to the
/// current version is applied.
///
/// # Единицы / Units
/// Байты потока. / Stream bytes.
///
/// # Ошибки / Errors
/// `InvalidModel` — чужая магия, обрезанный поток, несовпадение CRC-32, неизвестная
/// версия, повреждённое дерево, сбой ввода-вывода.
/// `InvalidModel` — foreign magic, truncated stream, CRC-32 mismatch, unknown version,
/// corrupted tree, I/O failure.
///
/// # Сложность / Complexity
/// O(N) по размеру журнала, итеративно, без рекурсии.
/// O(N) in the journal size, iterative, non-recursive.
pub fn read_journal(r: &mut dyn Read) -> Result<Journal> {
    let dto: JournalDto = read_value(r)?;
    dto.into_journal()
}

/// Обобщённая запись журнала. / Generic journal writing.
fn write_value<T: Serialize>(j: &T, w: &mut dyn Write) -> Result<()> {
    let root = serde_json::to_value(j)
        .map_err(|_| Error::InvalidModel("serde: journal is not serializable"))?;
    let payload = encode_value(&root)?;
    write_frame(&JOURNAL_MAGIC, SCHEMA_VERSION, &payload, w)
}

/// Обобщённое чтение журнала. / Generic journal reading.
fn read_value<T: DeserializeOwned>(r: &mut dyn Read) -> Result<T> {
    let (version, payload) = read_frame(&JOURNAL_MAGIC, r)?;
    if version > SCHEMA_VERSION || version < MIN_SUPPORTED_VERSION {
        return Err(Error::InvalidModel(
            "serde: unsupported journal schema version",
        ));
    }
    let root = decode_value(&payload)?;
    let doc = migrate(Document { version, root }, version, SCHEMA_VERSION)?;
    validate_document(&doc)?;
    serde_json::from_value(doc.root)
        .map_err(|_| Error::InvalidModel("serde: journal payload does not match the schema"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde::Deserialize;
    use std::io::Cursor;

    #[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
    struct Entry {
        op: String,
        seq: u64,
        args: Vec<f64>,
    }

    #[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
    struct FixtureJournal {
        entries: Vec<Entry>,
        committed: bool,
    }

    fn fixture() -> FixtureJournal {
        FixtureJournal {
            entries: vec![
                Entry {
                    op: "add_point".to_owned(),
                    seq: 1,
                    args: vec![1.5, -2.25],
                },
                Entry {
                    op: "add_distance".to_owned(),
                    seq: 2,
                    args: vec![40.0],
                },
            ],
            committed: true,
        }
    }

    fn encode(j: &FixtureJournal) -> Vec<u8> {
        let mut buf: Vec<u8> = Vec::new();
        write_value(j, &mut buf).unwrap();
        buf
    }

    #[test]
    fn journal_round_trips_through_stream() {
        let j = fixture();
        let bytes = encode(&j);
        let mut cursor = Cursor::new(bytes);
        let back: FixtureJournal = read_value(&mut cursor).unwrap();
        assert_eq!(back, j);
    }

    #[test]
    fn journal_encoding_is_deterministic() {
        let j = fixture();
        assert_eq!(encode(&j), encode(&j));
    }

    #[test]
    fn empty_journal_round_trips() {
        let j = FixtureJournal {
            entries: Vec::new(),
            committed: false,
        };
        let bytes = encode(&j);
        let mut cursor = Cursor::new(bytes);
        let back: FixtureJournal = read_value(&mut cursor).unwrap();
        assert_eq!(back, j);
    }

    #[test]
    fn truncated_journal_is_rejected() {
        let bytes = encode(&fixture());
        let cut = bytes.len().saturating_sub(2);
        let mut cursor = Cursor::new(bytes.get(0..cut).unwrap_or(&[]).to_vec());
        let r: Result<FixtureJournal> = read_value(&mut cursor);
        assert!(r.is_err());
    }

    #[test]
    fn empty_stream_is_rejected() {
        let mut cursor = Cursor::new(Vec::new());
        let r: Result<FixtureJournal> = read_value(&mut cursor);
        assert!(r.is_err());
    }

    #[test]
    fn foreign_magic_is_rejected() {
        let mut bytes = encode(&fixture());
        if let Some(b) = bytes.first_mut() {
            *b = b.wrapping_add(1);
        }
        let mut cursor = Cursor::new(bytes);
        let r: Result<FixtureJournal> = read_value(&mut cursor);
        assert!(r.is_err());
    }

    #[test]
    fn corrupted_journal_payload_is_rejected() {
        let mut bytes = encode(&fixture());
        let last = bytes.len().saturating_sub(1);
        if let Some(b) = bytes.get_mut(last) {
            *b = b.wrapping_add(1);
        }
        let mut cursor = Cursor::new(bytes);
        let r: Result<FixtureJournal> = read_value(&mut cursor);
        assert!(r.is_err());
    }

    #[test]
    fn unknown_journal_version_is_rejected() {
        let j = fixture();
        let root = serde_json::to_value(&j).unwrap();
        let payload = encode_value(&root).unwrap();
        let mut buf: Vec<u8> = Vec::new();
        write_frame(
            &JOURNAL_MAGIC,
            SCHEMA_VERSION.saturating_add(1),
            &payload,
            &mut buf,
        )
        .unwrap();
        let mut cursor = Cursor::new(buf);
        let r: Result<FixtureJournal> = read_value(&mut cursor);
        assert!(r.is_err());
    }

    #[test]
    fn journal_magic_differs_from_model_magic() {
        assert_ne!(JOURNAL_MAGIC, crate::versioning::MODEL_MAGIC);
    }
}
