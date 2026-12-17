// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-diagnostics (сквозной, базовый уровень 0)
// Файл   : src/dump.rs
// Назначение: детерминированный дамп сбоя для ogcs-replay без знания типов модели.
// Purpose   : deterministic failure dump for ogcs-replay without knowing model types.
//
// Математика: MATH.md — (наблюдаемость, формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::iteration_log::{IterEntry, IterationLog};
use ogcs_core::{hash_bytes, Error, Result};
use std::fs;
use std::path::PathBuf;

/// Магическая сигнатура бинарного дампа. / Magic signature of the binary dump.
const DUMP_MAGIC: &[u8; 8] = b"OGCSDMP1";
/// Версия формата дампа. / Dump format version.
const DUMP_FORMAT_VERSION: u32 = 1;
/// Имя каталога дампов внутри системного temp. / Dump directory name inside the system temp dir.
const DUMP_DIR_NAME: &str = "ogcs-dumps";

/// Вход автодампа: уже сериализованные байты и история итераций.
/// Failure-dump input: already serialized bytes and iteration history.
///
/// # Единицы / Units
/// Байты непрозрачны; числовые поля лога безразмерные внутренние.
/// Bytes are opaque; numeric log fields are dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Copy, Debug)]
pub struct DumpInput<'a> {
    /// Сериализованная модель. / Serialized model.
    pub model_bin: &'a [u8],
    /// Сериализованный change_set. / Serialized change_set.
    pub change_set_bin: &'a [u8],
    /// Сериализованные настройки. / Serialized settings.
    pub settings_bin: &'a [u8],
    /// История итераций. / Iteration history.
    pub log: &'a IterationLog,
}

/// Полный дамп сбоя, пригодный для регрессионного воспроизведения.
/// A complete failure dump suitable for regression replay.
///
/// # Единицы / Units
/// Байты непрозрачны; строки — UTF-8. / Bytes are opaque; strings are UTF-8.
///
/// # Ошибки / Errors
/// Тип-данные не проверяется. / The data type performs no validation.
#[derive(Clone, Debug, PartialEq)]
pub struct FailureDump {
    /// Сериализованная модель. / Serialized model.
    pub model_bin: Vec<u8>,
    /// Сериализованный change_set. / Serialized change_set.
    pub change_set_bin: Vec<u8>,
    /// Сериализованные настройки. / Serialized settings.
    pub settings_bin: Vec<u8>,
    /// История итераций. / Iteration history.
    pub log: IterationLog,
    /// Версия крейта/формата. / Version of the producing crate/format.
    pub version: String,
    /// Текст ошибки. / Error text.
    pub error: String,
}

/// Записывает дамп сбоя и возвращает путь к файлу.
/// Writes a failure dump and returns the file path.
///
/// Формат: собственный бинарный `OGCSDMP1`, без внешних зависимостей.
/// Имя файла — хеш содержимого, поэтому одинаковый вход даёт одинаковое имя.
/// Format: a custom binary `OGCSDMP1`, no external dependencies. The file name
/// is a content hash, so identical input yields an identical name.
///
/// # Ошибки / Errors
/// `Error::InvalidModel` — не удалось создать каталог или записать файл
/// (в `ogcs_core::Error` нет отдельного IO-варианта).
/// `Error::InvalidModel` — failed to create the directory or write the file
/// (`ogcs_core::Error` has no dedicated IO variant).
///
/// # Сложность / Complexity
/// O(размера входа), один проход кодирования и одна запись.
/// O(input size), one encoding pass and one write.
pub fn dump_on_failure(input: &DumpInput, err: &Error) -> Result<PathBuf> {
    let dump = FailureDump {
        model_bin: input.model_bin.to_vec(),
        change_set_bin: input.change_set_bin.to_vec(),
        settings_bin: input.settings_bin.to_vec(),
        log: input.log.clone(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        error: err.to_string(),
    };
    let bytes = encode_dump(&dump);
    let hash = hash_bytes(&bytes);
    let dir = std::env::temp_dir().join(DUMP_DIR_NAME);
    fs::create_dir_all(&dir)
        .map_err(|_| Error::InvalidModel("diagnostics dump: cannot create dump directory"))?;
    let path = dir.join(format!("ogcs-failure-{hash:016x}.dump"));
    fs::write(&path, &bytes)
        .map_err(|_| Error::InvalidModel("diagnostics dump: cannot write dump file"))?;
    Ok(path)
}

/// Кодирует дамп в детерминированный бинарный формат.
/// Encodes the dump into a deterministic binary format.
fn encode_dump(dump: &FailureDump) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(DUMP_MAGIC);
    put_u32(&mut out, DUMP_FORMAT_VERSION);
    put_bytes(&mut out, &dump.model_bin);
    put_bytes(&mut out, &dump.change_set_bin);
    put_bytes(&mut out, &dump.settings_bin);
    put_str(&mut out, &dump.version);
    put_str(&mut out, &dump.error);
    put_log(&mut out, &dump.log);
    out
}

/// Декодирует дамп сбоя, записанный [`dump_on_failure`].
/// Decodes a failure dump written by [`dump_on_failure`].
///
/// # Математика / Math
/// неприменимо / not applicable.
///
/// # Единицы / Units
/// Байты непрозрачны; строки — UTF-8.
/// Bytes are opaque; strings are UTF-8.
///
/// # Ошибки / Errors
/// `InvalidModel` — чужая магия, неподдерживаемая версия формата, обрезанный
/// поток, неверная UTF-8 или лишние байты в конце.
/// `InvalidModel` — foreign magic, unsupported format version, a truncated
/// stream, invalid UTF-8 or trailing bytes at the end.
///
/// # Сложность / Complexity
/// O(размер дампа); итеративно, без рекурсии.
/// O(dump size); iterative, no recursion.
pub fn decode_dump(bytes: &[u8]) -> Result<FailureDump> {
    let mut r = Reader { bytes, pos: 0 };
    if r.take(DUMP_MAGIC.len())? != DUMP_MAGIC.as_slice() {
        return Err(Error::InvalidModel("diagnostics dump: bad magic"));
    }
    if r.u32()? != DUMP_FORMAT_VERSION {
        return Err(Error::InvalidModel(
            "diagnostics dump: unsupported format version",
        ));
    }
    let model_bin = r.bytes()?.to_vec();
    let change_set_bin = r.bytes()?.to_vec();
    let settings_bin = r.bytes()?.to_vec();
    let version = r.string()?;
    let error = r.string()?;
    let log = r.log()?;
    if r.pos != bytes.len() {
        return Err(Error::InvalidModel("diagnostics dump: trailing bytes"));
    }
    Ok(FailureDump {
        model_bin,
        change_set_bin,
        settings_bin,
        log,
        version,
        error,
    })
}

/// Курсор чтения дампа с проверкой границ. / Bounds-checked dump cursor.
struct Reader<'a> {
    /// Исходные байты. / The source bytes.
    bytes: &'a [u8],
    /// Текущая позиция. / The current position.
    pos: usize,
}

impl<'a> Reader<'a> {
    /// Читает `n` байт или отказывает на обрезке. / Reads `n` bytes or fails on truncation.
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or(Error::InvalidModel("diagnostics dump: truncated"))?;
        let slice = self
            .bytes
            .get(self.pos..end)
            .ok_or(Error::InvalidModel("diagnostics dump: truncated"))?;
        self.pos = end;
        Ok(slice)
    }

    /// Читает u32 little-endian. / Reads a little-endian u32.
    fn u32(&mut self) -> Result<u32> {
        let b = self.take(4)?;
        let arr = <[u8; 4]>::try_from(b)
            .map_err(|_| Error::InvalidModel("diagnostics dump: truncated"))?;
        Ok(u32::from_le_bytes(arr))
    }

    /// Читает u64 little-endian. / Reads a little-endian u64.
    fn u64(&mut self) -> Result<u64> {
        let b = self.take(8)?;
        let arr = <[u8; 8]>::try_from(b)
            .map_err(|_| Error::InvalidModel("diagnostics dump: truncated"))?;
        Ok(u64::from_le_bytes(arr))
    }

    /// Читает f64 как биты little-endian. / Reads an f64 as little-endian bits.
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_bits(self.u64()?))
    }

    /// Читает блок байт с длиной. / Reads a length-prefixed byte block.
    fn bytes(&mut self) -> Result<&'a [u8]> {
        let len = self.u64()?;
        let len = usize::try_from(len)
            .map_err(|_| Error::InvalidModel("diagnostics dump: size overflow"))?;
        self.take(len)
    }

    /// Читает UTF-8 строку. / Reads a UTF-8 string.
    fn string(&mut self) -> Result<String> {
        let raw = self.bytes()?;
        String::from_utf8(raw.to_vec())
            .map_err(|_| Error::InvalidModel("diagnostics dump: invalid utf-8"))
    }

    /// Читает журнал итераций. / Reads the iteration log.
    fn log(&mut self) -> Result<IterationLog> {
        let count = self.u64()?;
        let count = usize::try_from(count)
            .map_err(|_| Error::InvalidModel("diagnostics dump: size overflow"))?;
        const ENTRY_SIZE: usize = 4 + 4 + 8 + 8 + 8 + 8;
        let remaining = self.bytes.len().saturating_sub(self.pos);
        if count.saturating_mul(ENTRY_SIZE) > remaining {
            return Err(Error::InvalidModel("diagnostics dump: truncated"));
        }
        let mut entries = Vec::with_capacity(count);
        for _ in 0..count {
            entries.push(IterEntry {
                block: self.u32()?,
                iter: self.u32()?,
                residual: self.f64()?,
                lambda: self.f64()?,
                step: self.f64()?,
                x_hash: self.u64()?,
            });
        }
        Ok(IterationLog { entries })
    }
}

/// Пишет длину и байты. / Writes length and bytes.
fn put_bytes(out: &mut Vec<u8>, bytes: &[u8]) {
    put_u64(out, u64::try_from(bytes.len()).unwrap_or(u64::MAX));
    out.extend_from_slice(bytes);
}

/// Пишет UTF-8 строку как байты. / Writes a UTF-8 string as bytes.
fn put_str(out: &mut Vec<u8>, s: &str) {
    put_bytes(out, s.as_bytes());
}

/// Пишет лог итераций. / Writes the iteration log.
fn put_log(out: &mut Vec<u8>, log: &IterationLog) {
    put_u64(out, u64::try_from(log.entries.len()).unwrap_or(u64::MAX));
    for e in &log.entries {
        put_u32(out, e.block);
        put_u32(out, e.iter);
        put_f64(out, e.residual);
        put_f64(out, e.lambda);
        put_f64(out, e.step);
        put_u64(out, e.x_hash);
    }
}

/// Пишет u32 little-endian. / Writes little-endian u32.
fn put_u32(out: &mut Vec<u8>, v: u32) {
    out.extend_from_slice(&v.to_le_bytes());
}

/// Пишет u64 little-endian. / Writes little-endian u64.
fn put_u64(out: &mut Vec<u8>, v: u64) {
    out.extend_from_slice(&v.to_le_bytes());
}

/// Пишет f64 как биты little-endian. / Writes f64 as little-endian bits.
fn put_f64(out: &mut Vec<u8>, v: f64) {
    out.extend_from_slice(&v.to_bits().to_le_bytes());
}

#[cfg(test)]
mod tests {
    use super::{dump_on_failure, DumpInput, FailureDump, DUMP_MAGIC};
    use crate::iteration_log::{IterEntry, IterationLog};
    use ogcs_core::Error;
    use std::fs;

    #[test]
    fn dump_on_failure_writes_magic_file() {
        let mut log = IterationLog::default();
        log.push(IterEntry {
            block: 1,
            iter: 2,
            residual: 0.5,
            lambda: 0.01,
            step: 0.25,
            x_hash: 42,
        });
        let input = DumpInput {
            model_bin: &[1, 2, 3],
            change_set_bin: &[4, 5],
            settings_bin: &[6],
            log: &log,
        };
        let path = dump_on_failure(&input, &Error::InvalidModel("test failure")).unwrap();
        let bytes = fs::read(&path).unwrap();
        assert!(bytes.starts_with(DUMP_MAGIC));
        let text = String::from_utf8_lossy(&bytes);
        assert!(text.contains("test failure"));
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn failure_dump_fields_are_assignable() {
        let d = FailureDump {
            model_bin: vec![1],
            change_set_bin: vec![2],
            settings_bin: vec![3],
            log: IterationLog::default(),
            version: "0.0.0".to_string(),
            error: "e".to_string(),
        };
        assert_eq!(d.model_bin, vec![1]);
        assert_eq!(d.version, "0.0.0");
    }

    #[test]
    fn decode_dump_round_trips() {
        let mut log = IterationLog::default();
        log.push(IterEntry {
            block: 1,
            iter: 2,
            residual: 0.5,
            lambda: 0.01,
            step: 0.25,
            x_hash: 42,
        });
        let dump = FailureDump {
            model_bin: vec![1, 2, 3],
            change_set_bin: vec![4],
            settings_bin: vec![5],
            log,
            version: "0.1.0".to_string(),
            error: "boom".to_string(),
        };
        let bytes = super::encode_dump(&dump);
        assert_eq!(super::decode_dump(&bytes).unwrap(), dump);
        assert!(super::decode_dump(&bytes[..bytes.len() - 1]).is_err());
        assert!(super::decode_dump(&[0u8; 4]).is_err());
    }

    #[test]
    fn dump_input_is_copy() {
        let log = IterationLog::default();
        let a = DumpInput {
            model_bin: &[1],
            change_set_bin: &[2],
            settings_bin: &[3],
            log: &log,
        };
        let b = a;
        assert_eq!(a.model_bin, b.model_bin);
    }
}
