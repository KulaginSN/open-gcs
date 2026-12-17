// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/binary.rs
// Назначение: компактный тегированный бинарный формат модели, кадр с CRC-32, кодек дерева.
// Purpose   : compact tagged binary model format, CRC-32 framing, tree codec.
//
// Математика: MATH.md — (формат данных; f64 хранится побитово, IEEE-754 little-endian)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Кадр: [0..8) магия, [8..12) версия u32 LE, [12..16) длина u32 LE,
//       [16..20) CRC-32 полезного груза u32 LE, далее полезный груз.
// Frame: [0..8) magic, [8..12) version u32 LE, [12..16) length u32 LE,
//        [16..20) payload CRC-32 u32 LE, then the payload.
//
// Обход дерева — итеративный, с явным стеком (ENGINEERING.md A9); рекурсии нет.
// Tree traversal is iterative with an explicit stack (ENGINEERING.md A9); no recursion.
// Циклы ограничены размером полезного груза и лимитами схемы, поэтому Budget/Clock
// в сигнатурах контракта не участвуют.
// Loops are bounded by the payload size and schema limits, hence Budget/Clock do not
// take part in the contract signatures.

use std::io::{Cursor, Read, Write};

use serde::de::DeserializeOwned;
use serde::Serialize;
use serde_json::{Map, Number, Value};

use ogcs_core::{Error, Result};
use ogcs_model::Model;

use crate::dto::ModelDto;
use crate::migration::{check_tree, migrate, validate_document, Document};
use crate::schema::{MAX_DEPTH, MAX_NODES, MAX_PAYLOAD_BYTES};
use crate::versioning::{
    le_u32_at, CRC_OFFSET, FRAME_HEADER_LEN, LEN_OFFSET, MODEL_MAGIC, SCHEMA_VERSION,
    VERSION_OFFSET,
};

/// Тег пустого значения. / Tag of the null value.
const TAG_NULL: u8 = 0;
/// Тег логического «ложь». / Tag of boolean false.
const TAG_FALSE: u8 = 1;
/// Тег логического «истина». / Tag of boolean true.
const TAG_TRUE: u8 = 2;
/// Тег беззнакового целого (варинт ULEB128). / Tag of an unsigned integer (ULEB128 varint).
const TAG_U64: u8 = 3;
/// Тег знакового целого (зигзаг + варинт). / Tag of a signed integer (zigzag + varint).
const TAG_I64: u8 = 4;
/// Тег числа двойной точности (8 байт LE). / Tag of a double (8 bytes LE).
const TAG_F64: u8 = 5;
/// Тег строки UTF-8. / Tag of a UTF-8 string.
const TAG_STR: u8 = 6;
/// Тег массива. / Tag of an array.
const TAG_ARRAY: u8 = 7;
/// Тег объекта. / Tag of an object.
const TAG_OBJECT: u8 = 8;

/// Маска младших 7 бит варинта. / Mask of the low 7 varint bits.
const VARINT_PAYLOAD_MASK: u64 = 0x7F;
/// Бит продолжения варинта. / Varint continuation bit.
const VARINT_CONTINUE: u8 = 0x80;
/// Сдвиг группы варинта. / Varint group shift.
const VARINT_SHIFT: u32 = 7;
/// Максимум байтов варинта для u64 (⌈64/7⌉). / Maximum varint bytes for u64 (⌈64/7⌉).
const VARINT_MAX_BYTES: u32 = 10;
/// Ширина машинного слова для зигзага. / Machine word width for zigzag.
const I64_SIGN_SHIFT: u32 = 63;
/// Размер числа двойной точности в байтах. / Size of a double in bytes.
const F64_BYTES: usize = 8;
/// Полином CRC-32 (IEEE 802.3, отражённый). / CRC-32 polynomial (IEEE 802.3, reflected).
const CRC32_POLY: u32 = 0xEDB8_8320;
/// Начальное и конечное значение регистра CRC-32. / Initial and final CRC-32 register value.
const CRC32_INIT: u32 = 0xFFFF_FFFF;
/// Число битов в байте для побитового CRC. / Bits per byte for the bitwise CRC.
const BITS_PER_BYTE: u32 = 8;
/// Предельная предварительная ёмкость контейнера из недоверенных данных.
/// Preallocation cap for a container coming from untrusted data.
const PREALLOC_CAP: usize = 256;

/// Быстрый компактный бинарный формат модели.
/// Fast compact binary model format.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; `f64` пишется побитово (IEEE-754, little-endian),
/// поэтому бинарный round-trip точен, включая знак нуля.
/// `MATH.md` — no numerical formulas; `f64` is written bit-exactly (IEEE-754, little-endian),
/// so the binary round-trip is exact, including the sign of zero.
///
/// # Единицы / Units
/// Байты; длина и контрольная сумма — безразмерные счётчики.
/// Bytes; the length and checksum are dimensionless counters.
///
/// # Ошибки / Errors
/// `InvalidModel` — модель не сериализуется, дерево глубже/больше лимитов схемы,
/// полезный груз больше лимита или не помещается в `u32`.
/// `InvalidModel` — the model is not serializable, the tree exceeds schema depth/node
/// limits, the payload exceeds the limit or does not fit into `u32`.
///
/// # Сложность / Complexity
/// O(N) по числу узлов дерева, итеративно, без рекурсии.
/// O(N) in the number of tree nodes, iterative, non-recursive.
pub fn to_binary(m: &Model) -> Result<Vec<u8>> {
    let dto = ModelDto::from_model(m)?;
    to_binary_value(&dto)
}

/// Чтение модели из компактного бинарного формата.
/// Reading a model from the compact binary format.
///
/// # Математика / Math
/// Проверка кадра: магия, версия, длина, CRC-32; затем каноническое дерево и миграция.
/// Frame validation: magic, version, length, CRC-32; then the canonical tree and migration.
///
/// # Единицы / Units
/// Байты. / Bytes.
///
/// # Ошибки / Errors
/// `InvalidModel` — чужая магия, обрезанный кадр, несовпадение CRC-32, неизвестная
/// версия, неизвестный тег, лишние байты, превышение лимитов схемы.
/// `InvalidModel` — foreign magic, truncated frame, CRC-32 mismatch, unknown version,
/// unknown tag, trailing bytes, schema limits exceeded.
///
/// # Сложность / Complexity
/// O(N) по размеру входа, итеративно, без рекурсии.
/// O(N) in the input size, iterative, non-recursive.
pub fn from_binary(b: &[u8]) -> Result<Model> {
    let dto: ModelDto = from_binary_bytes(b)?;
    dto.into_model()
}

/// Обобщённая запись значения в кадр (используется и для журналов).
/// Generic value writing into a frame (also used for journals).
fn to_binary_value<T: Serialize>(m: &T) -> Result<Vec<u8>> {
    let root = serde_json::to_value(m)
        .map_err(|_| Error::InvalidModel("serde: model is not binary-serializable"))?;
    let payload = encode_value(&root)?;
    let mut out: Vec<u8> = Vec::with_capacity(FRAME_HEADER_LEN.saturating_add(payload.len()));
    write_frame(&MODEL_MAGIC, SCHEMA_VERSION, &payload, &mut out)?;
    Ok(out)
}

/// Обобщённое чтение значения из кадра. / Generic value reading from a frame.
fn from_binary_bytes<T: DeserializeOwned>(b: &[u8]) -> Result<T> {
    let mut cursor = Cursor::new(b);
    let (version, payload) = read_frame(&MODEL_MAGIC, &mut cursor)?;
    let consumed = usize::try_from(cursor.position())
        .map_err(|_| Error::InvalidModel("serde: frame position overflow"))?;
    if consumed != b.len() {
        return Err(Error::InvalidModel("serde: trailing bytes after the frame"));
    }
    let root = decode_value(&payload)?;
    let doc = migrate(Document { version, root }, version, SCHEMA_VERSION)?;
    validate_document(&doc)?;
    #[cfg(feature = "debug-checks")]
    {
        let again = encode_value(&doc.root)?;
        if again != payload {
            return Err(Error::InvalidModel(
                "serde: binary payload is not canonical",
            ));
        }
    }
    serde_json::from_value(doc.root)
        .map_err(|_| Error::InvalidModel("serde: binary payload does not match the model schema"))
}

/// Запись кадра в поток. / Writing a frame into a stream.
pub(crate) fn write_frame(
    magic: &[u8; 8],
    version: u32,
    payload: &[u8],
    w: &mut dyn Write,
) -> Result<()> {
    if payload.len() > MAX_PAYLOAD_BYTES {
        return Err(Error::InvalidModel("serde: payload exceeds the size limit"));
    }
    let len = u32::try_from(payload.len())
        .map_err(|_| Error::InvalidModel("serde: payload does not fit u32"))?;
    let mut header: Vec<u8> = Vec::with_capacity(FRAME_HEADER_LEN);
    header.extend_from_slice(magic);
    header.extend_from_slice(&version.to_le_bytes());
    header.extend_from_slice(&len.to_le_bytes());
    header.extend_from_slice(&crc32(payload).to_le_bytes());
    w.write_all(&header)
        .map_err(|_| Error::InvalidModel("serde: frame header write failure"))?;
    w.write_all(payload)
        .map_err(|_| Error::InvalidModel("serde: frame payload write failure"))?;
    Ok(())
}

/// Чтение кадра из потока с проверкой магии, лимита длины и CRC-32.
/// Reading a frame from a stream with magic, length limit and CRC-32 checks.
pub(crate) fn read_frame(magic: &[u8; 8], r: &mut dyn Read) -> Result<(u32, Vec<u8>)> {
    let mut header = [0u8; FRAME_HEADER_LEN];
    r.read_exact(&mut header)
        .map_err(|_| Error::InvalidModel("serde: truncated frame header"))?;
    let got: [u8; 8] = header
        .get(0..VERSION_OFFSET)
        .ok_or(Error::InvalidModel("serde: truncated frame magic"))?
        .try_into()
        .map_err(|_| Error::InvalidModel("serde: truncated frame magic"))?;
    if &got != magic {
        return Err(Error::InvalidModel("serde: foreign frame magic"));
    }
    let version = le_u32_at(&header, VERSION_OFFSET)?;
    let len = le_u32_at(&header, LEN_OFFSET)? as usize;
    if len > MAX_PAYLOAD_BYTES {
        return Err(Error::InvalidModel("serde: payload exceeds the size limit"));
    }
    let stored_crc = le_u32_at(&header, CRC_OFFSET)?;
    let mut payload: Vec<u8> = vec![0u8; len];
    r.read_exact(&mut payload)
        .map_err(|_| Error::InvalidModel("serde: truncated frame payload"))?;
    if crc32(&payload) != stored_crc {
        return Err(Error::InvalidModel("serde: frame checksum mismatch"));
    }
    Ok((version, payload))
}

/// CRC-32 (IEEE 802.3), побитовый, без таблицы: детерминирован и не аллоцирует.
/// CRC-32 (IEEE 802.3), bitwise, table-free: deterministic and allocation-free.
pub(crate) fn crc32(data: &[u8]) -> u32 {
    let mut crc: u32 = CRC32_INIT;
    for &b in data {
        crc ^= u32::from(b);
        let mut k: u32 = 0;
        while k < BITS_PER_BYTE {
            let mask = (crc & 1).wrapping_neg();
            crc = (crc >> 1) ^ (CRC32_POLY & mask);
            k = k.saturating_add(1);
        }
    }
    crc ^ CRC32_INIT
}

/// Насыщающее преобразование usize → u64. / Saturating usize → u64 conversion.
fn u64_of(v: usize) -> u64 {
    u64::try_from(v).unwrap_or(u64::MAX)
}

/// Запись варинта ULEB128 (не более 10 байт). / Writing a ULEB128 varint (at most 10 bytes).
fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    loop {
        let byte = (v & VARINT_PAYLOAD_MASK) as u8;
        v >>= VARINT_SHIFT;
        if v == 0 {
            out.push(byte);
            break;
        }
        out.push(byte | VARINT_CONTINUE);
    }
}

/// Зигзаг-кодирование знакового целого. / Zigzag encoding of a signed integer.
fn zigzag(v: i64) -> u64 {
    ((v as u64) << 1) ^ ((v >> I64_SIGN_SHIFT) as u64)
}

/// Обратное зигзаг-преобразование. / Inverse zigzag transform.
fn unzigzag(v: u64) -> i64 {
    ((v >> 1) as i64) ^ (-((v & 1) as i64))
}

/// Запись строки: длина варинтом и байты UTF-8. / Writing a string: varint length and UTF-8 bytes.
fn put_str(out: &mut Vec<u8>, s: &str) {
    put_varint(out, u64_of(s.len()));
    out.extend_from_slice(s.as_bytes());
}

/// Запись числа с выбором наиболее компактного тега.
/// Writing a number choosing the most compact tag.
fn put_number(out: &mut Vec<u8>, n: &Number) -> Result<()> {
    if let Some(u) = n.as_u64() {
        out.push(TAG_U64);
        put_varint(out, u);
        return Ok(());
    }
    if let Some(i) = n.as_i64() {
        out.push(TAG_I64);
        put_varint(out, zigzag(i));
        return Ok(());
    }
    match n.as_f64() {
        Some(f) if f.is_finite() => {
            out.push(TAG_F64);
            out.extend_from_slice(&f.to_le_bytes());
            Ok(())
        }
        _ => Err(Error::InvalidModel(
            "serde: non-finite number cannot be encoded",
        )),
    }
}

/// Задание итеративного обхода: значение или ключ объекта.
/// Task of the iterative traversal: a value or an object key.
enum Task<'a> {
    /// Записать значение. / Write a value.
    Value(&'a Value),
    /// Записать ключ перед его значением. / Write a key before its value.
    Key(&'a str),
}

/// Кодирование дерева в компактный tagged-формат; ключи объектов — по возрастанию.
/// Encoding a tree into the compact tagged format; object keys are in ascending order.
pub(crate) fn encode_value(root: &Value) -> Result<Vec<u8>> {
    check_tree(root)?;
    let mut out: Vec<u8> = Vec::new();
    let mut stack: Vec<Task<'_>> = Vec::new();
    stack.push(Task::Value(root));
    // Итеративный обход без рекурсии. / Iterative, non-recursive traversal.
    while let Some(task) = stack.pop() {
        match task {
            Task::Key(k) => put_str(&mut out, k),
            Task::Value(Value::Null) => out.push(TAG_NULL),
            Task::Value(Value::Bool(b)) => out.push(if *b { TAG_TRUE } else { TAG_FALSE }),
            Task::Value(Value::Number(n)) => put_number(&mut out, n)?,
            Task::Value(Value::String(s)) => {
                out.push(TAG_STR);
                put_str(&mut out, s);
            }
            Task::Value(Value::Array(a)) => {
                out.push(TAG_ARRAY);
                put_varint(&mut out, u64_of(a.len()));
                for item in a.iter().rev() {
                    stack.push(Task::Value(item));
                }
            }
            Task::Value(Value::Object(o)) => {
                out.push(TAG_OBJECT);
                put_varint(&mut out, u64_of(o.len()));
                let mut ordered: Vec<(&String, &Value)> = o.iter().collect();
                // Стабильная сортировка с полным ключом. / Stable sort with a full key.
                ordered.sort_by_key(|entry| entry.0);
                for (k, val) in ordered.into_iter().rev() {
                    stack.push(Task::Value(val));
                    stack.push(Task::Key(k));
                }
            }
        }
    }
    Ok(out)
}

/// Курсор чтения с проверкой границ. / Bounds-checked reading cursor.
struct Reader<'a> {
    /// Полезный груз. / The payload.
    buf: &'a [u8],
    /// Текущая позиция. / Current position.
    pos: usize,
}

impl Reader<'_> {
    /// Остаток байтов. / Remaining byte count.
    fn remaining(&self) -> usize {
        self.buf.len().saturating_sub(self.pos)
    }

    /// Взять срез длины `n`. / Take a slice of length `n`.
    fn take(&mut self, n: usize) -> Result<&[u8]> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or(Error::InvalidModel("serde: payload offset overflow"))?;
        let s = self
            .buf
            .get(self.pos..end)
            .ok_or(Error::InvalidModel("serde: truncated payload"))?;
        self.pos = end;
        Ok(s)
    }

    /// Прочитать один байт. / Read a single byte.
    fn byte(&mut self) -> Result<u8> {
        let s = self.take(1)?;
        match s.first() {
            Some(&b) => Ok(b),
            None => Err(Error::InvalidModel("serde: truncated payload")),
        }
    }

    /// Прочитать варинт ULEB128 с защитой от переполнения.
    /// Read a ULEB128 varint with overflow protection.
    fn varint(&mut self) -> Result<u64> {
        let mut acc: u64 = 0;
        let mut shift: u32 = 0;
        let mut k: u32 = 0;
        while k < VARINT_MAX_BYTES {
            let b = self.byte()?;
            let payload = u64::from(b & (VARINT_CONTINUE ^ 0xFF));
            let part = payload
                .checked_shl(shift)
                .ok_or(Error::InvalidModel("serde: varint overflow"))?;
            if (part >> shift) != payload {
                return Err(Error::InvalidModel("serde: varint overflow"));
            }
            acc |= part;
            k = k.saturating_add(1);
            if b & VARINT_CONTINUE == 0 {
                return Ok(acc);
            }
            shift = shift.saturating_add(VARINT_SHIFT);
        }
        Err(Error::InvalidModel("serde: varint is too long"))
    }

    /// Прочитать длину контейнера, не превышающую остаток байтов.
    /// Read a container length not exceeding the remaining bytes.
    fn count(&mut self) -> Result<usize> {
        let n = usize::try_from(self.varint()?)
            .map_err(|_| Error::InvalidModel("serde: container length overflow"))?;
        if n > self.remaining() {
            return Err(Error::InvalidModel(
                "serde: container length exceeds payload",
            ));
        }
        Ok(n)
    }

    /// Прочитать число двойной точности. / Read a double.
    fn f64(&mut self) -> Result<f64> {
        let s = self.take(F64_BYTES)?;
        let a: [u8; F64_BYTES] = s
            .try_into()
            .map_err(|_| Error::InvalidModel("serde: truncated f64"))?;
        Ok(f64::from_le_bytes(a))
    }

    /// Прочитать строку UTF-8. / Read a UTF-8 string.
    fn string(&mut self) -> Result<String> {
        let n = usize::try_from(self.varint()?)
            .map_err(|_| Error::InvalidModel("serde: string length overflow"))?;
        let s = self.take(n)?;
        let text = core::str::from_utf8(s)
            .map_err(|_| Error::InvalidModel("serde: invalid utf-8 in payload"))?;
        Ok(String::from(text))
    }
}

/// Кадр итеративного декодера: массив или объект.
/// Frame of the iterative decoder: an array or an object.
enum Frame {
    /// Массив с ожидаемым числом элементов. / Array with the expected element count.
    Array {
        /// Сколько элементов ещё ожидается. / How many elements are still expected.
        remaining: usize,
        /// Уже прочитанные элементы. / Already read elements.
        items: Vec<Value>,
    },
    /// Объект с ожидаемым числом пар. / Object with the expected pair count.
    Object {
        /// Сколько пар ещё ожидается. / How many pairs are still expected.
        remaining: usize,
        /// Уже прочитанные пары. / Already read pairs.
        entries: Map<String, Value>,
        /// Ключ, для которого ожидается значение. / Key whose value is expected.
        key: Option<String>,
    },
}

/// Декодирование полезного груза в дерево; итеративно, с лимитами глубины и узлов.
/// Decoding a payload into a tree; iterative, with depth and node limits.
pub(crate) fn decode_value(payload: &[u8]) -> Result<Value> {
    if payload.len() > MAX_PAYLOAD_BYTES {
        return Err(Error::InvalidModel("serde: payload exceeds the size limit"));
    }
    let mut r = Reader {
        buf: payload,
        pos: 0,
    };
    let mut stack: Vec<Frame> = Vec::new();
    let mut nodes: usize = 0;
    let mut pending: Option<Value> = None;
    // Итеративный обход без рекурсии. / Iterative, non-recursive traversal.
    loop {
        let value = match pending.take() {
            Some(v) => v,
            None => {
                let tag = r.byte()?;
                match tag {
                    TAG_NULL => Value::Null,
                    TAG_FALSE => Value::Bool(false),
                    TAG_TRUE => Value::Bool(true),
                    TAG_U64 => Value::Number(r.varint()?.into()),
                    TAG_I64 => Value::Number(unzigzag(r.varint()?).into()),
                    TAG_F64 => {
                        let f = r.f64()?;
                        match Number::from_f64(f) {
                            Some(n) => Value::Number(n),
                            None => {
                                return Err(Error::InvalidModel(
                                    "serde: non-finite number in payload",
                                ))
                            }
                        }
                    }
                    TAG_STR => Value::String(r.string()?),
                    TAG_ARRAY => {
                        let n = r.count()?;
                        if n == 0 {
                            Value::Array(Vec::new())
                        } else {
                            if stack.len() >= MAX_DEPTH {
                                return Err(Error::InvalidModel(
                                    "serde: payload nesting is too deep",
                                ));
                            }
                            stack.push(Frame::Array {
                                remaining: n,
                                items: Vec::with_capacity(n.min(PREALLOC_CAP)),
                            });
                            continue;
                        }
                    }
                    TAG_OBJECT => {
                        let n = r.count()?;
                        if n == 0 {
                            Value::Object(Map::new())
                        } else {
                            if stack.len() >= MAX_DEPTH {
                                return Err(Error::InvalidModel(
                                    "serde: payload nesting is too deep",
                                ));
                            }
                            let key = r.string()?;
                            stack.push(Frame::Object {
                                remaining: n,
                                entries: Map::new(),
                                key: Some(key),
                            });
                            continue;
                        }
                    }
                    _ => return Err(Error::InvalidModel("serde: unknown binary tag")),
                }
            }
        };

        nodes = nodes.saturating_add(1);
        if nodes > MAX_NODES {
            return Err(Error::InvalidModel("serde: payload has too many nodes"));
        }

        let Some(parent) = stack.last_mut() else {
            if r.pos != payload.len() {
                return Err(Error::InvalidModel("serde: trailing bytes in payload"));
            }
            return Ok(value);
        };

        let mut finished: Option<Value> = None;
        match parent {
            Frame::Array { remaining, items } => {
                items.push(value);
                *remaining = remaining.saturating_sub(1);
                if *remaining == 0 {
                    finished = Some(Value::Array(std::mem::take(items)));
                }
            }
            Frame::Object {
                remaining,
                entries,
                key,
            } => {
                let Some(k) = key.take() else {
                    return Err(Error::InvalidModel("serde: object key is missing"));
                };
                entries.insert(k, value);
                *remaining = remaining.saturating_sub(1);
                if *remaining == 0 {
                    finished = Some(Value::Object(std::mem::take(entries)));
                }
            }
        }

        if let Some(v) = finished {
            stack.pop();
            pending = Some(v);
        } else if let Some(Frame::Object { key, .. }) = stack.last_mut() {
            *key = Some(r.string()?);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::versioning::MAGIC_LEN;
    use proptest::prelude::*;
    use serde::Deserialize;

    #[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
    struct Fixture {
        id: u32,
        name: String,
        values: Vec<f64>,
        flag: bool,
        nested: Vec<Inner>,
    }

    #[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
    struct Inner {
        k: String,
        v: i64,
    }

    fn fixture() -> Fixture {
        Fixture {
            id: 7,
            name: "sketch".to_owned(),
            values: vec![0.0, -0.0, 0.1, 1.0e-300, 1.0e300, -12.5],
            flag: true,
            nested: vec![
                Inner {
                    k: "a".to_owned(),
                    v: -1,
                },
                Inner {
                    k: "b".to_owned(),
                    v: i64::MAX,
                },
            ],
        }
    }

    fn tree_fixture() -> Value {
        serde_json::json!({
            "b": [1, 2, 3],
            "a": {"z": null, "y": true, "x": -5},
            "c": "текст",
            "d": 1.25
        })
    }

    #[test]
    fn varint_round_trips_boundary_values() {
        for v in [0u64, 1, 127, 128, 300, u64::MAX] {
            let mut buf = Vec::new();
            put_varint(&mut buf, v);
            let mut r = Reader { buf: &buf, pos: 0 };
            assert_eq!(r.varint().unwrap(), v);
            assert_eq!(r.remaining(), 0);
        }
    }

    #[test]
    fn varint_rejects_overlong_encoding() {
        let buf = [VARINT_CONTINUE; 12];
        let mut r = Reader { buf: &buf, pos: 0 };
        assert!(r.varint().is_err());
    }

    #[test]
    fn varint_rejects_overflowing_bits() {
        // 10-й байт с значением > 1 выходит за 64 бита. / A 10th byte > 1 exceeds 64 bits.
        let buf = [
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            VARINT_CONTINUE,
            0x7F,
        ];
        let mut r = Reader { buf: &buf, pos: 0 };
        assert!(r.varint().is_err());
    }

    #[test]
    fn zigzag_round_trips_signed_extremes() {
        for v in [0i64, -1, 1, -2, i64::MIN, i64::MAX] {
            assert_eq!(unzigzag(zigzag(v)), v);
        }
    }

    #[test]
    fn crc32_matches_known_vector() {
        assert_eq!(crc32(b"123456789"), 0xCBF4_3926);
        assert_eq!(crc32(b""), 0);
    }

    #[test]
    fn tree_round_trips_through_codec() {
        let v = tree_fixture();
        let bytes = encode_value(&v).unwrap();
        let back = decode_value(&bytes).unwrap();
        assert_eq!(v, back);
    }

    #[test]
    fn encoding_is_deterministic_for_key_insertion_order() {
        let mut a = Map::new();
        a.insert("a".to_owned(), Value::from(1));
        a.insert("b".to_owned(), Value::from(2));
        let mut b = Map::new();
        b.insert("b".to_owned(), Value::from(2));
        b.insert("a".to_owned(), Value::from(1));
        assert_eq!(
            encode_value(&Value::Object(a)).unwrap(),
            encode_value(&Value::Object(b)).unwrap()
        );
    }

    #[test]
    fn empty_containers_round_trip() {
        let v = serde_json::json!({"arr": [], "obj": {}});
        let bytes = encode_value(&v).unwrap();
        assert_eq!(decode_value(&bytes).unwrap(), v);
    }

    #[test]
    fn decode_rejects_unknown_tag() {
        assert!(decode_value(&[0xFF]).is_err());
    }

    #[test]
    fn decode_rejects_truncated_payload() {
        let bytes = encode_value(&tree_fixture()).unwrap();
        let cut = bytes.len().saturating_sub(1);
        assert!(decode_value(bytes.get(0..cut).unwrap_or(&[])).is_err());
    }

    #[test]
    fn decode_rejects_trailing_bytes() {
        let mut bytes = encode_value(&Value::from(1u64)).unwrap();
        bytes.push(TAG_NULL);
        assert!(decode_value(&bytes).is_err());
    }

    #[test]
    fn decode_rejects_container_length_beyond_payload() {
        let mut bytes = vec![TAG_ARRAY];
        put_varint(&mut bytes, 1_000_000);
        assert!(decode_value(&bytes).is_err());
    }

    #[test]
    fn encode_rejects_excessive_depth() {
        let mut v = Value::Null;
        for _ in 0..=MAX_DEPTH.saturating_add(2) {
            let mut m = Map::new();
            m.insert("n".to_owned(), v);
            v = Value::Object(m);
        }
        assert!(encode_value(&v).is_err());
    }

    #[test]
    fn decode_rejects_excessive_depth() {
        let mut bytes: Vec<u8> = Vec::new();
        for _ in 0..=MAX_DEPTH.saturating_add(1) {
            bytes.push(TAG_ARRAY);
            bytes.push(1);
        }
        bytes.push(TAG_NULL);
        assert!(decode_value(&bytes).is_err());
    }

    #[test]
    fn model_round_trip_preserves_float_bits() {
        let f = fixture();
        let bytes = to_binary_value(&f).unwrap();
        let back: Fixture = from_binary_bytes(&bytes).unwrap();
        assert_eq!(back.id, f.id);
        let a: Vec<u64> = f.values.iter().map(|v| v.to_bits()).collect();
        let b: Vec<u64> = back.values.iter().map(|v| v.to_bits()).collect();
        assert_eq!(a, b);
        assert_eq!(back, f);
    }

    #[test]
    fn json_ogb_json_round_trip_preserves_awkward_float_bits() {
        // Неудобные float: кратчайшая запись, субнормали, края диапазона, соседние ULP.
        // Awkward floats: shortest repr, subnormals, range edges, neighbouring ULPs.
        let f = Fixture {
            id: 11,
            name: "floats".to_owned(),
            values: vec![
                0.1,
                0.2,
                0.300_000_000_000_000_04,
                1.0 / 3.0,
                0.199_999_999_999_999_98,
                1.000_000_000_000_000_2,
                9007199254740993.0,
                f64::MIN_POSITIVE,
                f64::from_bits(1),
                f64::from_bits(f64::MIN_POSITIVE.to_bits() - 1),
                2.225_073_858_507_201e-308,
                1.0e-300,
                1.0e300,
                -1.234_567_890_123_456_7e-200,
                f64::MAX,
            ],
            flag: false,
            nested: Vec::new(),
        };
        let json = crate::json::to_json_value(&f, false).unwrap();
        let parsed: Fixture = crate::json::from_json_str(&json).unwrap();
        let ogb = to_binary_value(&parsed).unwrap();
        let from_ogb: Fixture = from_binary_bytes(&ogb).unwrap();
        let json2 = crate::json::to_json_value(&from_ogb, false).unwrap();
        let back: Fixture = crate::json::from_json_str(&json2).unwrap();
        let expected: Vec<u64> = f.values.iter().map(|v| v.to_bits()).collect();
        let got: Vec<u64> = back.values.iter().map(|v| v.to_bits()).collect();
        assert_eq!(expected, got);
        assert_eq!(back, f);
    }

    #[test]
    fn binary_encoding_is_deterministic() {
        let f = fixture();
        assert_eq!(to_binary_value(&f).unwrap(), to_binary_value(&f).unwrap());
    }

    #[test]
    fn from_binary_rejects_foreign_magic() {
        let mut bytes = to_binary_value(&fixture()).unwrap();
        if let Some(b) = bytes.first_mut() {
            *b = b.wrapping_add(1);
        }
        let r: Result<Fixture> = from_binary_bytes(&bytes);
        assert!(r.is_err());
    }

    #[test]
    fn from_binary_rejects_corrupted_payload() {
        let mut bytes = to_binary_value(&fixture()).unwrap();
        let last = bytes.len().saturating_sub(1);
        if let Some(b) = bytes.get_mut(last) {
            *b = b.wrapping_add(1);
        }
        let r: Result<Fixture> = from_binary_bytes(&bytes);
        assert!(r.is_err());
    }

    #[test]
    fn from_binary_rejects_truncated_frame() {
        let bytes = to_binary_value(&fixture()).unwrap();
        let cut = bytes.len().saturating_sub(3);
        let r: Result<Fixture> = from_binary_bytes(bytes.get(0..cut).unwrap_or(&[]));
        assert!(r.is_err());
    }

    #[test]
    fn from_binary_rejects_trailing_bytes() {
        let mut bytes = to_binary_value(&fixture()).unwrap();
        bytes.push(0);
        let r: Result<Fixture> = from_binary_bytes(&bytes);
        assert!(r.is_err());
    }

    #[test]
    fn from_binary_rejects_unknown_version() {
        let f = fixture();
        let root = serde_json::to_value(&f).unwrap();
        let payload = encode_value(&root).unwrap();
        let mut bytes: Vec<u8> = Vec::new();
        write_frame(
            &MODEL_MAGIC,
            SCHEMA_VERSION.saturating_add(1),
            &payload,
            &mut bytes,
        )
        .unwrap();
        let r: Result<Fixture> = from_binary_bytes(&bytes);
        assert!(r.is_err());
    }

    #[test]
    fn frame_header_layout_is_stable() {
        let f = fixture();
        let bytes = to_binary_value(&f).unwrap();
        assert_eq!(
            bytes.get(0..MAGIC_LEN).unwrap_or(&[]),
            MODEL_MAGIC.as_slice()
        );
        assert_eq!(le_u32_at(&bytes, VERSION_OFFSET).unwrap(), SCHEMA_VERSION);
        let len = le_u32_at(&bytes, LEN_OFFSET).unwrap() as usize;
        assert_eq!(bytes.len(), FRAME_HEADER_LEN.saturating_add(len));
    }

    proptest! {
        #[test]
        fn random_varints_round_trip(seed in 0u64..100_000) {
            let mut buf = Vec::new();
            put_varint(&mut buf, seed);
            let mut r = Reader { buf: &buf, pos: 0 };
            prop_assert_eq!(r.varint().unwrap(), seed);
            prop_assert_eq!(r.remaining(), 0);
        }

        #[test]
        fn random_signed_values_round_trip(seed in -100_000i64..100_000) {
            prop_assert_eq!(unzigzag(zigzag(seed)), seed);
        }
    }
}
