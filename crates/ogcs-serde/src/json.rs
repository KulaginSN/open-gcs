// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/json.rs
// Назначение: читаемый JSON-формат модели с конвертом версии и миграцией при чтении.
// Purpose   : readable JSON model format with a version envelope and migration on read.
//
// Математика: MATH.md — (формат данных; f64 печатается кратко и восстанавливается точно)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Конверт: { "schema_version": u32, "format": "ogcs-model", "model": { ... } }.
// Envelope: { "schema_version": u32, "format": "ogcs-model", "model": { ... } }.
// Неизвестные поля конверта допускаются — прямая совместимость с будущими версиями.
// Unknown envelope fields are allowed — forward compatibility with future versions.

use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use ogcs_core::{Error, Result};
use ogcs_model::Model;

use crate::dto::ModelDto;
use crate::migration::{check_tree, migrate, validate_document, Document};
use crate::schema::FORMAT_TAG;
use crate::versioning::SCHEMA_VERSION;

/// Конверт JSON-документа. / Envelope of a JSON document.
#[derive(Debug, Serialize, Deserialize)]
struct Envelope {
    /// Версия схемы полезной нагрузки. / Schema version of the payload.
    schema_version: u32,
    /// Метка формата. / Format tag.
    format: String,
    /// Дерево модели. / The model tree.
    model: Value,
}

/// Запись модели в читаемый JSON.
/// Writing a model into readable JSON.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; `f64` печатается кратчайшим представлением,
/// точно восстанавливающим значение (round-trip), но не сохраняет знак нуля
/// и не поддерживает не-конечные значения (модель их не допускает).
/// `MATH.md` — no numerical formulas; `f64` is printed in the shortest form that
/// round-trips exactly, but the sign of zero is not preserved and non-finite values
/// are not supported (the model forbids them).
///
/// # Единицы / Units
/// Текст UTF-8; значения — во внутренних безразмерных единицах модели.
/// UTF-8 text; values are in the internal dimensionless model units.
///
/// # Ошибки / Errors
/// `InvalidModel` — модель не сериализуется, дерево глубже или больше лимитов схемы,
/// сбой печати JSON.
/// `InvalidModel` — the model is not serializable, the tree exceeds schema depth/node
/// limits, JSON printing failure.
///
/// # Сложность / Complexity
/// O(N) по числу узлов дерева; обход дерева — итеративный, без рекурсии.
/// O(N) in the number of tree nodes; the tree traversal is iterative, non-recursive.
pub fn to_json(m: &Model, pretty: bool) -> Result<String> {
    let dto = ModelDto::from_model(m)?;
    to_json_value(&dto, pretty)
}

/// Чтение модели из JSON с проверкой версии и миграцией.
/// Reading a model from JSON with a version check and migration.
///
/// # Математика / Math
/// Версия конверта мигрирует до `SCHEMA_VERSION` через `Document`.
/// The envelope version is migrated to `SCHEMA_VERSION` through `Document`.
///
/// # Единицы / Units
/// Текст UTF-8. / UTF-8 text.
///
/// # Ошибки / Errors
/// `InvalidModel` — синтаксическая ошибка, чужая метка формата, неподдерживаемая
/// версия, несовпадение полезной нагрузки со схемой модели, превышение лимитов.
/// `InvalidModel` — syntax error, foreign format tag, unsupported version, payload
/// not matching the model schema, limits exceeded.
///
/// # Сложность / Complexity
/// O(N) по размеру текста. / O(N) in the text size.
pub fn from_json(s: &str) -> Result<Model> {
    let dto: ModelDto = from_json_str(s)?;
    dto.into_model()
}

/// Обобщённая запись значения в JSON-конверт. / Generic value writing into a JSON envelope.
pub(crate) fn to_json_value<T: Serialize>(m: &T, pretty: bool) -> Result<String> {
    let root = serde_json::to_value(m)
        .map_err(|_| Error::InvalidModel("serde: model is not json-serializable"))?;
    check_tree(&root)?;
    let env = Envelope {
        schema_version: SCHEMA_VERSION,
        format: FORMAT_TAG.to_owned(),
        model: root,
    };
    if pretty {
        serde_json::to_string_pretty(&env)
            .map_err(|_| Error::InvalidModel("serde: json pretty printing failure"))
    } else {
        serde_json::to_string(&env).map_err(|_| Error::InvalidModel("serde: json printing failure"))
    }
}

/// Обобщённое чтение значения из JSON-конверта. / Generic value reading from a JSON envelope.
pub(crate) fn from_json_str<T: DeserializeOwned>(s: &str) -> Result<T> {
    let env: Envelope = serde_json::from_str(s)
        .map_err(|_| Error::InvalidModel("serde: malformed json document"))?;
    if env.format != FORMAT_TAG {
        return Err(Error::InvalidModel("serde: foreign json format tag"));
    }
    let doc = Document {
        version: env.schema_version,
        root: env.model,
    };
    let doc = migrate(doc, env.schema_version, SCHEMA_VERSION)?;
    validate_document(&doc)?;
    serde_json::from_value(doc.root)
        .map_err(|_| Error::InvalidModel("serde: json payload does not match the model schema"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::{schema, MAX_DEPTH};
    use serde_json::Map;

    #[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
    struct Fixture {
        id: u32,
        name: String,
        values: Vec<f64>,
        flag: bool,
    }

    fn fixture() -> Fixture {
        Fixture {
            id: 3,
            name: "эскиз".to_owned(),
            values: vec![0.1, 1.0e-300, 1.0e300, -12.5],
            flag: false,
        }
    }

    #[test]
    fn json_round_trips_fixture() {
        let f = fixture();
        let s = to_json_value(&f, false).unwrap();
        let back: Fixture = from_json_str(&s).unwrap();
        assert_eq!(back, f);
    }

    #[test]
    fn pretty_and_compact_carry_the_same_payload() {
        let f = fixture();
        let compact = to_json_value(&f, false).unwrap();
        let pretty = to_json_value(&f, true).unwrap();
        assert!(pretty.len() >= compact.len());
        let a: Fixture = from_json_str(&compact).unwrap();
        let b: Fixture = from_json_str(&pretty).unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn json_float_bits_round_trip() {
        let f = fixture();
        let s = to_json_value(&f, false).unwrap();
        let back: Fixture = from_json_str(&s).unwrap();
        let a: Vec<u64> = f.values.iter().map(|v| v.to_bits()).collect();
        let b: Vec<u64> = back.values.iter().map(|v| v.to_bits()).collect();
        assert_eq!(a, b);
    }

    #[test]
    fn json_encoding_is_deterministic() {
        let f = fixture();
        assert_eq!(
            to_json_value(&f, true).unwrap(),
            to_json_value(&f, true).unwrap()
        );
    }

    #[test]
    fn envelope_carries_current_version_and_format() {
        let s = to_json_value(&fixture(), false).unwrap();
        let env: Envelope = serde_json::from_str(&s).unwrap();
        assert_eq!(env.schema_version, SCHEMA_VERSION);
        assert_eq!(env.format, FORMAT_TAG);
        assert_eq!(env.schema_version, schema().version);
    }

    #[test]
    fn malformed_json_is_rejected() {
        let r: Result<Fixture> = from_json_str("{not json");
        assert!(r.is_err());
    }

    #[test]
    fn missing_envelope_fields_are_rejected() {
        let r: Result<Fixture> = from_json_str("{}");
        assert!(r.is_err());
    }

    #[test]
    fn foreign_format_tag_is_rejected() {
        let s = r#"{"schema_version":1,"format":"other","model":{}}"#;
        let r: Result<Fixture> = from_json_str(s);
        assert!(r.is_err());
    }

    #[test]
    fn future_version_is_rejected() {
        let s = r#"{"schema_version":99,"format":"ogcs-model","model":{}}"#;
        let r: Result<Fixture> = from_json_str(s);
        assert!(r.is_err());
    }

    #[test]
    fn obsolete_version_is_rejected() {
        let s = r#"{"schema_version":0,"format":"ogcs-model","model":{}}"#;
        let r: Result<Fixture> = from_json_str(s);
        assert!(r.is_err());
    }

    #[test]
    fn unknown_envelope_fields_are_tolerated() {
        let f = fixture();
        let mut env: Map<String, Value> = Map::new();
        env.insert("schema_version".to_owned(), Value::from(SCHEMA_VERSION));
        env.insert("format".to_owned(), Value::from(FORMAT_TAG));
        env.insert("model".to_owned(), serde_json::to_value(&f).unwrap());
        env.insert("future_field".to_owned(), Value::from(1));
        let s = serde_json::to_string(&Value::Object(env)).unwrap();
        let back: Fixture = from_json_str(&s).unwrap();
        assert_eq!(back, f);
    }

    #[test]
    fn excessive_depth_is_rejected_on_write() {
        let mut v = Value::Null;
        for _ in 0..=MAX_DEPTH.saturating_add(2) {
            let mut m = Map::new();
            m.insert("n".to_owned(), v);
            v = Value::Object(m);
        }
        assert!(to_json_value(&v, false).is_err());
    }

    #[test]
    fn payload_not_matching_target_type_is_rejected() {
        let s = to_json_value(&fixture(), false).unwrap();
        let r: Result<u32> = from_json_str(&s);
        assert!(r.is_err());
    }
}
