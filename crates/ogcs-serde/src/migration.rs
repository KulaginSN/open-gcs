// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/migration.rs
// Назначение: промежуточное представление документа, пошаговые миграции и проверка дерева.
// Purpose   : intermediate document representation, stepwise migrations and tree validation.
//
// Математика: MATH.md — (формат данных; численных формул нет)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Document — непрозрачный тип контракта (DECISIONS.md Q-001); определён минимально
// работоспособно: версия плюс JSON-совместимое дерево полезной нагрузки.
// Document is an opaque contract type (DECISIONS.md Q-001); it is defined minimally and
// workably: a version plus a JSON-compatible payload tree.
//
// Обход дерева — итеративный, с явным стеком; рекурсии нет (ENGINEERING.md A9).
// The tree traversal is iterative with an explicit stack; no recursion (ENGINEERING.md A9).

use serde_json::Value;

use ogcs_core::{Error, Result};

use crate::schema::{MAX_DEPTH, MAX_NODES};
use crate::versioning::{MIN_SUPPORTED_VERSION, SCHEMA_VERSION};

/// Максимальная длина цепочки миграций за один вызов.
/// Maximum migration chain length per call.
const MAX_MIGRATION_STEPS: u32 = 64;

/// Промежуточное представление документа между форматами и версиями.
/// Intermediate document representation between formats and versions.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; дерево JSON-совместимо, числа хранятся как `f64`
/// или целые, порядок ключей детерминирован.
/// `MATH.md` — no numerical formulas; the tree is JSON-compatible, numbers are stored as
/// `f64` or integers, the key order is deterministic.
///
/// # Единицы / Units
/// Версия — безразмерный счётчик; полезная нагрузка — внутренние единицы модели.
/// The version is a dimensionless counter; the payload uses internal model units.
///
/// # Ошибки / Errors
/// Сам тип ошибок не возвращает; проверки выполняет `migrate` и `validate_document`.
/// The type itself returns no errors; checks are done by `migrate` and `validate_document`.
#[derive(Clone, Debug, PartialEq)]
pub struct Document {
    /// Версия схемы полезной нагрузки. / Schema version of the payload.
    pub version: u32,
    /// Дерево полезной нагрузки (модель или журнал). / Payload tree (model or journal).
    pub root: Value,
}

/// Функция одного шага миграции `v → v + 1`. / A single migration step function `v → v + 1`.
type MigrationStep = fn(Document) -> Result<Document>;

/// Таблица шагов миграции; для версии 1 шагов нет — это первая версия схемы.
/// Migration step table; version 1 has no steps — it is the first schema version.
const MIGRATIONS: &[(u32, MigrationStep)] = &[];

/// Пошаговая миграция документа от версии `from` к версии `to`.
/// Stepwise migration of a document from version `from` to version `to`.
///
/// # Математика / Math
/// `MATH.md` — численных формул нет; миграция монотонна по версии, откат запрещён.
/// `MATH.md` — no numerical formulas; migration is monotone in version, downgrade is forbidden.
///
/// # Единицы / Units
/// Версии — безразмерные счётчики. / Versions are dimensionless counters.
///
/// # Ошибки / Errors
/// `InvalidModel` — версия источника старше поддерживаемой, версия цели неизвестна,
/// запрошен откат, версия документа не совпадает с `from`, нет пути миграции,
/// цепочка длиннее `MAX_MIGRATION_STEPS`.
/// `InvalidModel` — the source version is older than supported, the target version is
/// unknown, a downgrade is requested, the document version differs from `from`, there is
/// no migration path, the chain is longer than `MAX_MIGRATION_STEPS`.
///
/// # Вырождения / Degeneracies
/// `from == to` — тождественное преобразование (документ возвращается без изменений).
/// `from == to` — the identity transform (the document is returned unchanged).
///
/// # Сложность / Complexity
/// O(to − from) шагов, каждый шаг ограничен размером дерева; без рекурсии.
/// O(to − from) steps, each bounded by the tree size; non-recursive.
pub fn migrate(doc: Document, from: u32, to: u32) -> Result<Document> {
    if from < MIN_SUPPORTED_VERSION {
        return Err(Error::InvalidModel(
            "serde: source schema version is too old",
        ));
    }
    if to > SCHEMA_VERSION {
        return Err(Error::InvalidModel(
            "serde: target schema version is unknown",
        ));
    }
    if from > to {
        return Err(Error::InvalidModel(
            "serde: schema downgrade is not supported",
        ));
    }
    if doc.version != from {
        return Err(Error::InvalidModel(
            "serde: document version does not match the source version",
        ));
    }
    let mut current = doc;
    let mut version = from;
    let mut steps: u32 = 0;
    while version < to {
        if steps >= MAX_MIGRATION_STEPS {
            return Err(Error::InvalidModel("serde: migration chain is too long"));
        }
        let step = MIGRATIONS
            .iter()
            .find(|(v, _)| *v == version)
            .map(|(_, f)| *f);
        let Some(f) = step else {
            return Err(Error::InvalidModel(
                "serde: no migration path between versions",
            ));
        };
        current = f(current)?;
        version = version.saturating_add(1);
        steps = steps.saturating_add(1);
    }
    current.version = to;
    Ok(current)
}

/// Проверка дерева: глубина и число узлов в пределах лимитов схемы.
/// Tree validation: depth and node count within the schema limits.
pub(crate) fn check_tree(root: &Value) -> Result<()> {
    let mut stack: Vec<(&Value, usize)> = Vec::new();
    stack.push((root, 0));
    let mut nodes: usize = 0;
    // Итеративный обход без рекурсии. / Iterative, non-recursive traversal.
    while let Some((v, depth)) = stack.pop() {
        if depth > MAX_DEPTH {
            return Err(Error::InvalidModel("serde: document nesting is too deep"));
        }
        nodes = nodes.saturating_add(1);
        if nodes > MAX_NODES {
            return Err(Error::InvalidModel("serde: document has too many nodes"));
        }
        match v {
            Value::Array(a) => {
                for item in a.iter() {
                    stack.push((item, depth.saturating_add(1)));
                }
            }
            Value::Object(o) => {
                for (_, item) in o.iter() {
                    stack.push((item, depth.saturating_add(1)));
                }
            }
            _ => {}
        }
    }
    Ok(())
}

/// Проверка документа перед десериализацией в модель или журнал.
/// Document validation before deserialization into a model or a journal.
pub(crate) fn validate_document(doc: &Document) -> Result<()> {
    if doc.version < MIN_SUPPORTED_VERSION || doc.version > SCHEMA_VERSION {
        return Err(Error::InvalidModel("serde: unsupported document version"));
    }
    check_tree(&doc.root)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Map;

    fn doc(version: u32) -> Document {
        Document {
            version,
            root: serde_json::json!({"id": 1, "name": "x"}),
        }
    }

    #[test]
    fn identity_migration_preserves_payload() {
        let d = doc(SCHEMA_VERSION);
        let out = migrate(d.clone(), SCHEMA_VERSION, SCHEMA_VERSION).unwrap();
        assert_eq!(out, d);
    }

    #[test]
    fn downgrade_is_rejected() {
        let d = doc(SCHEMA_VERSION);
        let r = migrate(d, SCHEMA_VERSION, SCHEMA_VERSION.saturating_sub(1));
        assert!(r.is_err());
    }

    #[test]
    fn unknown_target_version_is_rejected() {
        let d = doc(SCHEMA_VERSION);
        let r = migrate(d, SCHEMA_VERSION, SCHEMA_VERSION.saturating_add(1));
        assert!(r.is_err());
    }

    #[test]
    fn obsolete_source_version_is_rejected() {
        let d = doc(0);
        let r = migrate(d, 0, SCHEMA_VERSION);
        assert!(r.is_err());
    }

    #[test]
    fn mismatched_document_version_is_rejected() {
        let d = doc(SCHEMA_VERSION);
        let r = migrate(d, SCHEMA_VERSION.saturating_add(1), SCHEMA_VERSION);
        assert!(r.is_err());
    }

    #[test]
    fn validate_accepts_small_document() {
        assert!(validate_document(&doc(SCHEMA_VERSION)).is_ok());
    }

    #[test]
    fn validate_rejects_unsupported_version() {
        let mut d = doc(SCHEMA_VERSION);
        d.version = SCHEMA_VERSION.saturating_add(1);
        assert!(validate_document(&d).is_err());
    }

    #[test]
    fn check_tree_accepts_scalars_and_empty_containers() {
        assert!(check_tree(&Value::Null).is_ok());
        assert!(check_tree(&Value::Array(Vec::new())).is_ok());
        assert!(check_tree(&Value::Object(Map::new())).is_ok());
    }

    #[test]
    fn check_tree_rejects_excessive_depth_without_recursion() {
        let mut v = Value::Null;
        for _ in 0..=MAX_DEPTH.saturating_add(2) {
            let mut m = Map::new();
            m.insert("n".to_owned(), v);
            v = Value::Object(m);
        }
        assert!(check_tree(&v).is_err());
    }

    #[test]
    fn check_tree_accepts_depth_at_limit() {
        let mut v = Value::Null;
        for _ in 0..MAX_DEPTH {
            v = Value::Array(vec![v]);
        }
        assert!(check_tree(&v).is_ok());
    }

    #[test]
    fn check_tree_accepts_wide_arrays() {
        let v = Value::Array((0..1000).map(Value::from).collect());
        assert!(check_tree(&v).is_ok());
    }
}
