// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-testkit (уровень 8)
// Файл   : src/golden.rs
// Назначение: эталонные файлы решения: версионированный текстовый формат,
//             сравнение с допуском, обновление только по флагу окружения.
// Purpose   : golden solution files: a versioned text format, tolerance-aware
//             comparison, updates only under an environment flag.
//
// Математика: MATH.md §1 (допуски), §16 (подпись ветви); ENGINEERING.md B4
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! Формат эталона / Golden format:
//!
//! ```text
//! OGCS-GOLDEN 1
//! hash <u64>
//! n <usize>
//! <f64 :.17e>
//! ...
//! ```
//!
//! 17 значащих цифр обеспечивают побитовый round-trip `f64`.
//! 17 significant digits guarantee a bitwise `f64` round-trip.

use core::str::FromStr;
use ogcs_core::{Error, Result};
use ogcs_solver::SolveResult;
use std::path::PathBuf;

/// Магическая строка формата. / Format magic string.
const GOLDEN_HEADER: &str = "OGCS-GOLDEN";
/// Версия формата. / Format version.
const GOLDEN_VERSION: u32 = 1;
/// Переменная окружения с каталогом эталонов. / Environment variable for the golden directory.
const GOLDEN_DIR_ENV: &str = "OGCS_GOLDEN_DIR";
/// Переменная окружения, разрешающая перезапись. / Environment variable permitting rewrites.
const GOLDEN_UPDATE_ENV: &str = "OGCS_UPDATE_GOLDEN";
/// Каталог по умолчанию: `corpus/golden` в корне репозитория (ARCHITECTURE.md §5).
/// Default directory: `corpus/golden` at the repository root (ARCHITECTURE.md §5).
const GOLDEN_DEFAULT_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../corpus/golden");
/// Расширение файла эталона. / Golden file extension.
const GOLDEN_EXT: &str = ".golden";
/// Предел длины имени: защита от некорректного пути. / Name length cap: guards against bad paths.
const GOLDEN_MAX_NAME: usize = 128;
/// Предел числа значений: защита от повреждённого файла. / Value count cap: guards against corruption.
const GOLDEN_MAX_VALUES: usize = 1_000_000;

/// Снимок эталона: подпись ветви и вектор решения.
/// Golden snapshot: the branch signature and the solution vector.
#[derive(Clone, Debug)]
struct Golden {
    hash: u64,
    x: Vec<f64>,
}

/// Сравнивает результат с эталоном `name` с относительным допуском `tol`.
/// Compares a result against the golden `name` with relative tolerance `tol`.
///
/// # Математика / Math
/// `ENGINEERING.md` B4: `|a − b| ≤ tol·(1 + |b|)`; подпись ветви (`MATH.md` §16)
/// сравнивается точно — перескок ветви недопустим.
/// `ENGINEERING.md` B4: `|a − b| ≤ tol·(1 + |b|)`; the branch signature
/// (`MATH.md` §16) is compared exactly — a branch flip is not acceptable.
///
/// # Единицы / Units
/// `tol` безразмерный относительный допуск. / `tol` is a dimensionless relative tolerance.
///
/// # Ошибки / Errors
/// Провал сравнения, отсутствие файла или повреждённый формат — `assert!`
/// (тестовая инфраструктура, см. доку крейта).
/// A comparison failure, a missing file or a corrupt format triggers `assert!`
/// (test infrastructure, see the crate docs).
///
/// # Вырождения / Degeneracies
/// При `OGCS_UPDATE_GOLDEN=1` эталон перезаписывается, сравнение не выполняется.
/// With `OGCS_UPDATE_GOLDEN=1` the golden is rewritten and no comparison is done.
pub fn assert_matches_golden(name: &str, res: &SolveResult, tol: f64) {
    let current = golden_of(res);
    if update_enabled() {
        write_golden(name, &current);
        return;
    }
    let path = path_for(name);
    assert!(
        path.is_ok(),
        "некорректное имя эталона '{name}' / bad golden name '{name}'"
    );
    let Ok(path) = path else { return };

    let text = std::fs::read_to_string(&path);
    assert!(
        text.is_ok(),
        "эталон '{}' не прочитан ({}): {:?}; создайте его с OGCS_UPDATE_GOLDEN=1 / \
         golden '{}' unreadable ({}): {:?}; create it with OGCS_UPDATE_GOLDEN=1",
        name,
        path.display(),
        text.as_ref().err(),
        name,
        path.display(),
        text.as_ref().err(),
    );
    let Ok(text) = text else { return };

    let parsed = decode(&text);
    assert!(
        parsed.is_ok(),
        "эталон '{}' повреждён / golden '{}' is corrupt: {:?}",
        name,
        name,
        parsed.as_ref().err()
    );
    let Ok(old) = parsed else { return };

    assert_eq!(
        old.x.len(),
        current.x.len(),
        "размер решения изменился для '{name}' / solution size changed for '{name}'"
    );
    assert_eq!(
        old.hash, current.hash,
        "подпись ветви изменилась для '{name}' / branch signature changed for '{name}'"
    );
    for (i, (a, b)) in current.x.iter().zip(old.x.iter()).enumerate() {
        assert!(
            (a - b).abs() <= tol * (1.0 + b.abs()),
            "эталон '{name}', x[{i}]: получено {a}, ожидалось {b}, допуск {tol} / \
             golden '{name}', x[{i}]: got {a}, expected {b}, tol {tol}"
        );
    }
}

/// Перезаписывает эталон `name`, только если включён флаг обновления.
/// Rewrites the golden `name`, only when the update flag is enabled.
///
/// # Математика / Math
/// неприменимо / not applicable.
///
/// # Единицы / Units
/// неприменимо / not applicable.
///
/// # Ошибки / Errors
/// Без флага `OGCS_UPDATE_GOLDEN=1` — ничего не делает. Ошибка записи — `assert!`.
/// Without `OGCS_UPDATE_GOLDEN=1` it does nothing. A write failure triggers `assert!`.
///
/// # Вырождения / Degeneracies
/// Имя с разделителями пути отвергается. / A name containing path separators is rejected.
pub fn update_golden(name: &str, res: &SolveResult) {
    if !update_enabled() {
        return;
    }
    write_golden(name, &golden_of(res));
}

/// Снимок результата: единственное место, знающее поля `SolveResult`.
/// Result snapshot: the single place that knows the `SolveResult` fields.
fn golden_of(res: &SolveResult) -> Golden {
    Golden {
        hash: res.signature.hash,
        x: res.x.clone(),
    }
}

/// Флаг обновления из значения переменной окружения.
/// Update flag from an environment variable value.
fn update_flag(value: Option<&str>) -> bool {
    matches!(value, Some("1") | Some("true") | Some("yes"))
}

/// Читает флаг обновления. / Reads the update flag.
fn update_enabled() -> bool {
    update_flag(std::env::var(GOLDEN_UPDATE_ENV).ok().as_deref())
}

/// Проверяет имя эталона: только `[A-Za-z0-9_-]`.
/// Validates a golden name: only `[A-Za-z0-9_-]`.
fn valid_name(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= GOLDEN_MAX_NAME
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
}

/// Путь к файлу эталона. / Path to the golden file.
fn path_for(name: &str) -> Result<PathBuf> {
    if !valid_name(name) {
        return Err(Error::InvalidModel("testkit: golden name"));
    }
    let dir = std::env::var(GOLDEN_DIR_ENV).unwrap_or_else(|_| GOLDEN_DEFAULT_DIR.to_string());
    let mut p = PathBuf::from(dir);
    p.push(format!("{name}{GOLDEN_EXT}"));
    Ok(p)
}

/// Кодирует эталон в текст (холодный путь ввода-вывода).
/// Encodes a golden into text (cold I/O path).
fn encode(g: &Golden) -> String {
    let mut s = String::new();
    s.push_str(&format!("{GOLDEN_HEADER} {GOLDEN_VERSION}\n"));
    s.push_str(&format!("hash {}\n", g.hash));
    s.push_str(&format!("n {}\n", g.x.len()));
    for v in &g.x {
        s.push_str(&format!("{v:.17e}\n"));
    }
    s
}

/// Разбирает текст эталона. / Parses golden text.
fn decode(text: &str) -> Result<Golden> {
    let mut lines = text.lines();
    let head = lines
        .next()
        .ok_or(Error::InvalidModel("testkit: golden header"))?;
    let mut hp = head.split_whitespace();
    let magic = hp
        .next()
        .ok_or(Error::InvalidModel("testkit: golden magic"))?;
    if magic != GOLDEN_HEADER {
        return Err(Error::InvalidModel("testkit: golden magic mismatch"));
    }
    let version = parse::<u32>(
        hp.next()
            .ok_or(Error::InvalidModel("testkit: golden version"))?,
    )?;
    if version != GOLDEN_VERSION {
        return Err(Error::InvalidModel("testkit: golden version unsupported"));
    }
    let hash_line = lines
        .next()
        .ok_or(Error::InvalidModel("testkit: golden hash line"))?;
    let hash = parse::<u64>(field(hash_line, "hash")?)?;
    let n_line = lines
        .next()
        .ok_or(Error::InvalidModel("testkit: golden size line"))?;
    let n = parse::<usize>(field(n_line, "n")?)?;
    if n > GOLDEN_MAX_VALUES {
        return Err(Error::InvalidModel("testkit: golden too large"));
    }
    let mut x = Vec::with_capacity(n);
    for _ in 0..n {
        let line = lines
            .next()
            .ok_or(Error::InvalidModel("testkit: golden truncated"))?;
        x.push(parse::<f64>(line.trim())?);
    }
    Ok(Golden { hash, x })
}

/// Поле вида «ключ значение». / A "key value" field.
fn field<'a>(line: &'a str, key: &str) -> Result<&'a str> {
    let mut it = line.split_whitespace();
    let k = it
        .next()
        .ok_or(Error::InvalidModel("testkit: golden field"))?;
    if k != key {
        return Err(Error::InvalidModel("testkit: golden field name"));
    }
    it.next()
        .ok_or(Error::InvalidModel("testkit: golden field value"))
}

/// Разбор числа с типизированной ошибкой. / Number parsing with a typed error.
fn parse<T: FromStr>(s: &str) -> Result<T> {
    s.parse::<T>()
        .map_err(|_| Error::InvalidModel("testkit: golden number"))
}

/// Записывает эталон на диск. / Writes a golden to disk.
fn write_golden(name: &str, g: &Golden) {
    let path = path_for(name);
    assert!(
        path.is_ok(),
        "некорректное имя эталона '{name}' / bad golden name '{name}'"
    );
    let Ok(path) = path else { return };
    if let Some(parent) = path.parent() {
        let made = std::fs::create_dir_all(parent);
        assert!(
            made.is_ok(),
            "каталог эталонов не создан / golden directory not created: {:?}",
            made.err()
        );
    }
    let written = std::fs::write(&path, encode(g));
    assert!(
        written.is_ok(),
        "эталон '{}' не записан / golden '{}' not written: {:?}",
        name,
        name,
        written.err()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encode_decode_round_trip_is_bitwise() {
        let g = Golden {
            hash: 0xDEAD_BEEF_1234_5678,
            x: vec![0.0, -0.0, 1e-300, 1e300, core::f64::consts::PI, -1.5],
        };
        let back = decode(&encode(&g)).unwrap();
        assert_eq!(back.hash, g.hash);
        let a: Vec<u64> = g.x.iter().map(|v| v.to_bits()).collect();
        let b: Vec<u64> = back.x.iter().map(|v| v.to_bits()).collect();
        assert_eq!(a, b);
    }

    #[test]
    fn decode_rejects_wrong_magic_and_version() {
        assert!(decode("NOT-GOLDEN 1\nhash 0\nn 0\n").is_err());
        assert!(decode("OGCS-GOLDEN 99\nhash 0\nn 0\n").is_err());
        assert!(decode("").is_err());
    }

    #[test]
    fn decode_rejects_truncated_body() {
        assert!(decode("OGCS-GOLDEN 1\nhash 7\nn 2\n1.0\n").is_err());
        assert!(decode("OGCS-GOLDEN 1\nhash 7\nn 1\nabc\n").is_err());
    }

    #[test]
    fn golden_name_rejects_traversal() {
        assert!(valid_name("sketch_01-a"));
        assert!(!valid_name(""));
        assert!(!valid_name("../evil"));
        assert!(!valid_name("a/b"));
        assert!(!valid_name("a.b"));
        assert!(path_for("../evil").is_err());
    }

    #[test]
    fn update_flag_accepts_only_explicit_values() {
        assert!(update_flag(Some("1")));
        assert!(update_flag(Some("true")));
        assert!(update_flag(Some("yes")));
        assert!(!update_flag(Some("0")));
        assert!(!update_flag(Some("")));
        assert!(!update_flag(None));
    }

    #[test]
    fn empty_golden_round_trips() {
        let g = Golden { hash: 1, x: vec![] };
        let back = decode(&encode(&g)).unwrap();
        assert!(back.x.is_empty());
        assert_eq!(back.hash, 1);
    }
}
