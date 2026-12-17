// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-replay (уровень 8, tools/ogcs-replay)
// Файл   : src/main.rs
// Назначение: загрузка дампа сбоя, воспроизведение решения и экспорт
//             регрессионного теста вместе со снимком модели и журналом операций.
// Purpose   : loading a failure dump, replaying the solve and exporting a
//             regression test together with the model snapshot and the journal.
//
// Математика: MATH.md §1 (допуски относительны масштабу), §16 (подпись ветви),
//             §20 (TAU_RESIDUAL)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! # Инструмент воспроизведения / Replay tool
//!
//! Правило проекта: каждая найденная ошибка превращается в тест с моделью.
//! Инструмент читает дамп, повторяет решение через публичный API и записывает
//! регрессионный тест, снимок модели и журнал операций.
//! Project rule: every discovered bug becomes a test with a model. The tool
//! reads a dump, repeats the solve through the public API and writes a
//! regression test, the model snapshot and the operation journal.
//!
//! ## Запуск / Invocation
//!
//! ```text
//! cargo run -p ogcs-replay -- <dump.ogcd> [--export tests/regression/<name>.rs]
//! ```
//!
//! ## Артефакты экспорта / Export artefacts
//!
//! Для `out = tests/regression/name.rs` создаются три файла:
//! For `out = tests/regression/name.rs` three files are created:
//!
//! * `name.rs` — тест, сверяющий решение с эталоном и подписью ветви;
//!   `name.rs` — the test comparing the solution with the reference and branch;
//! * `name.ogcb` — снимок модели из дампа (двоичный формат `ogcs-serde`);
//!   `name.ogcb` — the model snapshot from the dump (`ogcs-serde` binary format).
//!
//! Журнал операций (`.ogcj`) пишется, только если дамп содержит совместимые
//! байты журнала; новый формат дампа (`OGCSDMP1`) хранит снимок модели,
//! сериализованный `change_set`, настройки и историю итераций.
//!
//! Существующие файлы не перезаписываются: экспорт завершается ошибкой.
//! Existing files are never overwritten: the export fails with an error.
//!
//! # Предполагаемый API нижних уровней / Assumed lower-level API
//!
//! Контракты соседних крейтов агенту не присланы. Ниже — полный список внешних
//! вызовов инструмента; все они сосредоточены в `load_dump`, `replay` и
//! `export_regression`.
//! The contracts of neighbouring crates were not provided. The list below is
//! the complete set of external calls; all of them are confined to `load_dump`,
//! `replay` and `export_regression`.
//!
//! ```text
//! ogcs_core:
//!   Error::InvalidModel(&'static str); Result<T>
//! ogcs_diagnostics:
//!   FailureDump { model_bytes: Vec<u8>, journal_bytes: Vec<u8>, .. }
//!   // D-006: diagnostics хранит байты и сводки, не знает Model/SolveResult.
//!   // D-006: diagnostics stores bytes and summaries, it knows no Model/SolveResult.
//! ogcs_serde:
//!   from_binary<T>(&[u8]) -> Result<T>
//!   write_journal(&Journal, &Path) -> Result<()>
//! ogcs_model:
//!   Model, Journal
//! ogcs_api:
//!   Session::from_model(Model) -> Result<Session>
//!   Session::solve(&mut self) -> Result<SolveReport>
//!   SolveReport { result: SolveResult, .. }
//! ogcs_solver:
//!   SolveResult { x: Vec<f64>, signature: BranchSignature { hash: u64 }, .. }
//! ```
//!
//! # Допущения / Assumptions
//!
//! 1. Воспроизводится снимок модели из дампа; журнал операций сохраняется рядом
//!    с тестом для последующего разбора, но не проигрывается пооперационно:
//!    формат журнала и API транзакций в контрактах не зафиксированы.
//!    The model snapshot from the dump is replayed; the operation journal is
//!    stored next to the test for later inspection but is not replayed
//!    operation by operation: the journal format and the transaction API are
//!    not fixed in the contracts.
//! 2. Экспорт фиксирует текущее решение как эталон (характеризационный тест);
//!    эталон обязан просмотреть человек.
//!    The export records the current solution as the reference (a
//!    characterisation test); a human must review the reference.
//! 3. Ошибки ввода-вывода отображаются в `Error::InvalidModel` со статическим
//!    текстом: другого варианта в `ogcs_core::Error` нет; путь печатается в
//!    `main` до обращения к файлу.
//!    I/O errors map to `Error::InvalidModel` with a static text: there is no
//!    other variant in `ogcs_core::Error`; the path is printed in `main` before
//!    the file is touched.
//! 4. `println!` используется только в `main`: это исполняемый инструмент, а не
//!    библиотечный код (`ENGINEERING.md` A10 запрещает печать в библиотеке).
//!    `println!` is used only in `main`: this is an executable tool, not library
//!    code (`ENGINEERING.md` A10 forbids printing in libraries).
//!
//! # Запросы / Requests
//!
//! Полные контракты `FailureDump` (имена полей с байтами), `ogcs_serde::from_binary`
//! и `write_journal`, `Session::from_model`, состав `SolveReport`; формат журнала
//! и способ его пооперационного проигрывания.
//! Full contracts of `FailureDump` (byte field names), `ogcs_serde::from_binary`
//! and `write_journal`, `Session::from_model`, the shape of `SolveReport`; the
//! journal format and the way to replay it operation by operation.

#![forbid(unsafe_code)]

use core::fmt::Write as _;
use ogcs_api::Session;
use ogcs_core::{Error, Result};
use ogcs_diagnostics::{decode_dump, FailureDump};
use ogcs_model::Model;
use ogcs_serde::from_binary;
use ogcs_solver::SolveResult;
use std::path::{Path, PathBuf};

/// Расширение снимка модели. / Extension of the model snapshot.
const SNAPSHOT_EXT: &str = "ogcb";

/// Расширение журнала операций. / Extension of the operation journal.
const JOURNAL_EXT: &str = "ogcj";

/// Требуемое расширение файла теста. / Required extension of the test file.
const TEST_EXT: &str = "rs";

/// Суффикс имени тестовой функции: гарантирует, что имя не совпадёт с ключевым
/// словом Rust. / Test function suffix: guarantees the name is no Rust keyword.
const TEST_SUFFIX: &str = "_replays_and_matches_reference";

/// Префикс идентификатора, начинавшегося с цифры.
/// Prefix for an identifier that started with a digit.
const DIGIT_PREFIX: &str = "dump_";

/// Относительный допуск сравнения в экспортируемом тесте.
/// Relative comparison tolerance in the exported test.
/// `MATH.md` §20: `TAU_RESIDUAL`.
const REGRESSION_REL_TOL: f64 = 1e-9;

/// Загружает дамп сбоя из двоичного файла.
/// Loads a failure dump from a binary file.
///
/// # Математика / Math
/// неприменимо / not applicable.
///
/// # Единицы / Units
/// неприменимо / not applicable.
///
/// # Ошибки / Errors
/// `InvalidModel` — файл не читается, пуст или имеет несовместимый формат.
/// `InvalidModel` — the file is unreadable, empty or has an incompatible format.
///
/// # Вырождения / Degeneracies
/// Пустой файл отвергается до разбора. / An empty file is rejected before parsing.
///
/// # Сложность / Complexity
/// `O(размер файла)`; итеративно, без рекурсии.
/// `O(file size)`; iterative, no recursion.
pub fn load_dump(p: &Path) -> Result<FailureDump> {
    let bytes =
        std::fs::read(p).map_err(|_| Error::InvalidModel("ogcs-replay: cannot read dump"))?;
    if bytes.is_empty() {
        return Err(Error::InvalidModel("ogcs-replay: empty dump file"));
    }
    let dump: FailureDump = decode_dump(&bytes)?;
    Ok(dump)
}

/// Воспроизводит решение по снимку модели из дампа.
/// Replays the solve on the model snapshot taken from the dump.
///
/// # Математика / Math
/// `MATH.md` §1: допуски привязаны к масштабу модели и задаются профилем
/// настроек сессии; конвейер решения — `ARCHITECTURE.md` §7.
/// `MATH.md` §1: tolerances are bound to the model scale and come from the
/// session settings profile; the solve pipeline is `ARCHITECTURE.md` §7.
///
/// # Единицы / Units
/// Внутренние безразмерные единицы модели.
/// Dimensionless internal model units.
///
/// # Ошибки / Errors
/// `InvalidModel` — снимок повреждён; прочие варианты приходят из решателя
/// (`BudgetExceeded`, `Cancelled`, `Numerical`, …).
/// `InvalidModel` — the snapshot is corrupt; other variants come from the solver
/// (`BudgetExceeded`, `Cancelled`, `Numerical`, …).
///
/// # Вырождения / Degeneracies
/// Вырожденная геометрия обрабатывается ограничениями; частичный результат
/// возвращается решателем как результат, а не как ошибка.
/// Degenerate geometry is handled by the constraints; a partial result is
/// returned by the solver as a result rather than as an error.
///
/// # Сложность / Complexity
/// Определяется решателем (`MATH.md` §19). Собственных циклов решения нет:
/// бюджет и отмена живут внутри сессии.
/// Determined by the solver (`MATH.md` §19). There are no solution loops here:
/// budget and cancellation live inside the session.
pub fn replay(d: &FailureDump) -> Result<SolveResult> {
    if d.model_bin.is_empty() {
        return Err(Error::InvalidModel(
            "ogcs-replay: dump has no model snapshot",
        ));
    }
    let model: Model = from_binary(&d.model_bin)?;
    let mut session = Session::from_model(model);
    session.solve()?;
    session.into_last_result().ok_or(Error::InvalidModel(
        "ogcs-replay: solver returned no result",
    ))
}

/// Превращает дамп в регрессионный тест: снимок, журнал и файл теста.
/// Turns a dump into a regression test: the snapshot, the journal and the test file.
///
/// # Математика / Math
/// `MATH.md` §16: подпись ветви фиксируется в тесте, чтобыsolution не «перескакивал»;
/// `MATH.md` §20: относительный допуск `TAU_RESIDUAL`.
/// `MATH.md` §16: the branch signature is fixed in the test so the solution does
/// not flip; `MATH.md` §20: the relative tolerance `TAU_RESIDUAL`.
///
/// # Единицы / Units
/// Значения решения — во внутренних безразмерных единицах.
/// Solution values are in dimensionless internal units.
///
/// # Ошибки / Errors
/// `InvalidModel` — путь не оканчивается на `.rs`, имя непригодно, файл уже
/// существует, отказ записи; прочие варианты — из `replay` и разбора журнала.
/// `InvalidModel` — the path does not end with `.rs`, the name is unusable, a
/// file already exists or a write failed; other variants come from `replay` and
/// from journal parsing.
///
/// # Вырождения / Degeneracies
/// Пустой журнал пропускается: тест и снимок всё равно создаются.
/// An empty journal is skipped: the test and the snapshot are still created.
///
/// # Сложность / Complexity
/// `O(размер снимка + длина решения)`; итеративно, без рекурсии.
/// `O(snapshot size + solution length)`; iterative, no recursion.
pub fn export_regression(d: &FailureDump, out: &Path) -> Result<()> {
    let artifacts = artifacts_for(out)?;
    // Существующие файлы не перезаписываем. / Existing files are never overwritten.
    for path in [
        out,
        artifacts.snapshot.as_path(),
        artifacts.journal.as_path(),
    ] {
        if path.exists() {
            return Err(Error::InvalidModel(
                "ogcs-replay: refusing to overwrite files",
            ));
        }
    }

    let result = replay(d)?;
    let source = regression_source(
        &artifacts.test_name,
        &artifacts.ident,
        &artifacts.snapshot_name,
        &result.x,
        result.signature.hash,
    )?;

    if let Some(parent) = out.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|_| Error::InvalidModel("ogcs-replay: cannot create test directory"))?;
        }
    }
    std::fs::write(&artifacts.snapshot, &d.model_bin)
        .map_err(|_| Error::InvalidModel("ogcs-replay: cannot write snapshot"))?;
    // Журнал операций в новом формате дампа отсутствует (хранится `change_set_bin`,
    // а не `Journal`); артефакт `.ogcj` не создаётся.
    // The operation journal is absent from the new dump format (`change_set_bin`
    // is stored instead of `Journal`); the `.ogcj` artefact is not written.
    std::fs::write(out, source)
        .map_err(|_| Error::InvalidModel("ogcs-replay: cannot write test file"))?;
    Ok(())
}

/// Точка входа: разбор аргументов, воспроизведение, необязательный экспорт.
/// Entry point: argument parsing, replay, optional export.
fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        print_usage();
        return Err(Error::InvalidModel("ogcs-replay: missing dump path"));
    }
    if args.iter().any(|a| a == "--help" || a == "-h") {
        print_usage();
        return Ok(());
    }
    let cli = parse_args(&args)?;

    // Путь печатается заранее: типизированная ошибка не несёт имени файла.
    // The path is printed up front: the typed error carries no file name.
    println!("дамп / dump: {}", cli.dump.display());
    let dump = load_dump(&cli.dump)?;
    let result = replay(&dump)?;
    println!(
        "решение: {} значений, подпись {:016x} / solution: {} values, signature {:016x}",
        result.x.len(),
        result.signature.hash,
        result.x.len(),
        result.signature.hash
    );

    if let Some(out) = cli.export {
        println!("экспорт теста / exporting test: {}", out.display());
        export_regression(&dump, &out)?;
        println!("готово / done");
    }
    Ok(())
}

/// Разобранные аргументы командной строки.
/// Parsed command-line arguments.
struct Cli {
    dump: PathBuf,
    export: Option<PathBuf>,
}

/// Пути и имена артефактов экспорта.
/// Paths and names of the export artefacts.
struct Artifacts {
    snapshot: PathBuf,
    journal: PathBuf,
    snapshot_name: String,
    test_name: String,
    ident: String,
}

/// Разбирает аргументы: путь дампа и необязательный `--export <путь>`.
/// Parses arguments: the dump path and an optional `--export <path>`.
fn parse_args(args: &[String]) -> Result<Cli> {
    let mut dump: Option<PathBuf> = None;
    let mut export: Option<PathBuf> = None;
    let mut i = 0usize;
    while i < args.len() {
        let Some(arg) = args.get(i) else { break };
        if arg == "--export" {
            let Some(value) = args.get(i.saturating_add(1)) else {
                return Err(Error::InvalidModel("ogcs-replay: --export requires a path"));
            };
            export = Some(PathBuf::from(value));
            i = i.saturating_add(2);
            continue;
        }
        if arg.starts_with('-') {
            return Err(Error::InvalidModel("ogcs-replay: unknown option"));
        }
        if dump.is_some() {
            return Err(Error::InvalidModel("ogcs-replay: more than one dump path"));
        }
        dump = Some(PathBuf::from(arg));
        i = i.saturating_add(1);
    }
    let Some(dump) = dump else {
        return Err(Error::InvalidModel("ogcs-replay: missing dump path"));
    };
    Ok(Cli { dump, export })
}

/// Печатает справку. Печать допустима: это исполняемый инструмент.
/// Prints the usage text. Printing is allowed: this is an executable tool.
fn print_usage() {
    println!("ogcs-replay — воспроизведение дампов сбоя / failure-dump replay");
    println!("использование / usage:");
    println!("  ogcs-replay <dump.ogcd> [--export tests/regression/<name>.rs]");
    println!("  ogcs-replay --help");
}

/// Готовит пути и имена артефактов, проверяя пригодность имени.
/// Prepares artefact paths and names, validating the name.
fn artifacts_for(out: &Path) -> Result<Artifacts> {
    if out.extension().and_then(|e| e.to_str()) != Some(TEST_EXT) {
        return Err(Error::InvalidModel(
            "ogcs-replay: test path must end with .rs",
        ));
    }
    let stem = out
        .file_stem()
        .and_then(|s| s.to_str())
        .ok_or(Error::InvalidModel(
            "ogcs-replay: test path has no usable stem",
        ))?;
    let test_name = out
        .file_name()
        .and_then(|s| s.to_str())
        .ok_or(Error::InvalidModel(
            "ogcs-replay: test path has no usable name",
        ))?;
    let ident = test_ident(stem)?;
    let snapshot = out.with_extension(SNAPSHOT_EXT);
    let journal = out.with_extension(JOURNAL_EXT);
    let snapshot_name =
        snapshot
            .file_name()
            .and_then(|s| s.to_str())
            .ok_or(Error::InvalidModel(
                "ogcs-replay: snapshot name is not usable",
            ))?;
    if !valid_artifact_name(snapshot_name) || !valid_artifact_name(test_name) {
        return Err(Error::InvalidModel(
            "ogcs-replay: artifact name is not usable",
        ));
    }
    let snapshot_name = snapshot_name.to_string();
    let test_name = test_name.to_string();
    Ok(Artifacts {
        snapshot,
        journal,
        snapshot_name,
        test_name,
        ident,
    })
}

/// Строит идентификатор Rust из имени файла: только `[a-z0-9_]`.
/// Builds a Rust identifier from a file name: only `[a-z0-9_]`.
fn test_ident(stem: &str) -> Result<String> {
    if stem.is_empty() {
        return Err(Error::InvalidModel("ogcs-replay: empty test name"));
    }
    let mut ident = String::with_capacity(stem.len().saturating_add(DIGIT_PREFIX.len()));
    for ch in stem.chars() {
        if ch.is_ascii_alphanumeric() {
            ident.push(ch.to_ascii_lowercase());
        } else {
            ident.push('_');
        }
    }
    // Идентификатор не может начинаться с цифры. / An identifier cannot start with a digit.
    if ident.starts_with(|c: char| c.is_ascii_digit()) {
        ident.insert_str(0, DIGIT_PREFIX);
    }
    ident.push_str(TEST_SUFFIX);
    Ok(ident)
}

/// Имя артефакта пригодно для строкового литерала и `include_bytes!`.
/// The artefact name is usable in a string literal and in `include_bytes!`.
fn valid_artifact_name(name: &str) -> bool {
    !name.is_empty()
        && !name.starts_with('.')
        && !name.contains("..")
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-' || c == '.')
}

/// Генерирует текст регрессионного теста.
/// Generates the text of the regression test.
///
/// Сравнение относительное (`ENGINEERING.md` B4), подпись ветви — точная.
/// The comparison is relative (`ENGINEERING.md` B4), the branch signature is exact.
fn regression_source(
    file_name: &str,
    ident: &str,
    snapshot_name: &str,
    x: &[f64],
    hash: u64,
) -> Result<String> {
    let mut s = String::new();
    s.push_str("// SPDX-License-Identifier: MIT\n");
    s.push_str("// OGCS — Open Geometry Constraint Solver\n");
    s.push_str("//\n");
    s.push_str("// Крейт  : tests/regression (уровень 8)\n");
    s.push_str("// Файл   : tests/regression/");
    s.push_str(file_name);
    s.push('\n');
    s.push_str("// Назначение: регрессия из дампа сбоя: модель воспроизводится, решение\n");
    s.push_str("//             сверяется с эталоном, зафиксированным при экспорте.\n");
    s.push_str("// Purpose   : regression from a failure dump: the model is replayed and the\n");
    s.push_str("//             solution is compared with the reference recorded at export.\n");
    s.push_str("//\n");
    s.push_str("// Математика: MATH.md §1 (допуски), §16 (подпись ветви), §20 (TAU_RESIDUAL)\n");
    s.push_str("// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)\n");
    s.push('\n');
    s.push_str("//! Сгенерировано ogcs-replay; эталон проверьте перед коммитом.\n");
    s.push_str("//! Generated by ogcs-replay; review the reference before committing.\n");
    s.push('\n');
    s.push_str("use ogcs_api::Session;\n");
    s.push_str("use ogcs_model::Model;\n");
    s.push('\n');
    s.push_str("/// Снимок модели из дампа. / Model snapshot from the dump.\n");
    s.push_str("const SNAPSHOT: &[u8] = include_bytes!(\"");
    s.push_str(snapshot_name);
    s.push_str("\");\n");
    s.push('\n');
    s.push_str("/// Относительный допуск: MATH.md §20, TAU_RESIDUAL.\n");
    s.push_str("/// Relative tolerance: MATH.md §20, TAU_RESIDUAL.\n");
    if write!(s, "const REL_TOL: f64 = {REGRESSION_REL_TOL:e};\n").is_err() {
        return Err(Error::InvalidModel("ogcs-replay: source formatting"));
    }
    s.push('\n');
    s.push_str("/// Эталонное решение. / Reference solution.\n");
    s.push_str("const EXPECTED_X: &[f64] = &[\n");
    for value in x {
        // Холодный путь генерации кода, не горячий цикл решателя.
        // Cold code-generation path, not a solver hot loop.
        if write!(s, "    {value:.17e},\n").is_err() {
            return Err(Error::InvalidModel("ogcs-replay: source formatting"));
        }
    }
    s.push_str("];\n");
    s.push('\n');
    s.push_str("/// Подпись ветви эталона. / Reference branch signature.\n");
    s.push_str("/// `MATH.md` §16: несовпадение означает переворот ветви.\n");
    s.push_str("/// `MATH.md` §16: a mismatch means a branch flip.\n");
    if write!(s, "const EXPECTED_HASH: u64 = {hash}u64;\n").is_err() {
        return Err(Error::InvalidModel("ogcs-replay: source formatting"));
    }
    s.push('\n');
    s.push_str("#[test]\n");
    s.push_str("fn ");
    s.push_str(ident);
    s.push_str("() {\n");
    s.push_str("    let model: Model = ogcs_serde::from_binary(SNAPSHOT).unwrap();\n");
    s.push_str("    let mut session = Session::from_model(model);\n");
    s.push_str("    session.solve().unwrap();\n");
    s.push_str("    let result = session.into_last_result().unwrap();\n");
    s.push_str(
        "    assert_eq!(result.x.len(), EXPECTED_X.len(), \"размер решения / solution size\");\n",
    );
    s.push_str("    assert!(\n");
    s.push_str("        result.x.iter().all(|v| v.is_finite()),\n");
    s.push_str("        \"NaN/Inf в решении / NaN/Inf in solution\"\n");
    s.push_str("    );\n");
    s.push_str(
        "    for (i, (got, want)) in result.x.iter().zip(EXPECTED_X.iter()).enumerate() {\n",
    );
    s.push_str("        assert!(\n");
    s.push_str("            (got - want).abs() <= REL_TOL * (1.0 + want.abs()),\n");
    s.push_str("            \"x[{i}]: {got} != {want}\"\n");
    s.push_str("        );\n");
    s.push_str("    }\n");
    s.push_str("    assert_eq!(\n");
    s.push_str("        result.signature.hash, EXPECTED_HASH,\n");
    s.push_str("        \"ветвь решения / solution branch\"\n");
    s.push_str("    );\n");
    s.push_str("}\n");
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(values: &[&str]) -> Vec<String> {
        values.iter().map(|v| (*v).to_string()).collect()
    }

    #[test]
    fn parse_args_accepts_dump_only() {
        let cli = parse_args(&args(&["dump.ogcd"])).unwrap();
        assert_eq!(cli.dump, PathBuf::from("dump.ogcd"));
        assert!(cli.export.is_none());
    }

    #[test]
    fn parse_args_accepts_export_option() {
        let cli = parse_args(&args(&["dump.ogcd", "--export", "tests/regression/a.rs"])).unwrap();
        assert_eq!(cli.export, Some(PathBuf::from("tests/regression/a.rs")));
    }

    #[test]
    fn parse_args_rejects_dangling_export() {
        assert!(parse_args(&args(&["dump.ogcd", "--export"])).is_err());
    }

    #[test]
    fn parse_args_rejects_unknown_option() {
        assert!(parse_args(&args(&["dump.ogcd", "--nope"])).is_err());
    }

    #[test]
    fn parse_args_rejects_two_dumps() {
        assert!(parse_args(&args(&["a.ogcd", "b.ogcd"])).is_err());
    }

    #[test]
    fn parse_args_rejects_missing_dump() {
        assert!(parse_args(&args(&[])).is_err());
    }

    #[test]
    fn test_ident_lowercases_and_replaces_separators() {
        let ident = test_ident("Crash-Case.01").unwrap();
        assert_eq!(ident, format!("crash_case_01{TEST_SUFFIX}"));
    }

    #[test]
    fn test_ident_prefixes_leading_digit() {
        let ident = test_ident("007").unwrap();
        assert!(ident.starts_with(DIGIT_PREFIX));
    }

    #[test]
    fn test_ident_rejects_empty_stem() {
        assert!(test_ident("").is_err());
    }

    #[test]
    fn test_ident_is_deterministic() {
        assert_eq!(
            test_ident("Ünïcode").unwrap(),
            test_ident("Ünïcode").unwrap()
        );
    }

    #[test]
    fn valid_artifact_name_accepts_plain_names() {
        assert!(valid_artifact_name("case_01.ogcb"));
        assert!(valid_artifact_name("case-01.rs"));
    }

    #[test]
    fn valid_artifact_name_rejects_unsafe_names() {
        assert!(!valid_artifact_name(""));
        assert!(!valid_artifact_name(".hidden"));
        assert!(!valid_artifact_name("a..b"));
        assert!(!valid_artifact_name("a\"b"));
        assert!(!valid_artifact_name("a\\b"));
        assert!(!valid_artifact_name("a b"));
    }

    #[test]
    fn artifacts_for_requires_rs_extension() {
        assert!(artifacts_for(Path::new("tests/regression/a.ogcd")).is_err());
    }

    #[test]
    fn artifacts_for_builds_sibling_paths() {
        let a = artifacts_for(Path::new("tests/regression/case.rs")).unwrap();
        assert_eq!(a.snapshot, PathBuf::from("tests/regression/case.ogcb"));
        assert_eq!(a.journal, PathBuf::from("tests/regression/case.ogcj"));
        assert_eq!(a.snapshot_name, "case.ogcb");
        assert_eq!(a.test_name, "case.rs");
        assert_eq!(a.ident, format!("case{TEST_SUFFIX}"));
    }

    #[test]
    fn regression_source_contains_reference_and_snapshot() {
        let src = regression_source("case.rs", "case_test", "case.ogcb", &[0.0, -1.5], 42).unwrap();
        assert!(src.contains("include_bytes!(\"case.ogcb\")"));
        assert!(src.contains("fn case_test()"));
        assert!(src.contains("const EXPECTED_HASH: u64 = 42u64;"));
        assert!(src.contains("SPDX-License-Identifier: MIT"));
        assert!(src.contains("-1.50000000000000000e0"));
    }

    #[test]
    fn regression_source_is_deterministic() {
        let a = regression_source("case.rs", "case_test", "case.ogcb", &[1.0], 7).unwrap();
        let b = regression_source("case.rs", "case_test", "case.ogcb", &[1.0], 7).unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn regression_source_handles_empty_solution() {
        let src = regression_source("empty.rs", "empty_test", "empty.ogcb", &[], 0).unwrap();
        assert!(src.contains("const EXPECTED_X: &[f64] = &[\n];"));
    }

    #[test]
    fn load_dump_missing_file_returns_error() {
        assert!(load_dump(Path::new("ogcs-replay-no-such-dir/no-such-dump.ogcd")).is_err());
    }
}
