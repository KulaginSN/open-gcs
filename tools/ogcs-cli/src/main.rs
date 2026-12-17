// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-cli (уровень 8, tools)
// Файл   : src/main.rs
// Назначение: разбор команд CLI, вызовы api/serde/diagnostics.
//             Поддерживает solve, analyze, bench, convert.
// Purpose   : CLI command dispatch, invoking api/serde/diagnostics.
//             Supports solve, analyze, bench, convert.
//
// Математика: —
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3):
//              ogcs-api, ogcs-serde, ogcs-diagnostics, ogcs-core.

#![forbid(unsafe_code)]
#![deny(clippy::all, clippy::pedantic)]
#![allow(
    clippy::print_stdout,
    clippy::print_stderr,
    clippy::use_debug,
    clippy::module_name_repetitions,
    clippy::missing_errors_doc,
    clippy::missing_panics_doc
)]

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

use ogcs_api::{Session, Settings, SolveReport};
use ogcs_core::{Error, Result};
use ogcs_serde::{from_binary, from_json, to_binary, to_json};

// ─────────────────────────────────────────────────────────────────────────────
// Команды CLI / CLI commands.
// Команды — строгий набор, расширение только через новую запись в DECISIONS.md.
// The command set is strict; extension requires a new DECISIONS.md entry.
// ─────────────────────────────────────────────────────────────────────────────

/// Команды CLI / CLI commands.
enum Cmd {
    /// Решить модель / Solve a model.
    Solve {
        file: PathBuf,
        profile: String,
        threads: usize,
        out: Option<PathBuf>,
    },
    /// Анализ DOF, конфликтов, избыточности / Analyze DOF, conflicts, redundancy.
    Analyze { file: PathBuf, json: bool },
    /// Бенчмарк директории / Benchmark a directory.
    Bench { dir: PathBuf, repeat: u32 },
    /// Конвертация json ⇄ binary / Convert json ⇄ binary.
    Convert { from: PathBuf, to: PathBuf },
}

// ─────────────────────────────────────────────────────────────────────────────
// Точка входа / Entry point.
// ─────────────────────────────────────────────────────────────────────────────

/// Точка входа CLI / CLI entry point.
///
/// # Ошибки / Errors
/// `InvalidModel` — неизвестная команда или некорректные аргументы.
/// `InvalidModel` — unknown command or malformed arguments.
fn main() -> Result<()> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        return Err(Error::InvalidModel("missing command / отсутствует команда"));
    }
    let cmd = match parse_command(&args[1..]) {
        Ok(c) => c,
        Err(msg) => {
            eprintln!("error: {msg}");
            print_usage();
            return Err(Error::InvalidModel("bad arguments / некорректные аргументы"));
        }
    };
    let code = match run(cmd) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("error: {e:?}");
            1
        }
    };
    process::exit(code);
}

/// Диспетчер команд / Command dispatcher.
fn run(cmd: Cmd) -> Result<()> {
    match cmd {
        Cmd::Solve {
            file,
            profile,
            threads,
            out,
        } => {
            let settings = profile_settings(&profile, threads)?;
            let report = cmd_solve(&file, settings, out.as_deref())?;
            println!("{report:?}");
            Ok(())
        }
        Cmd::Analyze { file, json } => cmd_analyze(&file, json),
        Cmd::Bench { dir, repeat } => cmd_bench(&dir, repeat),
        Cmd::Convert { from, to } => cmd_convert(&from, &to),
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Команда solve / solve command.
// ─────────────────────────────────────────────────────────────────────────────

/// Решить модель и вернуть отчёт / Solve a model and return a report.
///
/// # Ошибки / Errors
/// `InvalidModel` — файл не читается или не парсится.
/// `InvalidModel` — file unreadable or unparsable.
/// `BudgetExceeded` — исчерпан лимит итераций.
/// `BudgetExceeded` — iteration limit exhausted.
fn cmd_solve(file: &Path, settings: Settings, out: Option<&Path>) -> Result<SolveReport> {
    let bytes = fs::read(file).map_err(|_| {
        Error::InvalidModel("cannot read input file / не удаётся прочитать входной файл")
    })?;
    let mut session = Session::new(settings);
    let format = detect_format(file)?;
    load_into_session(&mut session, &bytes, format)?;
    let report = session.solve()?;
    if let Some(out_path) = out {
        let json = to_json(session.model(), true).map_err(|_| {
            Error::InvalidModel("cannot serialize model / не удаётся сериализовать модель")
        })?;
        fs::write(out_path, json).map_err(|_| {
            Error::InvalidModel("cannot write output / не удаётся записать выходной файл")
        })?;
    }
    Ok(report)
}

// ─────────────────────────────────────────────────────────────────────────────
// Команда analyze / analyze command.
// ─────────────────────────────────────────────────────────────────────────────

/// Проанализировать модель: DOF, конфликты, избыточность /
/// Analyze a model: DOF, conflicts, redundancy.
///
/// # Ошибки / Errors
/// `InvalidModel` — файл не читается или не парсится.
/// `InvalidModel` — file unreadable or unparsable.
fn cmd_analyze(file: &Path, as_json: bool) -> Result<()> {
    let bytes = fs::read(file).map_err(|_| {
        Error::InvalidModel("cannot read input file / не удаётся прочитать входной файл")
    })?;
    let mut session = Session::new(Settings::default());
    let format = detect_format(file)?;
    load_into_session(&mut session, &bytes, format)?;
    let dof = session.dof();
    let conflicts = session.conflicts();
    let redundant = session.redundant();
    if as_json {
        println!(
            "{{\"total\":{},\"remaining\":{},\"conflicts\":{},\"redundant\":{}}}",
            dof.total,
            dof.remaining,
            conflicts.len(),
            redundant.len()
        );
    } else {
        println!("DOF: {} (remaining {})", dof.total, dof.remaining);
        println!("conflicts: {}", conflicts.len());
        for c in &conflicts {
            println!("  - residual {}: {} MUS", c.residual, c.mus.len());
        }
        println!("redundant: {}", redundant.len());
        for r in &redundant {
            println!("  - {r:?}");
        }
    }
    Ok(())
}

// ─────────────────────────────────────────────────────────────────────────────
// Команда bench / bench command.
// ─────────────────────────────────────────────────────────────────────────────

/// Бенчмарк всех моделей в директории / Benchmark all models in a directory.
///
/// Для каждого файла выполняется `repeat` запусков; выводится среднее,
/// медиана, min, max времени решения в микросекундах.
/// For each file, `repeat` runs are performed; mean, median, min, max
/// solve times in microseconds are printed.
///
/// # Ошибки / Errors
/// `InvalidModel` — директория не читается.
/// `InvalidModel` — directory unreadable.
fn cmd_bench(dir: &Path, repeat: u32) -> Result<()> {
    if repeat == 0 {
        return Err(Error::InvalidModel("repeat must be > 0 / repeat должен быть > 0"));
    }
    let entries = list_model_files(dir)?;
    if entries.is_empty() {
        println!("no model files found in {dir:?}");
        return Ok(());
    }
    println!("file,runs,mean_us,median_us,min_us,max_us");
    for file in entries {
        let bytes = fs::read(&file).map_err(|_| {
            Error::InvalidModel("cannot read input file / не удаётся прочитать входной файл")
        })?;
        let format = detect_format(&file)?;
        let mut times_us: Vec<u64> = Vec::with_capacity(repeat as usize);
        for run_idx in 0..repeat {
            let mut session = Session::new(Settings::precise());
            load_into_session(&mut session, &bytes, format)?;
            let started = Instant::now();
            // Результат решения намеренно не используется — интересует только время.
            // The solve result is intentionally unused — only timing matters.
            let _ = session.solve()?;
            let elapsed = started.elapsed().as_micros() as u64;
            times_us.push(elapsed);
            let _ = run_idx; // подавление предупреждения / silence warning
        }
        times_us.sort_unstable();
        let sum: u64 = times_us.iter().copied().sum();
        let mean = sum / (times_us.len() as u64);
        let median = times_us[times_us.len() / 2];
        let min = times_us[0];
        let max = times_us[times_us.len() - 1];
        let name = file.display();
        println!("{name},{repeat},{mean},{median},{min},{max}");
    }
    Ok(())
}

// ─────────────────────────────────────────────────────────────────────────────
// Команда convert / convert command.
// ─────────────────────────────────────────────────────────────────────────────

/// Конвертация модели между JSON и binary / Convert a model between JSON and binary.
///
/// Формат определяется по расширению: `.json` → JSON, `.ogb` → binary.
/// Format is determined by extension: `.json` → JSON, `.ogb` → binary.
///
/// # Ошибки / Errors
/// `InvalidModel` — неизвестное расширение или ошибка сериализации.
/// `InvalidModel` — unknown extension or serialization error.
fn cmd_convert(from: &Path, to: &Path) -> Result<()> {
    let bytes = fs::read(from).map_err(|_| {
        Error::InvalidModel("cannot read input file / не удаётся прочитать входной файл")
    })?;
    let src_fmt = detect_format(from)?;
    let dst_fmt = detect_format(to)?;
    if src_fmt == dst_fmt {
        return Err(Error::InvalidModel(
            "source and target formats are identical / форматы источника и цели совпадают",
        ));
    }
    // Промежуточное JSON-представление как универсальный мост.
    // Intermediate JSON representation as a universal bridge.
    let json_bytes = match src_fmt {
        Format::Json => bytes,
        Format::Binary => {
            let model = from_binary(&bytes).map_err(|_| {
                Error::InvalidModel("cannot parse binary input / не удаётся разобрать binary")
            })?;
            to_json(&model, false)
                .map_err(|_| {
                    Error::InvalidModel("cannot serialize to JSON / не удаётся сериализовать в JSON")
                })?
                .into_bytes()
        }
    };
    let out_bytes = match dst_fmt {
        Format::Json => json_bytes,
        Format::Binary => {
            let text = std::str::from_utf8(&json_bytes).map_err(|_| {
                Error::InvalidModel("JSON is not UTF-8 / JSON не является UTF-8")
            })?;
            let model = from_json(text).map_err(|_| {
                Error::InvalidModel("cannot parse JSON input / не удаётся разобрать JSON")
            })?;
            to_binary(&model).map_err(|_| {
                Error::InvalidModel("cannot serialize to binary / не удаётся сериализовать в binary")
            })?
        }
    };
    fs::write(to, out_bytes).map_err(|_| {
        Error::InvalidModel("cannot write output / не удаётся записать выходной файл")
    })?;
    Ok(())
}

// ─────────────────────────────────────────────────────────────────────────────
// Парсинг аргументов / Argument parsing.
// Ручной разбор, без внешних зависимостей (clap отсутствует в allowlist).
// Hand-rolled parsing, no external deps (clap is not in the allowlist).
// ─────────────────────────────────────────────────────────────────────────────

fn parse_command(args: &[String]) -> std::result::Result<Cmd, String> {
    let name = args
        .first()
        .ok_or_else(|| "missing command / отсутствует команда".to_string())?;
    match name.as_str() {
        "solve" => parse_solve(&args[1..]),
        "analyze" => parse_analyze(&args[1..]),
        "bench" => parse_bench(&args[1..]),
        "convert" => parse_convert(&args[1..]),
        other => Err(format!("unknown command / неизвестная команда: {other}")),
    }
}

fn parse_solve(args: &[String]) -> std::result::Result<Cmd, String> {
    let mut file: Option<PathBuf> = None;
    let mut profile = String::from("Precise");
    let mut threads: usize = 1;
    let mut out: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        match a.as_str() {
            "--profile" => {
                profile = take_value(args, &mut i, "--profile")?.to_string();
            }
            "--threads" => {
                let v = take_value(args, &mut i, "--threads")?;
                threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("--threads must be usize / --threads должен быть usize"))?;
                if threads == 0 {
                    return Err("--threads must be > 0 / --threads должен быть > 0".to_string());
                }
            }
            "--out" => {
                let v = take_value(args, &mut i, "--out")?;
                out = Some(PathBuf::from(v));
            }
            _ if a.starts_with("--") => {
                return Err(format!("unknown flag / неизвестный флаг: {a}"));
            }
            _ => {
                if file.is_some() {
                    return Err("unexpected positional argument / лишний позиционный аргумент".to_string());
                }
                file = Some(PathBuf::from(a));
            }
        }
        i += 1;
    }
    let file = file.ok_or_else(|| "solve: missing <file> / отсутствует <file>".to_string())?;
    Ok(Cmd::Solve {
        file,
        profile,
        threads,
        out,
    })
}

fn parse_analyze(args: &[String]) -> std::result::Result<Cmd, String> {
    let mut file: Option<PathBuf> = None;
    let mut json = false;
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        match a.as_str() {
            "--json" => json = true,
            _ if a.starts_with("--") => {
                return Err(format!("unknown flag / неизвестный флаг: {a}"));
            }
            _ => {
                if file.is_some() {
                    return Err("unexpected positional argument / лишний позиционный аргумент".to_string());
                }
                file = Some(PathBuf::from(a));
            }
        }
        i += 1;
    }
    let file = file.ok_or_else(|| "analyze: missing <file> / отсутствует <file>".to_string())?;
    Ok(Cmd::Analyze { file, json })
}

fn parse_bench(args: &[String]) -> std::result::Result<Cmd, String> {
    let mut dir: Option<PathBuf> = None;
    let mut repeat: u32 = 3;
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        match a.as_str() {
            "--repeat" => {
                let v = take_value(args, &mut i, "--repeat")?;
                repeat = v
                    .parse::<u32>()
                    .map_err(|_| "--repeat must be u32 / --repeat должен быть u32".to_string())?;
                if repeat == 0 {
                    return Err("--repeat must be > 0 / --repeat должен быть > 0".to_string());
                }
            }
            _ if a.starts_with("--") => {
                return Err(format!("unknown flag / неизвестный флаг: {a}"));
            }
            _ => {
                if dir.is_some() {
                    return Err("unexpected positional argument / лишний позиционный аргумент".to_string());
                }
                dir = Some(PathBuf::from(a));
            }
        }
        i += 1;
    }
    let dir = dir.ok_or_else(|| "bench: missing <dir> / отсутствует <dir>".to_string())?;
    Ok(Cmd::Bench { dir, repeat })
}

fn parse_convert(args: &[String]) -> std::result::Result<Cmd, String> {
    if args.len() != 2 {
        return Err("convert: expected <from> <to> / ожидается <from> <to>".to_string());
    }
    Ok(Cmd::Convert {
        from: PathBuf::from(&args[0]),
        to: PathBuf::from(&args[1]),
    })
}

fn take_value<'a>(args: &'a [String], i: &mut usize, flag: &str) -> std::result::Result<&'a str, String> {
    let idx = i
        .checked_add(1)
        .ok_or_else(|| format!("{flag}: missing value / отсутствует значение"))?;
    args.get(idx)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("{flag}: missing value / отсутствует значение"))
        .map(|v| {
            *i = idx;
            v
        })
}

// ─────────────────────────────────────────────────────────────────────────────
// Вспомогательные функции / Helpers.
// ─────────────────────────────────────────────────────────────────────────────

/// Поддерживаемые форматы моделей / Supported model formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Format {
    Json,
    Binary,
}

/// Определить формат по расширению / Detect format by extension.
///
/// `.json` → JSON, `.ogb` → binary.
/// `.json` → JSON, `.ogb` → binary.
fn detect_format(path: &Path) -> Result<Format> {
    match path.extension().and_then(|e| e.to_str()) {
        Some("json") => Ok(Format::Json),
        Some("ogb") => Ok(Format::Binary),
        _ => Err(Error::InvalidModel(
            "unknown file extension; expected .json or .ogb / неизвестное расширение; ожидается .json или .ogb",
        )),
    }
}

/// Загрузить модель в сессию по формату / Load a model into a session by format.
fn load_into_session(session: &mut Session, bytes: &[u8], format: Format) -> Result<()> {
    match format {
        Format::Json => {
            let text = std::str::from_utf8(bytes).map_err(|_| {
                Error::InvalidModel("input is not UTF-8 / входные данные не в UTF-8")
            })?;
            let model = from_json(text)?;
            session.load_model(model);
        }
        Format::Binary => {
            let model = from_binary(bytes)?;
            session.load_model(model);
        }
    }
    Ok(())
}

/// Настройки решателя по имени профиля и числу потоков.
/// Solver settings from the profile name and the thread count.
fn profile_settings(profile: &str, threads: usize) -> Result<Settings> {
    if threads == 0 {
        return Err(Error::InvalidModel("threads must be > 0 / threads должен быть > 0"));
    }
    let mut settings = match profile {
        "Interactive" => Settings::interactive(),
        "Precise" => Settings::precise(),
        "Robust" => Settings::robust(),
        _ => {
            return Err(Error::InvalidModel(
                "unknown profile / неизвестный профиль",
            ));
        }
    };
    settings.threads = threads;
    Ok(settings)
}

/// Рекурсивно собрать файлы моделей из директории / Recursively collect model files.
///
/// Обход итеративный, без рекурсии (A9). Порядок — лексикографический по
/// полному пути для детерминизма (A6).
/// Iterative traversal, no recursion (A9). Order — lexicographic by full path
/// for determinism (A6).
fn list_model_files(dir: &Path) -> Result<Vec<PathBuf>> {
    if !dir.is_dir() {
        return Err(Error::InvalidModel(
            "not a directory / не является директорией",
        ));
    }
    let mut out: Vec<PathBuf> = Vec::new();
    let mut stack: Vec<PathBuf> = Vec::with_capacity(32);
    stack.push(dir.to_path_buf());
    while let Some(current) = stack.pop() {
        // read_dir не может вернуть ошибку для уже проверенной директории,
        // но на всякий случай обрабатываем её типизированно.
        // read_dir cannot fail for a verified directory, but we handle it typed just in case.
        let entries = fs::read_dir(&current).map_err(|_| {
            Error::InvalidModel("cannot read directory / не удаётся прочитать директорию")
        })?;
        // Сортировка имён для детерминизма обхода / Sort names for traversal determinism.
        let mut names: Vec<String> = Vec::new();
        for entry in entries {
            let entry = entry.map_err(|_| {
                Error::InvalidModel("directory entry error / ошибка элемента директории")
            })?;
            if let Some(name) = entry.file_name().to_str() {
                names.push(name.to_string());
            }
        }
        names.sort();
        for name in names {
            let full = current.join(name);
            if full.is_dir() {
                stack.push(full);
            } else if matches!(detect_format(&full), Ok(_)) {
                out.push(full);
            }
        }
    }
    // Финальная сортировка по полному пути — детерминизм результата.
    // Final sort by full path — result determinism.
    out.sort();
    Ok(out)
}

/// Вывести справку по использованию / Print usage help.
fn print_usage() {
    let text = "\
ogcs-cli — Open Geometry Constraint Solver CLI

USAGE:
    ogcs-cli <COMMAND> [OPTIONS]

COMMANDS:
    solve <file> [--profile <name>] [--threads <n>] [--out <path>]
        Решить модель и вывести отчёт. / Solve a model and print the report.

    analyze <file> [--json]
        Показать DOF, конфликты, избыточность. / Show DOF, conflicts, redundancy.

    bench <dir> [--repeat <n>]
        Бенчмарк всех моделей в директории. / Benchmark all models in a directory.

    convert <from> <to>
        Конвертация между .json и .ogb. / Convert between .json and .ogb.
";
    eprintln!("{text}");
}

// ─────────────────────────────────────────────────────────────────────────────
// Тесты / Tests.
// В CLI-бинаре тесты минимальны: проверяется парсинг аргументов и детектор
// формата. Тяжёлые интеграционные тесты — в tests/ workspace.
// Tests in the CLI binary are minimal: argument parsing and format detector.
// Heavy integration tests live in the workspace tests/.
// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_solve_minimal() {
        let args = vec!["solve".into(), "model.json".into()];
        let cmd = parse_command(&args).unwrap();
        match cmd {
            Cmd::Solve {
                file,
                profile,
                threads,
                out,
            } => {
                assert_eq!(file, PathBuf::from("model.json"));
                assert_eq!(profile, "Precise");
                assert_eq!(threads, 1);
                assert!(out.is_none());
            }
            _ => panic!("expected Solve"),
        }
    }

    #[test]
    fn parse_solve_full() {
        let args = vec![
            "solve".into(),
            "m.json".into(),
            "--profile".into(),
            "Interactive".into(),
            "--threads".into(),
            "4".into(),
            "--out".into(),
            "report.json".into(),
        ];
        let cmd = parse_command(&args).unwrap();
        match cmd {
            Cmd::Solve {
                file,
                profile,
                threads,
                out,
            } => {
                assert_eq!(file, PathBuf::from("m.json"));
                assert_eq!(profile, "Interactive");
                assert_eq!(threads, 4);
                assert_eq!(out, Some(PathBuf::from("report.json")));
            }
            _ => panic!("expected Solve"),
        }
    }

    #[test]
    fn parse_analyze_json_flag() {
        let args = vec!["analyze".into(), "m.ogb".into(), "--json".into()];
        let cmd = parse_command(&args).unwrap();
        match cmd {
            Cmd::Analyze { file, json } => {
                assert_eq!(file, PathBuf::from("m.ogb"));
                assert!(json);
            }
            _ => panic!("expected Analyze"),
        }
    }

    #[test]
    fn parse_bench_defaults() {
        let args = vec!["bench".into(), "corpus".into()];
        let cmd = parse_command(&args).unwrap();
        match cmd {
            Cmd::Bench { dir, repeat } => {
                assert_eq!(dir, PathBuf::from("corpus"));
                assert_eq!(repeat, 3);
            }
            _ => panic!("expected Bench"),
        }
    }

    #[test]
    fn parse_convert() {
        let args = vec!["convert".into(), "a.json".into(), "b.ogb".into()];
        let cmd = parse_command(&args).unwrap();
        match cmd {
            Cmd::Convert { from, to } => {
                assert_eq!(from, PathBuf::from("a.json"));
                assert_eq!(to, PathBuf::from("b.ogb"));
            }
            _ => panic!("expected Convert"),
        }
    }

    #[test]
    fn parse_unknown_command_errors() {
        let args = vec!["frobnicate".into()];
        assert!(parse_command(&args).is_err());
    }

    #[test]
    fn parse_solve_missing_file_errors() {
        let args = vec!["solve".into()];
        assert!(parse_command(&args).is_err());
    }

    #[test]
    fn parse_solve_zero_threads_errors() {
        let args = vec![
            "solve".into(),
            "m.json".into(),
            "--threads".into(),
            "0".into(),
        ];
        assert!(parse_command(&args).is_err());
    }

    #[test]
    fn detect_format_json() {
        assert_eq!(detect_format(Path::new("x.json")).unwrap(), Format::Json);
    }

    #[test]
    fn detect_format_binary() {
        assert_eq!(detect_format(Path::new("x.ogb")).unwrap(), Format::Binary);
    }

    #[test]
    fn detect_format_unknown_errors() {
        assert!(detect_format(Path::new("x.txt")).is_err());
    }
}
