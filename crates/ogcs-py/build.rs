// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-py (уровень 8)
// Файл   : build.rs
// Назначение: поиск каталога libpython для линковки тестов без python3-dev.
// Purpose   : locate the libpython directory to link tests without python3-dev.
//
// Математика: нет. / None.
// Зависимости: только время сборки (std и интерпретатор Python). / Build time only.

use std::path::Path;
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-env-changed=PYO3_PYTHON");
    let python = std::env::var("PYO3_PYTHON").unwrap_or_else(|_| String::from("python3"));
    let output = match Command::new(&python)
        .args([
            "-c",
            "import sysconfig; print(sysconfig.get_config_var('LIBPL') or '')",
        ])
        .output()
    {
        Ok(o) if o.status.success() => o,
        _ => return,
    };
    let libpl = String::from_utf8_lossy(&output.stdout);
    let libpl = libpl.trim();
    if libpl.is_empty() || !Path::new(libpl).is_dir() {
        return;
    }
    // Симлинк `libpython*.so` может лежать только в каталоге конфигурации Python
    // (дистрибутивы без `python3-dev`): добавляем его в путь поиска линкера.
    // The `libpython*.so` symlink may reside only in the Python config directory
    // (distributions without `python3-dev`): add it to the linker search path.
    let has_libpython = std::fs::read_dir(libpl)
        .map(|rd| {
            rd.flatten().any(|e| {
                e.file_name()
                    .to_str()
                    .is_some_and(|n| n.starts_with("libpython") && n.ends_with(".so"))
            })
        })
        .unwrap_or(false);
    if has_libpython {
        println!("cargo:rustc-link-search=native={libpl}");
    }
}
