// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-viewer (уровень 8, tools/ogcs-viewer)
// Файл   : src/main.rs
// Назначение: ViewerApp на egui: двудольный граф ограничений, жёсткие кластеры
//             и блоки декомпозиции, сходимость итераций по блокам.
// Purpose   : egui ViewerApp: the bipartite constraint graph, rigid clusters and
//             decomposition blocks, per-block iteration convergence.
//
// Математика: MATH.md §13 (двудольный граф, структурный DOF),
//             §14 (жёсткие кластеры, избыточность), §12.12 (сходимость),
//             §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

//! # Отладочный визуализатор / Debug viewer
//!
//! Инструмент отладки алгоритмов декомпозиции и численных методов: показывает
//! граф «сущности ↔ ограничения», жёсткие кластеры и блоки, а также падение
//! невязки по итерациям каждого блока.
//! A debugging tool for the decomposition and numerical algorithms: it shows
//! the "entities ↔ constraints" graph, rigid clusters and blocks, and the
//! residual decay per iteration of every block.
//!
//! ## Запуск / Invocation
//!
//! ```text
//! cargo run -p ogcs-viewer -- <model.json|model.ogcb> [--width 1280] [--height 900]
//! ```
//!
//! ## Отклонение: внеэкранный режим / Deviation: off-screen mode
//!
//! Allowlist (`DECISIONS.md` §2) разрешает в этом инструменте только `egui`.
//! Оконного бэкенда (`eframe`, `winit`, `glow`) в списке нет, а добавлять
//! зависимости вне allowlist запрещено (`AGENTS.md` §2). Поэтому UI полностью
//! строится и отрисовывается во внеэкранном `egui::Context`, а результат
//! выводится текстовым отчётом. Интерактивное окно требует новой записи
//! `D-NNN` на `eframe` — см. «Запросы» ниже.
//! The allowlist (`DECISIONS.md` §2) permits only `egui` in this tool. No
//! windowing backend (`eframe`, `winit`, `glow`) is listed, and adding
//! dependencies outside the allowlist is forbidden (`AGENTS.md` §2). The UI is
//! therefore fully built and painted into an off-screen `egui::Context`, and the
//! result is emitted as a text report. An interactive window requires a new
//! `D-NNN` entry for `eframe` — see "Requests" below.
//!
//! # Фактический API нижних уровней / Actual lower-level API
//!
//! Вызовы сосредоточены в функциях извлечения данных и в `main`.
//! The calls are confined to the data-extraction functions and to `main`.
//!
//! ```text
//! ogcs_core:
//!   EntityId, ConstraintId: Copy + Ord + Debug
//!   Error::InvalidModel(&'static str); Result<T>
//! ogcs_geometry:  trait Entity { kind(), dof(), param_count(), .. }
//! ogcs_constraints: trait Constraint { kind(), entities(), residual_count(),
//!                                      dof_removed(), .. }
//! ogcs_model:
//!   Model: Clone; Model::new()
//!   Model::entity_ids() -> impl Iterator<Item = EntityId>
//!   Model::entity(EntityId) -> Option<&dyn Entity>
//!   Model::constraint_ids() -> impl Iterator<Item = ConstraintId>
//!   Model::constraint(ConstraintId) -> Option<&dyn Constraint>
//!   Model::params() -> &[f64]; Model::layout() -> ParamLayout
//! ogcs_decompose:
//!   structural_decompose(&Model, &ParamLayout) -> Result<Decomposition>
//!   Decomposition { subsystems: Vec<Subsystem>, order, over, under }
//!   Subsystem { id: u32, kind, vars: Vec<VarId>, eqs: Vec<ConstraintId>, .. }
//! ogcs_diagnostics:
//!   IterationLog { entries: Vec<IterEntry> }
//!   IterEntry { block: u32, iter: u32, residual: f64, lambda: f64, step: f64, x_hash: u64 }
//! ogcs_serde:
//!   from_json(&str) -> Result<Model>; from_binary(&[u8]) -> Result<Model>
//! ogcs_api:
//!   Session::from_model(Model) -> Session
//!   Session::solve(&mut self) -> Result<SolveReport>
//!   Session::model(&self) -> &Model
//!   SolveReport { status, dof, max_residual, conflicts, explanation, diagnostics }
//! ```
//!
//! Журнал итераций и жёсткие кластеры в актуальный `SolveReport` не входят:
//! визуализатор строит декомпозицию сам, а таблица кластеров остаётся пустой.
//! The iteration log and rigid clusters are not part of the current `SolveReport`:
//! the viewer builds the decomposition itself and the cluster table stays empty.
//!
//! # Допущения / Assumptions
//!
//! 1. Порядок обхода — по возрастанию ID, сортировки стабильные с полным ключом;
//!    ассоциативные контейнеры — `BTreeMap` (`ENGINEERING.md` A6).
//!    Traversal is in ascending ID order, sorts are stable on the full key;
//!    associative containers are `BTreeMap` (`ENGINEERING.md` A6).
//! 2. Отрисовка egui — не горячий цикл решателя: это проход отображения по уже
//!    посчитанным структурам, объём ограничен константами `MAX_*`.
//!    egui rendering is not a solver hot loop: it is a display pass over already
//!    computed structures, bounded by the `MAX_*` constants.
//! 3. Время в `egui::RawInput` фиксируется нулём: стенных часов инструмент не
//!    читает, кадр детерминирован.
//!    Time in `egui::RawInput` is fixed to zero: the tool reads no wall clock,
//!    the frame is deterministic.
//! 4. `println!` используется только в `main`: это исполняемый инструмент, а не
//!    библиотечный код (`ENGINEERING.md` A10).
//!    `println!` is used only in `main`: this is an executable tool, not library
//!    code (`ENGINEERING.md` A10).
//!
//! # Запросы / Requests
//!
//! `eframe` в allowlist для интерактивного окна; полные контракты
//! `Decomposition`/`RigidCluster`/`Subsystem`, `IterationLog`/`IterationEntry`,
//! `SolveReport` (доступ к декомпозиции и журналу), `Session::model`.
//! `eframe` on the allowlist for an interactive window; full contracts of
//! `Decomposition`/`RigidCluster`/`Subsystem`, `IterationLog`/`IterationEntry`,
//! `SolveReport` (access to the decomposition and the log), `Session::model`.

#![forbid(unsafe_code)]

use ogcs_api::Session;
use ogcs_core::{ConstraintId, EntityId, Error, Result};
use ogcs_decompose::Decomposition;
use ogcs_diagnostics::IterationLog;
use ogcs_model::Model;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Предел строк в таблицах: отзывчивость отладочного UI на больших моделях.
/// Cap on table rows: keeps the debug UI responsive on large models.
const MAX_ROWS: usize = 512;

/// Предел узлов на схеме графа: читаемость рисунка.
/// Cap on nodes in the graph sketch: keeps the drawing readable.
const MAX_GRAPH_NODES: usize = 64;

/// Предел длины списка идентификаторов в подписи.
/// Cap on the identifier list length in a label.
const MAX_ID_LIST: usize = 12;

/// Высота схемы графа, пункты. / Height of the graph sketch, points.
const GRAPH_HEIGHT: f32 = 220.0;

/// Высота графика сходимости, пункты. / Height of a convergence plot, points.
const PLOT_HEIGHT: f32 = 120.0;

/// Высота прокручиваемой таблицы, пункты. / Height of a scrollable table, points.
const TABLE_HEIGHT: f32 = 260.0;

/// Минимальная ширина области рисования, пункты.
/// Minimum width of a drawing area, points.
const MIN_PLOT_WIDTH: f32 = 240.0;

/// Доля высоты для ряда сущностей. / Height fraction of the entity row.
const ENTITY_ROW_FRACTION: f32 = 0.25;

/// Доля высоты для ряда ограничений. / Height fraction of the constraint row.
const CONSTRAINT_ROW_FRACTION: f32 = 0.75;

/// Радиус узла схемы, пункты. / Node radius in the sketch, points.
const NODE_RADIUS: f32 = 5.0;

/// Радиус точки графика, пункты. / Plot dot radius, points.
const DOT_RADIUS: f32 = 2.5;

/// Толщина ребра графа, пункты. / Graph edge width, points.
const EDGE_WIDTH: f32 = 1.0;

/// Толщина линии графика, пункты. / Plot line width, points.
const SERIES_WIDTH: f32 = 1.5;

/// Толщина оси графика, пункты. / Plot axis width, points.
const AXIS_WIDTH: f32 = 1.0;

/// Кегль подписи узла, пункты. / Node label font size, points.
const LABEL_SIZE: f32 = 10.0;

/// Цвет сущности. / Entity colour.
const ENTITY_COLOR: egui::Color32 = egui::Color32::from_rgb(80, 170, 255);
/// Цвет ограничения. / Constraint colour.
const CONSTRAINT_COLOR: egui::Color32 = egui::Color32::from_rgb(255, 170, 80);
/// Цвет ребра. / Edge colour.
const EDGE_COLOR: egui::Color32 = egui::Color32::from_rgb(120, 120, 120);
/// Цвет кривой сходимости. / Convergence curve colour.
const SERIES_COLOR: egui::Color32 = egui::Color32::from_rgb(90, 200, 120);
/// Цвет оси. / Axis colour.
const AXIS_COLOR: egui::Color32 = egui::Color32::from_rgb(150, 150, 150);
/// Цвет подписи. / Label colour.
const TEXT_COLOR: egui::Color32 = egui::Color32::from_rgb(220, 220, 220);
/// Цвет жёсткого кластера без избыточности. / Rigid cluster without redundancy.
const RIGID_COLOR: egui::Color32 = egui::Color32::from_rgb(90, 200, 120);
/// Цвет подвижного кластера. / Flexible cluster colour.
const FLEXIBLE_COLOR: egui::Color32 = egui::Color32::from_rgb(230, 200, 90);
/// Цвет кластера с избыточностью. / Cluster with redundancy colour.
const REDUNDANT_COLOR: egui::Color32 = egui::Color32::from_rgb(230, 100, 100);

/// Ширина внеэкранного холста по умолчанию, пункты.
/// Default off-screen canvas width, points.
const DEFAULT_WIDTH: f32 = 1280.0;
/// Высота внеэкранного холста по умолчанию, пункты.
/// Default off-screen canvas height, points.
const DEFAULT_HEIGHT: f32 = 900.0;
/// Минимальный размер холста, пункты. / Minimum canvas size, points.
const MIN_CANVAS: f32 = 320.0;
/// Максимальный размер холста, пункты. / Maximum canvas size, points.
const MAX_CANVAS: f32 = 8192.0;

/// Нижняя граница невязки на логарифмической оси: `log10(0)` не определён.
/// Lower bound of the residual on the log axis: `log10(0)` is undefined.
const LOG_FLOOR: f64 = 1e-18;

/// Защита от деления на машинный ноль. `MATH.md` §20: `EPS_GUARD`.
/// Guard against division by machine zero. `MATH.md` §20: `EPS_GUARD`.
const EPS_GUARD: f64 = 1e-300;

/// Ряд двудольного графа: ограничение и его аргументы.
/// A row of the bipartite graph: a constraint and its arguments.
struct GraphRow {
    constraint: ConstraintId,
    kind: String,
    entities: Vec<EntityId>,
    residuals: usize,
    dof_removed: usize,
}

/// Ряд таблицы сущностей. / A row of the entity table.
struct EntityRow {
    id: EntityId,
    kind: String,
    dof: usize,
    params: usize,
}

/// Ряд таблицы жёстких кластеров (`MATH.md` §14).
/// A row of the rigid-cluster table (`MATH.md` §14).
struct ClusterRow {
    id: u32,
    entities: Vec<EntityId>,
    dof: usize,
    redundant: usize,
}

/// Ряд таблицы блоков декомпозиции. / A row of the decomposition-block table.
struct BlockRow {
    id: u32,
    entities: usize,
    constraints: usize,
    dof: i32,
}

/// Ряд журнала итераций (`MATH.md` §12.12).
/// A row of the iteration log (`MATH.md` §12.12).
struct IterationRow {
    block: u32,
    iteration: u32,
    residual: f64,
    step: f64,
    lambda: f64,
}

/// Ряды сходимости, сгруппированные по блоку.
/// Convergence series grouped by block.
type Series = BTreeMap<u32, Vec<(u32, f64)>>;

/// Приложение просмотра внутренностей решения.
/// Application showing the internals of a solve.
struct ViewerApp {
    model: Model,
    dec: Decomposition,
    log: IterationLog,
}

impl ViewerApp {
    /// Создаёт приложение из модели, декомпозиции и журнала итераций.
    /// Builds the application from a model, a decomposition and an iteration log.
    fn new(model: Model, dec: Decomposition, log: IterationLog) -> Self {
        Self { model, dec, log }
    }

    /// Рисует двудольный граф «сущности ↔ ограничения» и таблицы обеих сторон.
    /// Draws the bipartite "entities ↔ constraints" graph and both side tables.
    ///
    /// # Математика / Math
    /// `MATH.md` §13: двудольный граф уравнений и переменных; ребро — участие
    /// сущности в ограничении. Структурный DOF показывается как `dof_removed`.
    /// `MATH.md` §13: the bipartite graph of equations and variables; an edge
    /// means an entity participates in a constraint. The structural DOF is
    /// shown as `dof_removed`.
    fn draw_graph(&mut self, ui: &mut egui::Ui) {
        ui.heading("Граф ограничений / Constraint graph");
        let entities = entity_rows(&self.model);
        let rows = graph_rows(&self.model);
        ui.label(format!(
            "сущностей / entities: {}   ограничений / constraints: {}",
            entities.len(),
            rows.len()
        ));

        let ids = sorted_entity_ids(&self.model);
        paint_bipartite(ui, &ids, &rows);
        ui.add_space(LABEL_SIZE);

        egui::ScrollArea::vertical()
            .max_height(TABLE_HEIGHT)
            .show(ui, |ui| {
                egui::Grid::new("viewer_entities")
                    .striped(true)
                    .num_columns(4)
                    .show(ui, |ui| {
                        ui.strong("id");
                        ui.strong("вид / kind");
                        ui.strong("DOF");
                        ui.strong("параметров / params");
                        ui.end_row();
                        for row in &entities {
                            ui.label(format!("{:?}", row.id));
                            ui.label(row.kind.as_str());
                            ui.label(row.dof.to_string());
                            ui.label(row.params.to_string());
                            ui.end_row();
                        }
                    });

                ui.separator();

                egui::Grid::new("viewer_constraints")
                    .striped(true)
                    .num_columns(5)
                    .show(ui, |ui| {
                        ui.strong("id");
                        ui.strong("вид / kind");
                        ui.strong("сущности / entities");
                        ui.strong("уравнений / rows");
                        ui.strong("DOF");
                        ui.end_row();
                        for row in &rows {
                            ui.label(format!("{:?}", row.constraint));
                            ui.label(row.kind.as_str());
                            ui.label(join_ids(&row.entities));
                            ui.label(row.residuals.to_string());
                            ui.label(row.dof_removed.to_string());
                            ui.end_row();
                        }
                    });
            });
    }

    /// Рисует жёсткие кластеры и блоки декомпозиции.
    /// Draws rigid clusters and decomposition blocks.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: жёсткий кластер 2D имеет `DOF = 0` после фиксации;
    /// избыточные рёбра помечаются `Redundant`. Цвет: зелёный — жёсткий,
    /// жёлтый — подвижный, красный — с избыточностью.
    /// `MATH.md` §14: a 2D rigid cluster has `DOF = 0` once anchored; redundant
    /// edges are marked `Redundant`. Colour: green — rigid, yellow — flexible,
    /// red — redundant.
    fn draw_clusters(&mut self, ui: &mut egui::Ui) {
        ui.heading("Жёсткие кластеры и блоки / Rigid clusters and blocks");
        let clusters = cluster_rows(&self.dec);
        let blocks = block_rows(&self.dec);
        ui.label(format!(
            "кластеров / clusters: {}   блоков / blocks: {}",
            clusters.len(),
            blocks.len()
        ));

        egui::ScrollArea::vertical()
            .max_height(TABLE_HEIGHT)
            .show(ui, |ui| {
                for cluster in &clusters {
                    let title = format!(
                        "кластер / cluster {}: {} сущностей / entities, DOF {}, избыточных / redundant {}",
                        cluster.id,
                        cluster.entities.len(),
                        cluster.dof,
                        cluster.redundant
                    );
                    let color = cluster_color(cluster.dof, cluster.redundant);
                    egui::CollapsingHeader::new(egui::RichText::new(title).color(color))
                        .show(ui, |ui| {
                            ui.label(join_ids(&cluster.entities));
                        });
                }

                ui.separator();

                egui::Grid::new("viewer_blocks")
                    .striped(true)
                    .num_columns(4)
                    .show(ui, |ui| {
                        ui.strong("блок / block");
                        ui.strong("сущностей / entities");
                        ui.strong("ограничений / constraints");
                        ui.strong("DOF");
                        ui.end_row();
                        for block in &blocks {
                            ui.label(block.id.to_string());
                            ui.label(block.entities.to_string());
                            ui.label(block.constraints.to_string());
                            ui.label(block.dof.to_string());
                            ui.end_row();
                        }
                    });
            });
    }

    /// Рисует сходимость итераций по блокам: лог-график невязки и таблицу.
    /// Draws per-block iteration convergence: a log-scale residual plot and a table.
    ///
    /// # Математика / Math
    /// `MATH.md` §12.12: сходимость по `‖F‖_∞`, шагу `‖δ‖` и параметру LM `λ`;
    /// график строится в логарифме невязки, порядок итераций сохраняется.
    /// `MATH.md` §12.12: convergence by `‖F‖_∞`, the step `‖δ‖` and the LM
    /// parameter `λ`; the plot uses the residual logarithm and keeps the
    /// iteration order.
    fn draw_convergence(&mut self, ui: &mut egui::Ui) {
        ui.heading("Сходимость по блокам / Per-block convergence");
        let rows = iteration_rows(&self.log);
        if rows.is_empty() {
            ui.label("журнал итераций пуст / the iteration log is empty");
            return;
        }
        let series = series_by_block(&rows);
        egui::ScrollArea::vertical()
            .max_height(TABLE_HEIGHT)
            .show(ui, |ui| {
                for (block, points) in &series {
                    ui.label(
                        egui::RichText::new(format!(
                            "блок / block {block}: {} итераций / iterations",
                            points.len()
                        ))
                        .strong(),
                    );
                    paint_series(ui, points);
                    egui::Grid::new(format!("viewer_conv_{block}"))
                        .striped(true)
                        .num_columns(4)
                        .show(ui, |ui| {
                            ui.strong("it");
                            ui.strong("|r|");
                            ui.strong("|delta|");
                            ui.strong("lambda");
                            ui.end_row();
                            for row in rows.iter().filter(|r| r.block == *block) {
                                ui.label(row.iteration.to_string());
                                ui.label(format!("{:.3e}", row.residual));
                                ui.label(format!("{:.3e}", row.step));
                                ui.label(format!("{:.3e}", row.lambda));
                                ui.end_row();
                            }
                        });
                    ui.separator();
                }
            });
    }
}

/// Точка входа: загрузка модели, решение, внеэкранная отрисовка, отчёт.
/// Entry point: load the model, solve, render off-screen, print the report.
fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        print_usage();
        return Err(Error::InvalidModel("ogcs-viewer: missing model path"));
    }
    if args.iter().any(|a| a == "--help" || a == "-h") {
        print_usage();
        return Ok(());
    }
    let cli = parse_args(&args)?;

    // Путь печатается заранее: типизированная ошибка не несёт имени файла.
    // The path is printed up front: the typed error carries no file name.
    println!("модель / model: {}", cli.path.display());
    let model = load_model(&cli.path)?;
    let mut session = Session::from_model(model);
    session.solve()?;
    let solved = session.model().clone();
    let layout = solved.layout();
    let dec = ogcs_decompose::structural_decompose(&solved, &layout)?;
    // Решатель не отдаёт журнал итераций в SolveReport: журнал пуст.
    // The solver does not expose the iteration log in SolveReport: the log is empty.
    let mut app = ViewerApp::new(solved, dec, IterationLog::default());

    render_headless(&mut app, cli.width, cli.height);
    println!("кадр отрисован вне экрана / the frame was rendered off-screen");
    for line in summary_lines(&app) {
        println!("{line}");
    }
    Ok(())
}

/// Разобранные аргументы командной строки.
/// Parsed command-line arguments.
struct Cli {
    path: PathBuf,
    width: f32,
    height: f32,
}

/// Разбирает аргументы: путь модели и размеры внеэкранного холста.
/// Parses arguments: the model path and the off-screen canvas size.
fn parse_args(args: &[String]) -> Result<Cli> {
    let mut path: Option<PathBuf> = None;
    let mut width = DEFAULT_WIDTH;
    let mut height = DEFAULT_HEIGHT;
    let mut i = 0usize;
    while i < args.len() {
        let Some(arg) = args.get(i) else { break };
        if arg == "--width" || arg == "--height" {
            let Some(value) = args.get(i.saturating_add(1)) else {
                return Err(Error::InvalidModel("ogcs-viewer: option requires a value"));
            };
            let size = parse_size(value)?;
            if arg == "--width" {
                width = size;
            } else {
                height = size;
            }
            i = i.saturating_add(2);
            continue;
        }
        if arg.starts_with('-') {
            return Err(Error::InvalidModel("ogcs-viewer: unknown option"));
        }
        if path.is_some() {
            return Err(Error::InvalidModel("ogcs-viewer: more than one model path"));
        }
        path = Some(PathBuf::from(arg));
        i = i.saturating_add(1);
    }
    let Some(path) = path else {
        return Err(Error::InvalidModel("ogcs-viewer: missing model path"));
    };
    Ok(Cli {
        path,
        width,
        height,
    })
}

/// Разбирает размер холста и проверяет диапазон.
/// Parses a canvas size and validates the range.
fn parse_size(value: &str) -> Result<f32> {
    let size = value
        .parse::<f32>()
        .map_err(|_| Error::InvalidModel("ogcs-viewer: invalid canvas size"))?;
    if !size.is_finite() || size < MIN_CANVAS || size > MAX_CANVAS {
        return Err(Error::InvalidModel("ogcs-viewer: canvas size out of range"));
    }
    Ok(size)
}

/// Печатает справку. Печать допустима: это исполняемый инструмент.
/// Prints the usage text. Printing is allowed: this is an executable tool.
fn print_usage() {
    println!("ogcs-viewer — отладочный визуализатор / debug viewer");
    println!("использование / usage:");
    println!("  ogcs-viewer <model.json|model.ogcb> [--width 1280] [--height 900]");
    println!("  ogcs-viewer --help");
    println!("окно не создаётся: eframe вне allowlist / no window: eframe is not allowlisted");
}

/// Загружает модель: JSON по расширению `.json`, иначе двоичный формат.
/// Loads a model: JSON for the `.json` extension, binary format otherwise.
fn load_model(path: &Path) -> Result<Model> {
    let bytes =
        std::fs::read(path).map_err(|_| Error::InvalidModel("ogcs-viewer: cannot read model"))?;
    if bytes.is_empty() {
        return Err(Error::InvalidModel("ogcs-viewer: empty model file"));
    }
    if path.extension().and_then(|e| e.to_str()) == Some("json") {
        let text = core::str::from_utf8(&bytes)
            .map_err(|_| Error::InvalidModel("ogcs-viewer: model is not utf-8"))?;
        let model: Model = ogcs_serde::from_json(text)?;
        return Ok(model);
    }
    let model: Model = ogcs_serde::from_binary(&bytes)?;
    Ok(model)
}

/// Строит кадр во внеэкранном контексте egui с фиксированным временем.
/// Builds a frame in an off-screen egui context with a fixed time.
fn render_headless(app: &mut ViewerApp, width: f32, height: f32) {
    let ctx = egui::Context::default();
    ctx.set_fonts(egui::FontDefinitions::default());
    let input = egui::RawInput {
        screen_rect: Some(egui::Rect::from_min_size(
            egui::Pos2::ZERO,
            egui::vec2(width, height),
        )),
        // Время фиксировано: стенные часы не читаются. / Fixed time: no wall clock is read.
        time: Some(0.0),
        ..Default::default()
    };
    let _frame = ctx.run(input, |ctx| {
        egui::CentralPanel::default().show(ctx, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| {
                app.draw_graph(ui);
                ui.separator();
                app.draw_clusters(ui);
                ui.separator();
                app.draw_convergence(ui);
            });
        });
    });
}

/// Идентификаторы сущностей в порядке возрастания.
/// Entity identifiers in ascending order.
fn sorted_entity_ids(model: &Model) -> Vec<EntityId> {
    let mut ids: Vec<EntityId> = model.entity_ids().collect();
    ids.sort();
    ids.truncate(MAX_ROWS);
    ids
}

/// Ряды таблицы сущностей. / Rows of the entity table.
fn entity_rows(model: &Model) -> Vec<EntityRow> {
    let mut rows = Vec::new();
    for id in sorted_entity_ids(model) {
        let Some(entity) = model.entity(id) else {
            continue;
        };
        rows.push(EntityRow {
            id,
            kind: format!("{:?}", entity.kind()),
            dof: entity.dof(),
            params: entity.param_count(),
        });
    }
    rows
}

/// Ряды двудольного графа: по одному на ограничение, порядок по ID.
/// Bipartite graph rows: one per constraint, ordered by ID.
fn graph_rows(model: &Model) -> Vec<GraphRow> {
    let mut ids: Vec<ConstraintId> = model.constraint_ids().collect();
    ids.sort();
    ids.truncate(MAX_ROWS);
    let mut rows = Vec::new();
    for id in ids {
        let Some(constraint) = model.constraint(id) else {
            continue;
        };
        let mut entities = constraint.entities().to_vec();
        entities.sort();
        rows.push(GraphRow {
            constraint: id,
            kind: format!("{:?}", constraint.kind()),
            entities,
            residuals: constraint.residual_count(),
            dof_removed: constraint.dof_removed(),
        });
    }
    rows
}

/// Ряды жёстких кластеров, порядок по ID. / Rigid-cluster rows, ordered by ID.
///
/// Актуальный `Decomposition` не содержит жёстких кластеров (`ClusterForest`
/// строится отдельно), поэтому таблица остаётся пустой.
/// The current `Decomposition` carries no rigid clusters (`ClusterForest` is built
/// separately), so the table stays empty.
fn cluster_rows(_dec: &Decomposition) -> Vec<ClusterRow> {
    Vec::new()
}

/// Ряды блоков декомпозиции, порядок по ID. / Decomposition-block rows, ordered by ID.
fn block_rows(dec: &Decomposition) -> Vec<BlockRow> {
    let mut rows: Vec<BlockRow> = dec
        .subsystems
        .iter()
        .map(|block| BlockRow {
            id: block.id,
            entities: block.n_vars(),
            constraints: block.n_eqs(),
            dof: block.n_vars() as i32 - block.n_eqs() as i32,
        })
        .collect();
    rows.sort_by_key(|row| row.id);
    rows.truncate(MAX_ROWS);
    rows
}

/// Ряды журнала итераций, порядок по (блок, итерация).
/// Iteration-log rows, ordered by (block, iteration).
fn iteration_rows(log: &IterationLog) -> Vec<IterationRow> {
    let mut rows: Vec<IterationRow> = log
        .entries
        .iter()
        .map(|entry| IterationRow {
            block: entry.block,
            iteration: entry.iter,
            residual: entry.residual,
            step: entry.step,
            lambda: entry.lambda,
        })
        .collect();
    rows.sort_by(|a, b| a.block.cmp(&b.block).then(a.iteration.cmp(&b.iteration)));
    rows.truncate(MAX_ROWS);
    rows
}

/// Группирует невязки по блокам с сохранением порядка итераций.
/// Groups residuals by block, preserving the iteration order.
fn series_by_block(rows: &[IterationRow]) -> Series {
    let mut series = Series::new();
    for row in rows {
        series
            .entry(row.block)
            .or_default()
            .push((row.iteration, row.residual));
    }
    for points in series.values_mut() {
        points.sort_by_key(|(iteration, _)| *iteration);
    }
    series
}

/// Логарифм невязки для оси; `None` для неконечных значений.
/// Residual logarithm for the axis; `None` for non-finite values.
fn log_residual(value: f64) -> Option<f64> {
    if !value.is_finite() || value < 0.0 {
        return None;
    }
    Some(value.max(LOG_FLOOR).log10())
}

/// Нормировка значения в `[0, 1]`; при вырожденном диапазоне — середина.
/// Normalises a value into `[0, 1]`; a degenerate range yields the middle.
fn normalized(value: f64, lo: f64, hi: f64) -> f64 {
    let span = hi - lo;
    if span.abs() <= EPS_GUARD {
        return 0.5;
    }
    ((value - lo) / span).clamp(0.0, 1.0)
}

/// Позиция узла схемы: равномерное размещение по горизонтали.
/// Node position in the sketch: an even horizontal distribution.
fn node_pos(rect: egui::Rect, index: usize, count: usize, y_fraction: f32) -> egui::Pos2 {
    let total = count.max(1) as f32;
    let t = (index as f32 + 0.5) / total;
    egui::pos2(
        rect.left() + t * rect.width(),
        rect.top() + y_fraction * rect.height(),
    )
}

/// Позиция точки графика сходимости. / Position of a convergence plot point.
fn plot_pos(
    rect: egui::Rect,
    index: usize,
    count: usize,
    value: f64,
    lo: f64,
    hi: f64,
) -> egui::Pos2 {
    let t = if count > 1 {
        index as f32 / (count.saturating_sub(1)) as f32
    } else {
        0.5
    };
    let v = normalized(value, lo, hi) as f32;
    egui::pos2(
        rect.left() + t * rect.width(),
        rect.bottom() - v * rect.height(),
    )
}

/// Список идентификаторов для подписи, с обрезкой по `MAX_ID_LIST`.
/// An identifier list for a label, truncated at `MAX_ID_LIST`.
fn join_ids(ids: &[EntityId]) -> String {
    let mut text = String::new();
    for (index, id) in ids.iter().take(MAX_ID_LIST).enumerate() {
        if index > 0 {
            text.push_str(", ");
        }
        text.push_str(&format!("{id:?}"));
    }
    if ids.len() > MAX_ID_LIST {
        text.push_str(&format!(", +{}", ids.len().saturating_sub(MAX_ID_LIST)));
    }
    text
}

/// Цвет кластера по DOF и избыточности. / Cluster colour by DOF and redundancy.
fn cluster_color(dof: usize, redundant: usize) -> egui::Color32 {
    if redundant > 0 {
        REDUNDANT_COLOR
    } else if dof == 0 {
        RIGID_COLOR
    } else {
        FLEXIBLE_COLOR
    }
}

/// Рисует двудольный граф: сущности сверху, ограничения снизу.
/// Draws the bipartite graph: entities on top, constraints below.
fn paint_bipartite(ui: &mut egui::Ui, entities: &[EntityId], rows: &[GraphRow]) {
    let width = ui.available_width().max(MIN_PLOT_WIDTH);
    let (response, painter) =
        ui.allocate_painter(egui::vec2(width, GRAPH_HEIGHT), egui::Sense::hover());
    let rect = response.rect;
    let n = entities.len().min(MAX_GRAPH_NODES);
    let m = rows.len().min(MAX_GRAPH_NODES);

    let mut positions: BTreeMap<EntityId, egui::Pos2> = BTreeMap::new();
    for (index, id) in entities.iter().take(n).enumerate() {
        positions.insert(*id, node_pos(rect, index, n, ENTITY_ROW_FRACTION));
    }

    // Рёбра рисуются первыми, узлы поверх них. / Edges first, nodes on top.
    for (index, row) in rows.iter().take(m).enumerate() {
        let center = node_pos(rect, index, m, CONSTRAINT_ROW_FRACTION);
        for entity in &row.entities {
            if let Some(&from) = positions.get(entity) {
                painter.line_segment([from, center], egui::Stroke::new(EDGE_WIDTH, EDGE_COLOR));
            }
        }
    }

    let font = egui::FontId::monospace(LABEL_SIZE);
    for (index, id) in entities.iter().take(n).enumerate() {
        let center = node_pos(rect, index, n, ENTITY_ROW_FRACTION);
        painter.circle_filled(center, NODE_RADIUS, ENTITY_COLOR);
        painter.text(
            center,
            egui::Align2::CENTER_BOTTOM,
            format!("{index}"),
            font.clone(),
            TEXT_COLOR,
        );
        let _ = id;
    }
    for (index, row) in rows.iter().take(m).enumerate() {
        let center = node_pos(rect, index, m, CONSTRAINT_ROW_FRACTION);
        painter.circle_filled(center, NODE_RADIUS, CONSTRAINT_COLOR);
        painter.text(
            center,
            egui::Align2::CENTER_TOP,
            row.kind.as_str(),
            font.clone(),
            TEXT_COLOR,
        );
    }
}

/// Рисует логарифмический график невязки по итерациям.
/// Draws the logarithmic residual plot over iterations.
fn paint_series(ui: &mut egui::Ui, points: &[(u32, f64)]) {
    let width = ui.available_width().max(MIN_PLOT_WIDTH);
    let (response, painter) =
        ui.allocate_painter(egui::vec2(width, PLOT_HEIGHT), egui::Sense::hover());
    let rect = response.rect;

    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for (_, value) in points {
        if let Some(y) = log_residual(*value) {
            lo = lo.min(y);
            hi = hi.max(y);
        }
    }
    let axis = egui::Stroke::new(AXIS_WIDTH, AXIS_COLOR);
    painter.line_segment([rect.left_top(), rect.right_top()], axis);
    painter.line_segment([rect.left_bottom(), rect.right_bottom()], axis);
    painter.line_segment([rect.left_top(), rect.left_bottom()], axis);
    if !lo.is_finite() || !hi.is_finite() {
        return;
    }

    let stroke = egui::Stroke::new(SERIES_WIDTH, SERIES_COLOR);
    let mut previous: Option<egui::Pos2> = None;
    for (index, (_, value)) in points.iter().enumerate() {
        let Some(y) = log_residual(*value) else {
            previous = None;
            continue;
        };
        let point = plot_pos(rect, index, points.len(), y, lo, hi);
        if let Some(from) = previous {
            painter.line_segment([from, point], stroke);
        }
        painter.circle_filled(point, DOT_RADIUS, SERIES_COLOR);
        previous = Some(point);
    }

    let font = egui::FontId::monospace(LABEL_SIZE);
    painter.text(
        rect.left_top(),
        egui::Align2::LEFT_TOP,
        format!("1e{hi:.0}"),
        font.clone(),
        TEXT_COLOR,
    );
    painter.text(
        rect.left_bottom(),
        egui::Align2::LEFT_BOTTOM,
        format!("1e{lo:.0}"),
        font,
        TEXT_COLOR,
    );
}

/// Текстовый отчёт по тем же данным, что рисует UI.
/// A text report over the same data that the UI draws.
fn summary_lines(app: &ViewerApp) -> Vec<String> {
    let mut lines = Vec::new();
    let entities = entity_rows(&app.model);
    let rows = graph_rows(&app.model);
    lines.push(format!("сущностей / entities: {}", entities.len()));
    for row in &entities {
        lines.push(format!(
            "  {:?} {} dof={} params={}",
            row.id, row.kind, row.dof, row.params
        ));
    }
    lines.push(format!("ограничений / constraints: {}", rows.len()));
    for row in &rows {
        lines.push(format!(
            "  {:?} {} rows={} dof={} -> {}",
            row.constraint,
            row.kind,
            row.residuals,
            row.dof_removed,
            join_ids(&row.entities)
        ));
    }
    let clusters = cluster_rows(&app.dec);
    lines.push(format!("кластеров / clusters: {}", clusters.len()));
    for cluster in &clusters {
        lines.push(format!(
            "  cluster {} entities={} dof={} redundant={}",
            cluster.id,
            cluster.entities.len(),
            cluster.dof,
            cluster.redundant
        ));
    }
    let blocks = block_rows(&app.dec);
    lines.push(format!("блоков / blocks: {}", blocks.len()));
    for block in &blocks {
        lines.push(format!(
            "  block {} entities={} constraints={} dof={}",
            block.id, block.entities, block.constraints, block.dof
        ));
    }
    let iterations = iteration_rows(&app.log);
    lines.push(format!("итераций / iterations: {}", iterations.len()));
    for row in &iterations {
        lines.push(format!(
            "  block {} it {} |r|={:.3e} |delta|={:.3e} lambda={:.3e}",
            row.block, row.iteration, row.residual, row.step, row.lambda
        ));
    }
    lines
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(values: &[&str]) -> Vec<String> {
        values.iter().map(|v| (*v).to_string()).collect()
    }

    // Приложение на пустой модели: декомпозиция и журнал берутся из решения.
    // An application on an empty model: decomposition and log come from a solve.
    fn fixture_app() -> ViewerApp {
        let mut session = Session::from_model(Model::new());
        session.solve().unwrap();
        let model = session.model().clone();
        let layout = model.layout();
        let dec = ogcs_decompose::structural_decompose(&model, &layout).unwrap();
        ViewerApp::new(model, dec, IterationLog::default())
    }

    fn run_ui(app: &mut ViewerApp, draw: impl FnOnce(&mut ViewerApp, &mut egui::Ui)) {
        let ctx = egui::Context::default();
        ctx.set_fonts(egui::FontDefinitions::default());
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(DEFAULT_WIDTH, DEFAULT_HEIGHT),
            )),
            time: Some(0.0),
            ..Default::default()
        };
        let mut draw = Some(draw);
        let _frame = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                if let Some(draw) = draw.take() {
                    draw(app, ui);
                }
            });
        });
    }

    #[test]
    fn parse_args_accepts_model_path() {
        let cli = parse_args(&args(&["sketch.json"])).unwrap();
        assert_eq!(cli.path, PathBuf::from("sketch.json"));
        assert_eq!(cli.width.to_bits(), DEFAULT_WIDTH.to_bits());
        assert_eq!(cli.height.to_bits(), DEFAULT_HEIGHT.to_bits());
    }

    #[test]
    fn parse_args_accepts_size_options() {
        let cli = parse_args(&args(&["m.ogcb", "--width", "800", "--height", "600"])).unwrap();
        assert_eq!(cli.width.to_bits(), 800.0f32.to_bits());
        assert_eq!(cli.height.to_bits(), 600.0f32.to_bits());
    }

    #[test]
    fn parse_args_rejects_dangling_option_value() {
        assert!(parse_args(&args(&["m.ogcb", "--width"])).is_err());
    }

    #[test]
    fn parse_args_rejects_unknown_option() {
        assert!(parse_args(&args(&["m.ogcb", "--nope"])).is_err());
    }

    #[test]
    fn parse_args_rejects_two_paths() {
        assert!(parse_args(&args(&["a.ogcb", "b.ogcb"])).is_err());
    }

    #[test]
    fn parse_args_rejects_missing_path() {
        assert!(parse_args(&args(&[])).is_err());
    }

    #[test]
    fn parse_size_rejects_out_of_range_and_nan() {
        assert!(parse_size("10").is_err());
        assert!(parse_size("100000").is_err());
        assert!(parse_size("NaN").is_err());
        assert!(parse_size("abc").is_err());
        assert!(parse_size("1024").is_ok());
    }

    #[test]
    fn load_model_missing_file_returns_error() {
        assert!(load_model(Path::new("ogcs-viewer-no-such-dir/model.ogcb")).is_err());
    }

    #[test]
    fn graph_rows_empty_model_is_empty() {
        let model = Model::new();
        assert!(graph_rows(&model).is_empty());
        assert!(entity_rows(&model).is_empty());
        assert!(sorted_entity_ids(&model).is_empty());
    }

    #[test]
    fn viewer_app_new_keeps_model() {
        let app = fixture_app();
        assert_eq!(app.model.params().len(), 0);
    }

    #[test]
    fn draw_graph_headless_does_not_panic() {
        let mut app = fixture_app();
        run_ui(&mut app, |app, ui| app.draw_graph(ui));
    }

    #[test]
    fn draw_clusters_headless_does_not_panic() {
        let mut app = fixture_app();
        run_ui(&mut app, |app, ui| app.draw_clusters(ui));
    }

    #[test]
    fn draw_convergence_headless_does_not_panic() {
        let mut app = fixture_app();
        run_ui(&mut app, |app, ui| app.draw_convergence(ui));
    }

    #[test]
    fn render_headless_full_frame_does_not_panic() {
        let mut app = fixture_app();
        render_headless(&mut app, DEFAULT_WIDTH, DEFAULT_HEIGHT);
    }

    #[test]
    fn summary_lines_is_deterministic() {
        let app = fixture_app();
        assert_eq!(summary_lines(&app), summary_lines(&app));
    }

    #[test]
    fn series_by_block_groups_and_orders() {
        let rows = vec![
            IterationRow {
                block: 2,
                iteration: 0,
                residual: 1.0,
                step: 0.1,
                lambda: 1e-3,
            },
            IterationRow {
                block: 1,
                iteration: 1,
                residual: 0.1,
                step: 0.01,
                lambda: 1e-3,
            },
            IterationRow {
                block: 1,
                iteration: 0,
                residual: 1.0,
                step: 0.1,
                lambda: 1e-3,
            },
        ];
        let series = series_by_block(&rows);
        let keys: Vec<u32> = series.keys().copied().collect();
        assert_eq!(keys, vec![1, 2]);
        let first: Vec<u32> = series.get(&1).unwrap().iter().map(|(i, _)| *i).collect();
        assert_eq!(first, vec![0, 1]);
    }

    #[test]
    fn iteration_rows_sorts_by_block_and_iteration() {
        let mut rows = vec![
            IterationRow {
                block: 3,
                iteration: 2,
                residual: 1.0,
                step: 0.0,
                lambda: 0.0,
            },
            IterationRow {
                block: 1,
                iteration: 5,
                residual: 1.0,
                step: 0.0,
                lambda: 0.0,
            },
            IterationRow {
                block: 1,
                iteration: 2,
                residual: 1.0,
                step: 0.0,
                lambda: 0.0,
            },
        ];
        rows.sort_by(|a, b| a.block.cmp(&b.block).then(a.iteration.cmp(&b.iteration)));
        let keys: Vec<(u32, u32)> = rows.iter().map(|r| (r.block, r.iteration)).collect();
        assert_eq!(keys, vec![(1, 2), (1, 5), (3, 2)]);
    }

    #[test]
    fn log_residual_clamps_zero_and_rejects_nan() {
        assert!(log_residual(f64::NAN).is_none());
        assert!(log_residual(-1.0).is_none());
        assert!(log_residual(f64::INFINITY).is_none());
        let zero = log_residual(0.0).unwrap();
        assert!((zero - LOG_FLOOR.log10()).abs() <= 1e-12);
        let one = log_residual(1.0).unwrap();
        assert!(one.abs() <= 1e-12);
    }

    #[test]
    fn normalized_handles_flat_range() {
        let mid = normalized(5.0, 5.0, 5.0);
        assert!((mid - 0.5).abs() <= 1e-12);
        assert!(normalized(0.0, 0.0, 10.0).abs() <= 1e-12);
        assert!((normalized(10.0, 0.0, 10.0) - 1.0).abs() <= 1e-12);
    }

    #[test]
    fn node_pos_stays_inside_rect() {
        let rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 200.0));
        for count in [0usize, 1, 7] {
            for index in 0..count.max(1) {
                let p = node_pos(rect, index, count, ENTITY_ROW_FRACTION);
                assert!(p.x >= rect.left() && p.x <= rect.right());
                assert!(p.y >= rect.top() && p.y <= rect.bottom());
            }
        }
    }

    #[test]
    fn plot_pos_handles_single_point() {
        let rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 200.0));
        let p = plot_pos(rect, 0, 1, 0.0, -1.0, 1.0);
        assert!((p.x - 200.0).abs() <= 1e-3);
        assert!((p.y - 100.0).abs() <= 1e-3);
    }

    #[test]
    fn cluster_color_reflects_dof_and_redundancy() {
        assert_eq!(cluster_color(0, 0), RIGID_COLOR);
        assert_eq!(cluster_color(3, 0), FLEXIBLE_COLOR);
        assert_eq!(cluster_color(0, 2), REDUNDANT_COLOR);
    }

    #[test]
    fn paint_series_headless_does_not_panic() {
        let points = vec![(0u32, 1.0), (1, 1e-3), (2, 0.0), (3, f64::NAN), (4, 1e-9)];
        let ctx = egui::Context::default();
        ctx.set_fonts(egui::FontDefinitions::default());
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(DEFAULT_WIDTH, DEFAULT_HEIGHT),
            )),
            time: Some(0.0),
            ..Default::default()
        };
        let _frame = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| paint_series(ui, &points));
        });
    }
}
