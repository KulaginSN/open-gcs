# ogcs-expr — выражения и параметры

Уровень 3. Feature-флаг `expr`.

## 1. Назначение

Пользовательские переменные, параметрические размеры (`d1 = 2*d2 + 5`), уравнения
между размерами, таблицы параметров и конфигурации. Парсинг, размерностный анализ,
символьное дифференцирование, компиляция в плоский байткод и быстрое вычисление.

Ключевое решение: если параметры зависят друг от друга без замыкания через геометрию,
выражения вычисляются топологически ещё до геометрического решения. Только циклические
зависимости становятся уравнениями в системе.

## 2. Граф зависимостей

```mermaid
flowchart TB
    expr["ogcs-expr"] --> math["ogcs-math"] --> core["ogcs-core"]

    constraints["ogcs-constraints"] -.-> expr
```

## 3. Структура

```
ogcs-expr/src/
├── lib.rs
├── lexer.rs / parser.rs
├── ast.rs
├── functions.rs
├── units.rs
├── symbolic_diff.rs
├── simplify.rs
├── compile.rs
├── eval.rs
├── dependency.rs
└── table.rs
```

## 4. Контракты файлов

```rust
use ogcs_core::{Arena, ParamId, Result, Scalar, DetMap, LengthUnit};

// ── lexer.rs — токены с единицами измерения ───────────────────────────────
pub enum Token { Ident(String), Number(f64), Unit(LengthUnit), Plus, Minus, Star, Slash,
                 Caret, LParen, RParen, Comma, Eq }
pub fn lex(src: &str) -> Result<Vec<Token>>;

// ── parser.rs — грамматика выражений (Pratt) ──────────────────────────────
pub fn parse(src: &str) -> Result<Expr>;

// ── ast.rs ────────────────────────────────────────────────────────────────
pub enum Expr { Const(f64), Param(ParamId), Unary(UnOp, Box<Expr>),
                Binary(BinOp, Box<Expr>, Box<Expr>), Call(Func, Vec<Expr>) }
pub enum BinOp { Add, Sub, Mul, Div, Pow }
pub enum UnOp { Neg }

// ── functions.rs — встроенные функции + гладкие аппроксимации ────────────
pub enum Func { Sin, Cos, Tan, Asin, Atan2, Sqrt, Abs, Min, Max, If,
                SmoothAbs { eps: f64 }, SmoothStep { eps: f64 } }
impl Func { pub fn eval<S: Scalar>(&self, args: &[S]) -> S;
            pub fn arity(&self) -> usize; pub fn is_smooth(&self) -> bool; }

// ── units.rs — размерностный анализ ───────────────────────────────────────
pub struct Dim { pub length: i8, pub angle: i8 }
pub fn check_dimensions(e: &Expr, env: &ParamTable) -> Result<Dim>;

// ── symbolic_diff.rs ──────────────────────────────────────────────────────
pub fn diff(e: &Expr, by: ParamId) -> Expr;

// ── simplify.rs ───────────────────────────────────────────────────────────
pub fn simplify(e: Expr) -> Expr;

// ── compile.rs — плоский байткод без рекурсии ─────────────────────────────
pub enum Op { PushConst(u16), LoadParam(u32), LoadSlot(u16), StoreSlot(u16),
              Add, Sub, Mul, Div, Pow, Call(Func) }
pub struct Program { pub code: Vec<Op>, pub consts: Vec<f64>, pub slots: usize }
pub fn compile(e: &Expr, params: &ParamTable) -> Result<Program>;

// ── eval.rs — быстрый интерпретатор, обобщённый над Scalar ────────────────
pub fn eval<S: Scalar>(p: &Program, params: &[S], stack: &mut Vec<S>) -> S;

// ── dependency.rs — топосортировка и поиск циклов ─────────────────────────
pub struct DepGraph { edges: Vec<SmallVec<ParamId, 4>> }
impl DepGraph {
    pub fn build(t: &ParamTable) -> Self;
    pub fn topo_order(&self) -> Result<Vec<ParamId>>;
    pub fn cycles(&self) -> Vec<Vec<ParamId>>;
}
/// Ациклическая часть считается ДО геометрии; программы циклов
/// оборачиваются в уравнения крейтом ogcs-constraints (equation.rs).
pub fn split_acyclic(t: &ParamTable) -> (Vec<ParamId>, Vec<Program>);

// ── table.rs — параметры и конфигурации ───────────────────────────────────
pub struct Param { pub name: String, pub value: f64, pub expr: Option<Program>, pub dim: Dim }
pub struct ParamTable { pub params: Arena<Param, ParamTag> }
pub struct Configuration { pub name: String, pub overrides: DetMap<ParamId, f64> }
impl ParamTable { pub fn evaluate_all(&mut self) -> Result<()>; }
```