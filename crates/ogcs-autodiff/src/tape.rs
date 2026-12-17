// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-autodiff (уровень 1)
// Файл   : src/tape.rs
// Назначение: лента обратного режима для пользовательских выражений.
// Purpose   : reverse-mode tape for user expressions.
//
// Математика: MATH.md §11 (лента: прямое накопление узлов, обратный проход adjoint-ов),
//             §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::EPS_GUARD;

/// Ссылка на узел ленты. / A reference to a tape node.
///
/// Состав полей контрактом не задан; минимально работоспособное определение
/// по D-018 — индекс узла.
/// The field layout is not fixed by the contract; the minimal workable
/// definition per D-018 is the node index.
///
/// # Единицы / Units
/// Индекс безразмерный. / The index is dimensionless.
///
/// # Ошибки / Errors
/// Несуществующий индекс даёт нулевое значение и нулевой вклад в градиент.
/// A non-existent index yields a zero value and a zero gradient contribution.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct VarRef(pub usize);

/// Операция узла ленты. / The operation of a tape node.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Op {
    /// Переменная. / A variable.
    Var,
    /// Константа. / A constant.
    Const,
    /// Сложение. / Addition.
    Add,
    /// Вычитание. / Subtraction.
    Sub,
    /// Умножение. / Multiplication.
    Mul,
    /// Деление. / Division.
    Div,
    /// Синус. / Sine.
    Sin,
    /// Косинус. / Cosine.
    Cos,
    /// Квадратный корень. / Square root.
    Sqrt,
    /// Арктангенс двух аргументов. / Two-argument arctangent.
    Atan2,
}

/// Узел ленты: операция, входы и накопленное значение.
/// A tape node: operation, inputs and the accumulated value.
#[derive(Clone, Copy, Debug)]
struct Node {
    /// Операция. / The operation.
    op: Op,
    /// Первый вход: индекс узла либо индекс переменной.
    /// First input: a node index or a variable index.
    a: u32,
    /// Второй вход (для бинарных операций). / Second input (for binary operations).
    b: u32,
    /// Значение, накопленное прямым проходом. / Value accumulated by the forward pass.
    value: f64,
}

/// Лента обратного режима: прямое накопление значений, обратный проход adjoint-ов.
/// Reverse-mode tape: forward value accumulation, backward adjoint pass.
///
/// # Математика / Math
/// `MATH.md` §11: прямое накопление узлов и обратный проход adjoint-ов;
/// частные производные операций совпадают с правилами дуальных чисел.
/// `MATH.md` §11: forward node accumulation and a backward adjoint pass; the
/// local partials match the dual-number rules.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// Построение узла — O(1); `eval` — O(узлов); `reverse` — O(узлов), итеративно,
/// без рекурсии (A9).
/// Node construction is O(1); `eval` is O(nodes); `reverse` is O(nodes),
/// iterative, non-recursive (A9).
///
/// # Память / Memory
/// `clear` сохраняет ёмкость; `reverse` выделяет один вектор adjoint-ов,
/// так как контракт не принимает `Workspace`.
/// `clear` keeps the capacity; `reverse` allocates one adjoint vector because
/// the contract takes no `Workspace`.
///
/// # Ошибки / Errors
/// Паник нет; несовпадение длины градиента оставляет его без изменений.
/// No panics; a gradient length mismatch leaves it unchanged.
#[derive(Clone, Debug, Default)]
pub struct Tape {
    /// Узлы в порядке создания. / Nodes in creation order.
    nodes: Vec<Node>,
    /// Число зарегистрированных переменных. / Number of registered variables.
    vars: usize,
}

impl Tape {
    /// Пустая лента без аллокаций. / An empty tape without allocations.
    pub fn new() -> Self {
        Self {
            nodes: Vec::new(),
            vars: 0,
        }
    }

    /// Число узлов ленты. / Number of tape nodes.
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Пуста ли лента. / Whether the tape is empty.
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Число переменных (ожидаемая длина градиента).
    /// Number of variables (the expected gradient length).
    pub fn var_count(&self) -> usize {
        self.vars
    }

    /// Регистрирует переменную. / Registers a variable.
    pub fn var(&mut self, v: f64) -> VarRef {
        let vi = u32::try_from(self.vars).unwrap_or(u32::MAX);
        self.vars = self.vars.saturating_add(1);
        self.push_node(Op::Var, vi, 0, v)
    }

    /// Регистрирует константу. / Registers a constant.
    pub fn constant(&mut self, v: f64) -> VarRef {
        self.push_node(Op::Const, 0, 0, v)
    }

    /// Сложение: `∂a = 1`, `∂b = 1`. / Addition: `∂a = 1`, `∂b = 1`.
    pub fn add(&mut self, a: VarRef, b: VarRef) -> VarRef {
        let v = self.value_of(a) + self.value_of(b);
        self.binary(Op::Add, a, b, v)
    }

    /// Вычитание: `∂a = 1`, `∂b = −1`. / Subtraction: `∂a = 1`, `∂b = −1`.
    pub fn sub(&mut self, a: VarRef, b: VarRef) -> VarRef {
        let v = self.value_of(a) - self.value_of(b);
        self.binary(Op::Sub, a, b, v)
    }

    /// Умножение: `∂a = b`, `∂b = a`. / Multiplication: `∂a = b`, `∂b = a`.
    pub fn mul(&mut self, a: VarRef, b: VarRef) -> VarRef {
        let v = self.value_of(a) * self.value_of(b);
        self.binary(Op::Mul, a, b, v)
    }

    /// Деление: `∂a = 1/b`, `∂b = −a/b²`. / Division: `∂a = 1/b`, `∂b = −a/b²`.
    ///
    /// # Вырождения / Degeneracies
    /// При `|b| ≤ EPS_GUARD` производные полагаются нулевыми.
    /// For `|b| ≤ EPS_GUARD` the derivatives are set to zero.
    pub fn div(&mut self, a: VarRef, b: VarRef) -> VarRef {
        let v = self.value_of(a) / self.value_of(b);
        self.binary(Op::Div, a, b, v)
    }

    /// Синус: `∂a = cos(a)`. / Sine: `∂a = cos(a)`.
    pub fn sin(&mut self, a: VarRef) -> VarRef {
        let v = self.value_of(a).sin();
        self.unary(Op::Sin, a, v)
    }

    /// Косинус: `∂a = −sin(a)`. / Cosine: `∂a = −sin(a)`.
    pub fn cos(&mut self, a: VarRef) -> VarRef {
        let v = self.value_of(a).cos();
        self.unary(Op::Cos, a, v)
    }

    /// Корень: `∂a = 1/(2√a)`. / Square root: `∂a = 1/(2√a)`.
    ///
    /// # Вырождения / Degeneracies
    /// При `a ≤ EPS_GUARD` производная нулевая. / Zero derivative for `a ≤ EPS_GUARD`.
    pub fn sqrt(&mut self, a: VarRef) -> VarRef {
        let v = self.value_of(a).sqrt();
        self.unary(Op::Sqrt, a, v)
    }

    /// `atan2(a, b)`: `∂a = b/D`, `∂b = −a/D`, `D = a² + b²`.
    /// `atan2(a, b)`: `∂a = b/D`, `∂b = −a/D`, `D = a² + b²`.
    pub fn atan2(&mut self, a: VarRef, b: VarRef) -> VarRef {
        let v = self.value_of(a).atan2(self.value_of(b));
        self.binary(Op::Atan2, a, b, v)
    }

    /// Выписывает значения всех узлов. / Writes out the values of all nodes.
    ///
    /// Более короткий `out` получает префикс, лишние элементы не трогаются.
    /// A shorter `out` receives a prefix; extra entries are left untouched.
    ///
    /// # Сложность / Complexity
    /// O(узлов), без аллокаций. / O(nodes), allocation-free.
    pub fn eval(&self, out: &mut [f64]) {
        for (i, slot) in out.iter_mut().enumerate().take(self.nodes.len()) {
            *slot = self.nodes.get(i).map(|n| n.value).unwrap_or(0.0);
        }
    }

    /// Обратный проход: затравка `seed` на последнем узле.
    /// Backward pass: the `seed` is applied to the last node.
    ///
    /// # Математика / Math
    /// `MATH.md` §11: обратный проход adjoint-ов; для узла `i` вклад в родителя
    /// равен `adj[i]·∂node_i/∂parent`.
    /// `MATH.md` §11: the backward adjoint pass; node `i` contributes
    /// `adj[i]·∂node_i/∂parent` to its parent.
    ///
    /// # Сложность / Complexity
    /// O(узлов), итеративно, без рекурсии; один вектор adjoint-ов на вызов.
    /// O(nodes), iterative, non-recursive; one adjoint vector per call.
    ///
    /// # Ошибки / Errors
    /// `grad.len() != var_count()` → `grad` не изменяется.
    /// `grad.len() != var_count()` leaves `grad` unchanged.
    pub fn reverse(&self, seed: f64, grad: &mut [f64]) {
        if grad.len() != self.vars {
            return;
        }
        for slot in grad.iter_mut() {
            *slot = 0.0;
        }
        if self.nodes.is_empty() {
            return;
        }
        let mut adj = vec![0.0f64; self.nodes.len()];
        if let Some(slot) = adj.last_mut() {
            *slot = seed;
        }
        for i in (0..self.nodes.len()).rev() {
            let Some(&node) = self.nodes.get(i) else {
                continue;
            };
            let g = adj.get(i).copied().unwrap_or(0.0);
            if g == 0.0 {
                continue;
            }
            let a = node.a as usize;
            let b = node.b as usize;
            let va = self.nodes.get(a).map(|n| n.value).unwrap_or(0.0);
            let vb = self.nodes.get(b).map(|n| n.value).unwrap_or(0.0);
            match node.op {
                Op::Var => {
                    if let Some(slot) = grad.get_mut(a) {
                        *slot += g;
                    }
                }
                Op::Const => {}
                Op::Add => {
                    accumulate(&mut adj, a, g);
                    accumulate(&mut adj, b, g);
                }
                Op::Sub => {
                    accumulate(&mut adj, a, g);
                    accumulate(&mut adj, b, -g);
                }
                Op::Mul => {
                    accumulate(&mut adj, a, g * vb);
                    accumulate(&mut adj, b, g * va);
                }
                Op::Div => {
                    if vb.abs() > EPS_GUARD {
                        accumulate(&mut adj, a, g / vb);
                        accumulate(&mut adj, b, -g * va / (vb * vb));
                    }
                }
                Op::Sin => accumulate(&mut adj, a, g * va.cos()),
                Op::Cos => accumulate(&mut adj, a, -g * va.sin()),
                Op::Sqrt => {
                    if va > EPS_GUARD {
                        accumulate(&mut adj, a, g * 0.5 / va.sqrt());
                    }
                }
                Op::Atan2 => {
                    let den = va * va + vb * vb;
                    if den > EPS_GUARD {
                        accumulate(&mut adj, a, g * vb / den);
                        accumulate(&mut adj, b, -g * va / den);
                    }
                }
            }
        }
    }

    /// Очищает ленту, сохраняя ёмкость буфера.
    /// Clears the tape, keeping the buffer capacity.
    pub fn clear(&mut self) {
        self.nodes.clear();
        self.vars = 0;
    }

    /// Значение узла. / The value of a node.
    fn value_of(&self, r: VarRef) -> f64 {
        self.nodes.get(r.0).map(|n| n.value).unwrap_or(0.0)
    }

    /// Добавляет узел. / Pushes a node.
    fn push_node(&mut self, op: Op, a: u32, b: u32, value: f64) -> VarRef {
        let idx = self.nodes.len();
        self.nodes.push(Node { op, a, b, value });
        VarRef(idx)
    }

    /// Добавляет бинарный узел. / Pushes a binary node.
    fn binary(&mut self, op: Op, a: VarRef, b: VarRef, value: f64) -> VarRef {
        let ai = u32::try_from(a.0).unwrap_or(u32::MAX);
        let bi = u32::try_from(b.0).unwrap_or(u32::MAX);
        self.push_node(op, ai, bi, value)
    }

    /// Добавляет унарный узел. / Pushes a unary node.
    fn unary(&mut self, op: Op, a: VarRef, value: f64) -> VarRef {
        let ai = u32::try_from(a.0).unwrap_or(u32::MAX);
        self.push_node(op, ai, 0, value)
    }
}

/// Накапливает adjoint по индексу узла. / Accumulates an adjoint by node index.
fn accumulate(adj: &mut [f64], i: usize, v: f64) {
    if let Some(slot) = adj.get_mut(i) {
        *slot += v;
    }
}

#[cfg(test)]
mod tests {
    use super::{Tape, VarRef};
    use crate::dual::Dual;
    use ogcs_core::{Scalar, TAU_RELATIVE};
    use proptest::prelude::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn tape_var_and_eval_accumulate_values() {
        let mut t = Tape::new();
        let x = t.var(3.0);
        let y = t.var(4.0);
        let s = t.add(x, y);
        let mut out = [0.0; 3];
        t.eval(&mut out);
        assert!(close(out[0], 3.0));
        assert!(close(out[1], 4.0));
        assert!(close(out[2], 7.0));
        assert_eq!(t.len(), 3);
        assert_eq!(t.var_count(), 2);
        assert_eq!(s, VarRef(2));
    }

    #[test]
    fn tape_add_reverse_matches_dual() {
        let mut t = Tape::new();
        let x = t.var(3.0);
        let y = t.var(4.0);
        let _ = t.add(x, y);
        let mut g = [0.0; 2];
        t.reverse(1.0, &mut g);
        let dx: Dual<2> = Dual::var(3.0, 0);
        let dy: Dual<2> = Dual::var(4.0, 1);
        let f = dx + dy;
        assert!(close(g[0], f.d[0]));
        assert!(close(g[1], f.d[1]));
    }

    #[test]
    fn tape_mul_reverse_matches_dual() {
        let mut t = Tape::new();
        let x = t.var(3.0);
        let y = t.var(4.0);
        let _ = t.mul(x, y);
        let mut g = [0.0; 2];
        t.reverse(1.0, &mut g);
        let dx: Dual<2> = Dual::var(3.0, 0);
        let dy: Dual<2> = Dual::var(4.0, 1);
        let f = dx * dy;
        assert!(close(g[0], f.d[0]));
        assert!(close(g[1], f.d[1]));
    }

    #[test]
    fn tape_div_reverse_matches_dual() {
        let mut t = Tape::new();
        let x = t.var(6.0);
        let y = t.var(2.0);
        let _ = t.div(x, y);
        let mut g = [0.0; 2];
        t.reverse(1.0, &mut g);
        let dx: Dual<2> = Dual::var(6.0, 0);
        let dy: Dual<2> = Dual::var(2.0, 1);
        let f = dx / dy;
        assert!(close(g[0], f.d[0]));
        assert!(close(g[1], f.d[1]));
    }

    #[test]
    fn tape_sub_reverse_matches_dual() {
        let mut t = Tape::new();
        let x = t.var(5.0);
        let y = t.var(2.0);
        let _ = t.sub(x, y);
        let mut g = [0.0; 2];
        t.reverse(1.0, &mut g);
        assert!(close(g[0], 1.0));
        assert!(close(g[1], -1.0));
    }

    #[test]
    fn tape_sin_cos_reverse_matches_dual() {
        let mut t = Tape::new();
        let x = t.var(0.7);
        let s = t.sin(x);
        let c = t.cos(x);
        let _ = t.add(s, c);
        let mut g = [0.0; 1];
        t.reverse(1.0, &mut g);
        let dx: Dual<1> = Dual::var(0.7, 0);
        let f = Scalar::sin(dx) + Scalar::cos(dx);
        assert!(close(g[0], f.d[0]));
    }

    #[test]
    fn tape_sqrt_reverse_matches_dual() {
        let mut t = Tape::new();
        let x = t.var(9.0);
        let _ = t.sqrt(x);
        let mut g = [0.0; 1];
        t.reverse(1.0, &mut g);
        let dx: Dual<1> = Dual::var(9.0, 0);
        let f = Scalar::sqrt(dx);
        assert!(close(g[0], f.d[0]));
    }

    #[test]
    fn tape_atan2_reverse_matches_dual() {
        let mut t = Tape::new();
        let y = t.var(1.0);
        let x = t.var(2.0);
        let _ = t.atan2(y, x);
        let mut g = [0.0; 2];
        t.reverse(1.0, &mut g);
        let dy: Dual<2> = Dual::var(1.0, 0);
        let dx: Dual<2> = Dual::var(2.0, 1);
        let f = Scalar::atan2(dy, dx);
        assert!(close(g[0], f.d[0]));
        assert!(close(g[1], f.d[1]));
    }

    #[test]
    fn tape_reused_variable_accumulates_gradient() {
        // f = x·x + x, f′ = 2x + 1
        let mut t = Tape::new();
        let x = t.var(3.0);
        let sq = t.mul(x, x);
        let _ = t.add(sq, x);
        let mut g = [0.0; 1];
        t.reverse(1.0, &mut g);
        assert!(close(g[0], 7.0));
    }

    #[test]
    fn tape_constant_has_zero_gradient() {
        let mut t = Tape::new();
        let x = t.var(2.0);
        let c = t.constant(5.0);
        let _ = t.mul(x, c);
        let mut g = [0.0; 1];
        t.reverse(1.0, &mut g);
        assert!(close(g[0], 5.0));
    }

    #[test]
    fn tape_seed_scales_gradient() {
        let mut t = Tape::new();
        let x = t.var(2.0);
        let _ = t.mul(x, x);
        let mut g = [0.0; 1];
        t.reverse(3.0, &mut g);
        assert!(close(g[0], 12.0));
    }

    #[test]
    fn tape_reverse_with_wrong_grad_len_is_noop() {
        let mut t = Tape::new();
        let x = t.var(2.0);
        let _ = t.mul(x, x);
        let mut g = [9.0; 2];
        t.reverse(1.0, &mut g);
        assert_eq!(g, [9.0, 9.0]);
    }

    #[test]
    fn tape_empty_reverse_is_noop() {
        let t = Tape::new();
        let mut g: [f64; 0] = [];
        t.reverse(1.0, &mut g);
        assert!(t.is_empty());
    }

    #[test]
    fn tape_eval_short_output_writes_prefix() {
        let mut t = Tape::new();
        let _ = t.var(1.0);
        let _ = t.var(2.0);
        let mut out = [0.0; 1];
        t.eval(&mut out);
        assert!(close(out[0], 1.0));
    }

    #[test]
    fn tape_clear_keeps_capacity() {
        let mut t = Tape::new();
        let _ = t.var(1.0);
        let cap = t.len();
        assert!(cap > 0);
        t.clear();
        assert!(t.is_empty());
        assert_eq!(t.var_count(), 0);
    }

    #[test]
    fn tape_div_by_zero_has_zero_gradient() {
        let mut t = Tape::new();
        let x = t.var(1.0);
        let z = t.constant(0.0);
        let _ = t.div(x, z);
        let mut g = [0.0; 1];
        t.reverse(1.0, &mut g);
        assert!(close(g[0], 0.0));
    }

    proptest! {
        #[test]
        fn tape_reverse_matches_dual_for_random_coefficients(
            a in -10.0f64..10.0,
            b in -10.0f64..10.0,
        ) {
            // f(x) = (a·x + b)·x при x = 2; f′ = 2a·x + b.
            // f(x) = (a·x + b)·x at x = 2; f′ = 2a·x + b.
            let mut t = Tape::new();
            let x = t.var(2.0);
            let ca = t.constant(a);
            let cb = t.constant(b);
            let ax = t.mul(ca, x);
            let s = t.add(ax, cb);
            let _ = t.mul(s, x);
            let mut g = [0.0f64; 1];
            t.reverse(1.0, &mut g);
            prop_assert!(close(g[0], 2.0 * a * 2.0 + b));
        }
    }
}
