// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-graph (уровень 4)
// Файл   : src/matching/max_flow.rs
// Назначение: максимальный поток (Диниц) для взвешенных DOF-распределений.
// Purpose   : maximum flow (Dinic) for weighted DOF distributions.
//
// Математика: MATH.md §13 (взвешенные DOF-распределения: max-flow, Диниц)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

/// Сеть потока: списки рёбер с остаточными ёмкостями.
/// Непрозрачный тип: минимальное работоспособное определение.
/// A flow network: edge lists with residual capacities. An opaque type with a
/// minimal workable definition.
///
/// # Инварианты / Invariants
/// Рёбра хранятся парами `(прямое, обратное)`; обратное имеет индекс `e ^ 1`.
/// Edges are stored in `(forward, reverse)` pairs; the reverse edge is `e ^ 1`.
///
/// # Единицы / Units
/// Ёмкости и поток — целые (`i64`). / Capacities and the flow are integers (`i64`).
///
/// # Ошибки / Errors
/// Паник нет: индексы вне диапазона и отрицательные ёмкости игнорируются.
/// No panics: out-of-range indices and negative capacities are ignored.
#[derive(Clone, Debug, Default)]
pub struct FlowNetwork {
    /// Число вершин. / Number of vertices.
    n: usize,
    /// Индексы рёбер по вершинам. / Edge indices by vertex.
    head: Vec<Vec<usize>>,
    /// Куда ведёт каждое ребро. / The destination of each edge.
    to: Vec<u32>,
    /// Остаточные ёмкости. / Residual capacities.
    cap: Vec<i64>,
}

impl FlowNetwork {
    /// Создаёт сеть из `n` вершин без рёбер.
    /// Creates a network of `n` vertices and no edges.
    pub fn new(n: usize) -> Self {
        Self {
            n,
            head: vec![Vec::new(); n],
            to: Vec::new(),
            cap: Vec::new(),
        }
    }

    /// Добавляет направленное ребро с ёмкостью `cap`.
    /// Отрицательная ёмкость приводится к нулю, индексы вне диапазона
    /// игнорируются.
    /// Adds a directed edge with capacity `cap`. A negative capacity is clamped
    /// to zero; out-of-range indices are ignored.
    pub fn add_edge(&mut self, u: u32, v: u32, cap: i64) {
        let uu = u as usize;
        let vu = v as usize;
        if uu >= self.n || vu >= self.n {
            return;
        }
        let c = if cap > 0 { cap } else { 0 };
        let idx = self.to.len();
        if let Some(list) = self.head.get_mut(uu) {
            list.push(idx);
        }
        self.to.push(v);
        self.cap.push(c);
        if let Some(list) = self.head.get_mut(vu) {
            list.push(idx.saturating_add(1));
        }
        self.to.push(u);
        self.cap.push(0);
    }
}

/// Уровни достижимости в остаточной сети (обход в ширину).
/// Reachability levels in the residual network (a breadth-first scan).
fn build_levels(
    net: &FlowNetwork,
    level: &mut [i32],
    queue: &mut Vec<u32>,
    s: u32,
    t: u32,
) -> bool {
    for slot in level.iter_mut() {
        *slot = -1;
    }
    queue.clear();
    let su = s as usize;
    if let Some(slot) = level.get_mut(su) {
        *slot = 0;
    }
    queue.push(s);
    let mut head = 0usize;
    let mut reached = false;
    while head < queue.len() {
        let u = queue.get(head).copied().unwrap_or(0) as usize;
        head = head.saturating_add(1);
        let lu = level.get(u).copied().unwrap_or(-1);
        for &e in net.head.get(u).map(Vec::as_slice).unwrap_or(&[]) {
            let c = net.cap.get(e).copied().unwrap_or(0);
            if c <= 0 {
                continue;
            }
            let v = net.to.get(e).copied().unwrap_or(0) as usize;
            if level.get(v).copied().unwrap_or(0) >= 0 {
                if v == t as usize {
                    reached = true;
                }
                continue;
            }
            if let Some(slot) = level.get_mut(v) {
                *slot = lu.saturating_add(1);
            }
            if v == t as usize {
                reached = true;
            }
            queue.push(v as u32);
        }
    }
    reached
}

/// Блокирующий поток в графе уровней — итеративно, с явным стеком пути.
/// A blocking flow in the level graph — iterative, with an explicit path stack.
fn blocking_flow(
    net: &mut FlowNetwork,
    level: &mut [i32],
    ptr: &mut [usize],
    s: u32,
    t: u32,
) -> i64 {
    let mut total = 0i64;
    let mut path_nodes: Vec<u32> = Vec::new();
    let mut path_edges: Vec<usize> = Vec::new();
    path_nodes.push(s);
    loop {
        let Some(&u) = path_nodes.last() else { break };
        let uu = u as usize;
        if u == t {
            // Узкое место пути и проталкивание. / The path bottleneck and the push.
            let mut bn = i64::MAX;
            let mut sat = 0usize;
            for (i, &e) in path_edges.iter().enumerate() {
                let c = net.cap.get(e).copied().unwrap_or(0);
                if c < bn {
                    bn = c;
                    sat = i;
                }
            }
            if bn <= 0 {
                break;
            }
            for &e in path_edges.iter() {
                if let Some(slot) = net.cap.get_mut(e) {
                    *slot = slot.saturating_sub(bn);
                }
                if let Some(slot) = net.cap.get_mut(e ^ 1) {
                    *slot = slot.saturating_add(bn);
                }
            }
            total = total.saturating_add(bn);
            path_nodes.truncate(sat.saturating_add(1));
            path_edges.truncate(sat);
            continue;
        }
        let deg = net.head.get(uu).map(Vec::len).unwrap_or(0);
        let mut pu = ptr.get(uu).copied().unwrap_or(0);
        let mut found: Option<(u32, usize)> = None;
        while pu < deg {
            let e = net
                .head
                .get(uu)
                .and_then(|h| h.get(pu))
                .copied()
                .unwrap_or(usize::MAX);
            if e == usize::MAX {
                break;
            }
            let v = net.to.get(e).copied().unwrap_or(u32::MAX);
            let c = net.cap.get(e).copied().unwrap_or(0);
            let lv = level.get(v as usize).copied().unwrap_or(-1);
            let lu = level.get(uu).copied().unwrap_or(-1);
            if c > 0 && lv == lu.saturating_add(1) {
                found = Some((v, e));
                break;
            }
            pu = pu.saturating_add(1);
        }
        if let Some(slot) = ptr.get_mut(uu) {
            *slot = pu;
        }
        if let Some((v, e)) = found {
            path_nodes.push(v);
            path_edges.push(e);
        } else {
            // Тупик: исключаем вершину из графа уровней.
            // A dead end: exclude the vertex from the level graph.
            if let Some(slot) = level.get_mut(uu) {
                *slot = -1;
            }
            let failed = path_edges.pop();
            path_nodes.pop();
            if path_nodes.is_empty() {
                break;
            }
            if let Some(pe) = failed {
                let p = net.to.get(pe ^ 1).copied().unwrap_or(u32::MAX) as usize;
                if let Some(slot) = ptr.get_mut(p) {
                    *slot = slot.saturating_add(1);
                }
            }
        }
    }
    total
}

/// Максимальный поток из `s` в `t` алгоритмом Диница.
/// The maximum flow from `s` to `t` by Dinic's algorithm.
///
/// # Математика / Math
/// `MATH.md` §13: взвешенные DOF-распределения решаются максимальным потоком
/// (Диниц).
/// `MATH.md` §13: weighted DOF distributions are solved by a maximum flow
/// (Dinic).
///
/// # Сложность / Complexity
/// O(V²E) в общем случае; итеративно, без рекурсии.
/// O(V²E) in general; iterative, non-recursive.
///
/// # Единицы / Units
/// Поток — целое `i64`. / The flow is an `i64`.
///
/// # Ошибки / Errors
/// Паник нет; индексы вне диапазона или `s == t` дают нулевой поток.
/// No panics; out-of-range indices or `s == t` yield zero flow.
pub fn dinic(net: &mut FlowNetwork, s: u32, t: u32) -> i64 {
    let n = net.n;
    let su = s as usize;
    let tu = t as usize;
    if su >= n || tu >= n || s == t {
        return 0;
    }
    let mut total = 0i64;
    let mut level = vec![0i32; n];
    let mut ptr = vec![0usize; n];
    let mut queue: Vec<u32> = Vec::with_capacity(n);
    loop {
        if !build_levels(net, &mut level, &mut queue, s, t) {
            break;
        }
        for slot in ptr.iter_mut() {
            *slot = 0;
        }
        let pushed = blocking_flow(net, &mut level, &mut ptr, s, t);
        if pushed == 0 {
            break;
        }
        total = total.saturating_add(pushed);
    }
    total
}

#[cfg(test)]
mod tests {
    use super::{dinic, FlowNetwork};

    #[test]
    fn dinic_computes_classic_max_flow() {
        // Классическая сеть: максимум 5.
        // A classic network: the maximum is 5.
        let mut net = FlowNetwork::new(4);
        net.add_edge(0, 1, 3);
        net.add_edge(0, 2, 2);
        net.add_edge(1, 2, 1);
        net.add_edge(1, 3, 2);
        net.add_edge(2, 3, 3);
        assert_eq!(dinic(&mut net, 0, 3), 5);
    }

    #[test]
    fn dinic_of_disconnected_sink_is_zero() {
        let mut net = FlowNetwork::new(3);
        net.add_edge(0, 1, 4);
        assert_eq!(dinic(&mut net, 0, 2), 0);
    }

    #[test]
    fn dinic_same_source_and_sink_is_zero() {
        let mut net = FlowNetwork::new(2);
        net.add_edge(0, 1, 4);
        assert_eq!(dinic(&mut net, 1, 1), 0);
    }

    #[test]
    fn dinic_ignores_negative_capacity() {
        let mut net = FlowNetwork::new(2);
        net.add_edge(0, 1, -5);
        assert_eq!(dinic(&mut net, 0, 1), 0);
    }

    #[test]
    fn dinic_parallel_edges_sum() {
        let mut net = FlowNetwork::new(2);
        net.add_edge(0, 1, 2);
        net.add_edge(0, 1, 3);
        assert_eq!(dinic(&mut net, 0, 1), 5);
    }

    #[test]
    fn dinic_out_of_range_is_zero() {
        let mut net = FlowNetwork::new(2);
        net.add_edge(0, 1, 1);
        assert_eq!(dinic(&mut net, 0, 9), 0);
    }
}
