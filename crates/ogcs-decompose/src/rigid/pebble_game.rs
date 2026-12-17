// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/rigid/pebble_game.rs
// Назначение: (2,3)-игра Ламана в 2D и (6,6)-игра Тэя–Уайтли в 3D.
// Purpose   : (2,3) Laman pebble game in 2D and (6,6) Tay–Whiteley game in 3D.
//
// Математика: MATH.md §14 (теорема Ламана, body-bar, hinge = 5 штанг), §19 (O(n²))
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `BitSet` предоставляет `new(len)`, `len()`, `set(i)`, `contains(i)`.
// Assumption: `BitSet` provides `new(len)`, `len()`, `set(i)`, `contains(i)`.

use ogcs_core::BitSet;

/// Камешков на вершину в 2D (2 DOF точки). / Pebbles per vertex in 2D (2 point DOF).
const PEBBLES_2D: u8 = 2;
/// Порог жёсткости (2,3)-игры: 3 свободных камешка. / (2,3) rigidity threshold: 3 free pebbles.
const FREE_2D: u8 = 3;
/// DOF тела в 3D. / Body DOF in 3D.
const BODY_DOF: u8 = 6;
/// Шарнир эквивалентен 5 штангам (MATH.md §14). / A hinge equals 5 bars (MATH.md §14).
const HINGE_BARS: u8 = 5;
/// Признак «нет родителя» в поиске. / "No parent" marker in the search.
const NO_PARENT: u32 = u32::MAX;

/// Результат попытки добавить ребро. / Result of an edge insertion attempt.
///
/// # Математика / Math
/// `MATH.md` §14: ребро принимается, если на концах собираются `l+1` камешков.
/// `MATH.md` §14: an edge is accepted if `l+1` pebbles can be gathered on its ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PebbleResult {
    /// Ребро независимо. / The edge is independent.
    Accepted,
    /// Ребро избыточно (нарушает счёт Ламана). / The edge is redundant (violates Laman count).
    Redundant,
    /// Некорректный ввод: петля или индекс вне диапазона.
    /// Invalid input: self-loop or index out of range.
    Rejected,
}

/// Отчёт о жёсткости системы. / Rigidity report of a system.
///
/// # Математика / Math
/// `MATH.md` §14: жёсткость ⟺ `6|B|−6` независимых связей (3D) или `2|V|−3` (2D).
/// `MATH.md` §14: rigidity ⟺ `6|B|−6` independent bars (3D) or `2|V|−3` (2D).
///
/// # Единицы / Units
/// Штучные counts и DOF, безразмерные. / Counts and DOF, dimensionless.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RigidityReport {
    /// Число вершин (тел). / Number of vertices (bodies).
    pub n_vertices: usize,
    /// Система жёсткая и связная. / The system is rigid and connected.
    pub is_rigid: bool,
    /// Избыточные рёбра в порядке предъявления. / Redundant edges in insertion order.
    pub redundant: Vec<(u32, u32)>,
    /// Свободные камешки сверх жёсткого движения. / Free pebbles beyond the rigid motion.
    pub residual_dof: usize,
}

/// Игра с камешками; хранит ориентацию рёбер и переиспользуемые буферы.
/// Pebble game; stores edge orientations and reusable scratch buffers.
///
/// # Математика / Math
/// `MATH.md` §14: инвариант `pebbles[v] + outdeg(v) = k`; поиск с переориентацией.
/// `MATH.md` §14: invariant `pebbles[v] + outdeg(v) = k`; search with reorientation.
///
/// # Сложность / Complexity
/// O(n²) в худшем случае; поиск итеративный (BFS), без рекурсии и аллокаций.
/// O(n²) worst case; the search is iterative (BFS), no recursion, no allocations.
pub struct PebbleGame {
    pebbles: Vec<u8>,
    cap: u8,
    need: u8,
    out: Vec<Vec<u32>>,
    mark: Vec<u32>,
    epoch: u32,
    parent: Vec<u32>,
    queue: Vec<u32>,
    accepted: Vec<(u32, u32)>,
    redundant: Vec<(u32, u32)>,
}

impl PebbleGame {
    /// Новая (2,3)-игра на `n` вершинах. / New (2,3) game on `n` vertices.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: каждая вершина начинает с двумя камешками.
    /// `MATH.md` §14: each vertex starts with two pebbles.
    pub fn new_2d(n: usize) -> Self {
        Self::with_params(n, PEBBLES_2D, FREE_2D.saturating_add(1))
    }

    /// Внутренний конструктор с параметрами (k, l+1).
    /// Internal constructor with (k, l+1) parameters.
    fn with_params(n: usize, cap: u8, need: u8) -> Self {
        let mut out = Vec::with_capacity(n);
        for _ in 0..n {
            out.push(Vec::with_capacity(cap as usize));
        }
        Self {
            pebbles: vec![cap; n],
            cap,
            need,
            out,
            mark: vec![0; n],
            epoch: 0,
            parent: vec![NO_PARENT; n],
            queue: Vec::with_capacity(n),
            accepted: Vec::new(),
            redundant: Vec::new(),
        }
    }

    /// Добавить ребро `a—b`. / Add edge `a—b`.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: собрать `l+1` камешков на концах, затем ориентировать ребро.
    /// `MATH.md` §14: gather `l+1` pebbles on the ends, then orient the edge.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает: некорректные индексы дают `Rejected`.
    /// Returns no errors: invalid indices yield `Rejected`.
    pub fn add_edge(&mut self, a: u32, b: u32) -> PebbleResult {
        let n = self.pebbles.len() as u32;
        if a >= n || b >= n || a == b {
            return PebbleResult::Rejected;
        }
        let limit = u32::from(self.cap).saturating_mul(2).saturating_add(1);
        let mut guard: u32 = 0;
        loop {
            let total = self.peb(a).saturating_add(self.peb(b));
            if total >= self.need || guard >= limit {
                break;
            }
            guard = guard.saturating_add(1);
            if self.bring_one(a, b) {
                continue;
            }
            if self.bring_one(b, a) {
                continue;
            }
            break;
        }
        let total = self.peb(a).saturating_add(self.peb(b));
        if total < self.need {
            self.redundant.push((a, b));
            return PebbleResult::Redundant;
        }
        let (from, to) = if self.peb(a) > 0 { (a, b) } else { (b, a) };
        if let Some(list) = self.out.get_mut(from as usize) {
            list.push(to);
        }
        if let Some(p) = self.pebbles.get_mut(from as usize) {
            *p = p.saturating_sub(1);
        }
        self.accepted.push((a, b));
        PebbleResult::Accepted
    }

    /// Жёсткость подмножества: ровно `l` свободных камешков и нет внешних рёбер.
    /// Rigidity of a subset: exactly `l` free pebbles and no outgoing edges.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: `|E(S)| = 2|S| − 3` ⟺ `free(S) = 3` при замкнутости `S`.
    /// `MATH.md` §14: `|E(S)| = 2|S| − 3` ⟺ `free(S) = 3` when `S` is closed.
    pub fn is_rigid(&self, set: &BitSet) -> bool {
        let n = self.pebbles.len();
        let lim = n.min(set.len());
        let mut count = 0usize;
        let mut free = 0usize;
        for i in 0..lim {
            if !set.contains(i) {
                continue;
            }
            count = count.saturating_add(1);
            free = free.saturating_add(self.peb(i as u32) as usize);
            if let Some(list) = self.out.get(i) {
                for &w in list {
                    let wi = w as usize;
                    if wi >= lim || !set.contains(wi) {
                        return false;
                    }
                }
            }
        }
        count >= 2 && free == usize::from(self.need.saturating_sub(1))
    }

    /// Суммарное число свободных камешков. / Total number of free pebbles.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: для жёсткой связной системы равно `l`.
    /// `MATH.md` §14: equals `l` for a rigid connected system.
    pub fn free_pebbles(&self) -> usize {
        let mut s = 0usize;
        for &p in &self.pebbles {
            s = s.saturating_add(p as usize);
        }
        s
    }

    /// Свободные камешки вершины. / Free pebbles of a vertex.
    fn peb(&self, v: u32) -> u8 {
        match self.pebbles.get(v as usize) {
            Some(&p) => p,
            None => 0,
        }
    }

    /// Новая эпоха меток (детерминированный сброс при переполнении).
    /// New marking epoch (deterministic reset on wrap).
    fn next_epoch(&mut self) {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            for m in self.mark.iter_mut() {
                *m = 0;
            }
            self.epoch = 1;
        }
    }

    /// Перенести один камешек на `target`, не трогая камешки `blocked`.
    /// Move one pebble to `target` without touching the pebbles of `blocked`.
    ///
    /// # Математика / Math
    /// `MATH.md` §14: BFS по исходящим рёбрам, разворот пути переносит камешек.
    /// `MATH.md` §14: BFS along outgoing edges, path reversal transfers a pebble.
    fn bring_one(&mut self, target: u32, blocked: u32) -> bool {
        if self.peb(target) >= self.cap {
            return false;
        }
        self.next_epoch();
        self.queue.clear();
        self.queue.push(target);
        if let Some(m) = self.mark.get_mut(target as usize) {
            *m = self.epoch;
        }
        if let Some(p) = self.parent.get_mut(target as usize) {
            *p = NO_PARENT;
        }
        let mut found = NO_PARENT;
        let mut head = 0usize;
        while head < self.queue.len() {
            let v = match self.queue.get(head) {
                Some(&v) => v,
                None => break,
            };
            head = head.saturating_add(1);
            if v != target && v != blocked && self.peb(v) > 0 {
                found = v;
                break;
            }
            let deg = match self.out.get(v as usize) {
                Some(list) => list.len(),
                None => 0,
            };
            for k in 0..deg {
                let w = match self.out.get(v as usize).and_then(|l| l.get(k)) {
                    Some(&w) => w,
                    None => break,
                };
                let wi = w as usize;
                let fresh = match self.mark.get(wi) {
                    Some(&m) => m != self.epoch,
                    None => false,
                };
                if fresh {
                    if let Some(m) = self.mark.get_mut(wi) {
                        *m = self.epoch;
                    }
                    if let Some(p) = self.parent.get_mut(wi) {
                        *p = v;
                    }
                    self.queue.push(w);
                }
            }
        }
        if found == NO_PARENT {
            return false;
        }
        let mut cur = found;
        while cur != target {
            let p = match self.parent.get(cur as usize) {
                Some(&p) => p,
                None => return false,
            };
            if p == NO_PARENT {
                return false;
            }
            if let Some(list) = self.out.get_mut(p as usize) {
                if let Some(pos) = list.iter().position(|&x| x == cur) {
                    list.remove(pos);
                }
            }
            if let Some(list) = self.out.get_mut(cur as usize) {
                list.push(p);
            }
            if let Some(x) = self.pebbles.get_mut(p as usize) {
                *x = x.saturating_add(1);
            }
            if let Some(x) = self.pebbles.get_mut(cur as usize) {
                *x = x.saturating_sub(1);
            }
            cur = p;
        }
        true
    }
}

/// Жёсткость 3D-системы тел со штангами (Tay–Whiteley, (6,6)-игра).
/// Rigidity of a 3D body-bar system (Tay–Whiteley, (6,6) game).
///
/// # Математика / Math
/// `MATH.md` §14: тело = 6 DOF, штанга кратности `k` даёт `k` связей.
/// `MATH.md` §14: body = 6 DOF, a bar of multiplicity `k` gives `k` constraints.
///
/// # Единицы / Units
/// Штучные DOF. / DOF counts.
///
/// # Сложность / Complexity
/// O(n²), итеративно. / O(n²), iterative.
pub fn body_bar_3d(n_bodies: usize, bars: &[(u32, u32, u8)]) -> RigidityReport {
    let mut g = PebbleGame::with_params(n_bodies, BODY_DOF, BODY_DOF.saturating_add(1));
    for &(a, b, k) in bars {
        for _ in 0..k {
            match g.add_edge(a, b) {
                PebbleResult::Rejected => break,
                _ => {}
            }
        }
    }
    report(n_bodies, &g)
}

/// Жёсткость 3D-системы тел с шарнирами (шарнир = 5 штанг).
/// Rigidity of a 3D body-hinge system (hinge = 5 bars).
///
/// # Математика / Math
/// `MATH.md` §14: шарнир снимает 5 DOF → эквивалент 5 штанг.
/// `MATH.md` §14: a hinge removes 5 DOF → equivalent to 5 bars.
pub fn body_hinge_3d(n_bodies: usize, hinges: &[(u32, u32)]) -> RigidityReport {
    let mut g = PebbleGame::with_params(n_bodies, BODY_DOF, BODY_DOF.saturating_add(1));
    for &(a, b) in hinges {
        for _ in 0..HINGE_BARS {
            match g.add_edge(a, b) {
                PebbleResult::Rejected => break,
                _ => {}
            }
        }
    }
    report(n_bodies, &g)
}

/// Сводка по состоянию игры. / Summary of the game state.
fn report(n: usize, g: &PebbleGame) -> RigidityReport {
    let free = g.free_pebbles();
    let connected = all_connected(n, &g.accepted);
    let is_rigid = n <= 1 || (connected && free == usize::from(BODY_DOF));
    RigidityReport {
        n_vertices: n,
        is_rigid,
        redundant: g.redundant.clone(),
        residual_dof: free.saturating_sub(usize::from(BODY_DOF)),
    }
}

/// Связность по принятым рёбрам (union-find, итеративно).
/// Connectivity over accepted edges (union-find, iterative).
fn all_connected(n: usize, edges: &[(u32, u32)]) -> bool {
    if n <= 1 {
        return true;
    }
    let mut parent: Vec<u32> = (0..n as u32).collect();
    for &(a, b) in edges {
        let ra = crate::structural::uf_find(&mut parent, a);
        let rb = crate::structural::uf_find(&mut parent, b);
        if ra != rb {
            if let Some(slot) = parent.get_mut(rb as usize) {
                *slot = ra;
            }
        }
    }
    let root = crate::structural::uf_find(&mut parent, 0);
    for v in 1..n as u32 {
        if crate::structural::uf_find(&mut parent, v) != root {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn full_set(n: usize) -> BitSet {
        let mut s = BitSet::with_len(n);
        for i in 0..n {
            s.insert(i);
        }
        s
    }

    #[test]
    fn triangle_is_rigid_and_extra_edge_is_redundant() {
        let mut g = PebbleGame::new_2d(3);
        assert_eq!(g.add_edge(0, 1), PebbleResult::Accepted);
        assert_eq!(g.add_edge(1, 2), PebbleResult::Accepted);
        assert_eq!(g.add_edge(0, 2), PebbleResult::Accepted);
        assert_eq!(g.free_pebbles(), 3);
        assert!(g.is_rigid(&full_set(3)));
        assert_eq!(g.add_edge(0, 1), PebbleResult::Redundant);
    }

    #[test]
    fn laman_count_holds_for_four_vertices() {
        let mut g = PebbleGame::new_2d(4);
        let edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)];
        for &(a, b) in &edges {
            assert_eq!(g.add_edge(a, b), PebbleResult::Accepted);
        }
        assert_eq!(g.free_pebbles(), 3);
        assert_eq!(g.add_edge(1, 3), PebbleResult::Redundant);
    }

    #[test]
    fn self_loop_and_out_of_range_are_rejected() {
        let mut g = PebbleGame::new_2d(2);
        assert_eq!(g.add_edge(0, 0), PebbleResult::Rejected);
        assert_eq!(g.add_edge(0, 7), PebbleResult::Rejected);
    }

    #[test]
    fn two_bodies_need_six_bars() {
        let r = body_bar_3d(2, &[(0, 1, 6)]);
        assert!(r.is_rigid);
        assert_eq!(r.residual_dof, 0);
        let r2 = body_bar_3d(2, &[(0, 1, 7)]);
        assert_eq!(r2.redundant.len(), 1);
    }

    #[test]
    fn hinge_leaves_one_rotation() {
        let r = body_hinge_3d(2, &[(0, 1)]);
        assert!(!r.is_rigid);
        assert_eq!(r.residual_dof, 1);
    }
}
