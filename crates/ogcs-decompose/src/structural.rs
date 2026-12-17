// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-decompose (уровень 4)
// Файл   : src/structural.rs
// Назначение: структурная декомпозиция: компоненты → DM → BTF (SCC) → блоки.
// Purpose   : structural decomposition: components → DM → BTF (SCC) → blocks.
//
// Математика: MATH.md §13 (паросочетание, DM, BTF, SCC), §14 (порядок), §19 (сложность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// ВНЕШНИЙ API (предоставлен крейтами; ранее значился как запрос):
// EXTERNAL API (now provided by the crates; previously listed as a request):
//   ogcs_model::Model::entity_ids()      -> итератор EntityId / iterator of EntityId
//   ogcs_model::Model::constraint_ids()  -> итератор ConstraintId / iterator of ConstraintId
//   ogcs_model::Model::constraint(id)    -> Option<&dyn Constraint>
//   ogcs_model::Model::vars_of(e)        -> &[VarId]
//   ogcs_model::Model::workplane_of(e)   -> Option<EntityId>
//   ogcs_model::Assembly::body_ids()     -> итератор BodyId / iterator of BodyId
//   ogcs_model::Assembly::mates()        -> итератор (BodyId, BodyId, ConstraintId)
//   ogcs_model::ChangeSet::is_empty()    -> bool
//   ogcs_core::BitSet::{new, with_len, len, insert, contains}
//   ogcs_core::Ids::{new, push, iter, len, is_empty}
//   ogcs_math::Transform2::identity(); Transform3: Clone
//   ogcs_constraints::AnalyticPattern: Copy + Clone
//   ogcs_geometry::ParamLayout::index_of(v) -> usize
//   ID-типы: Copy + Eq + Ord (ключи DetMap). / ID types: Copy + Eq + Ord (DetMap keys).
//
// Отклонение: `ogcs_graph::ConstraintGraph` — числовой граф без идентификаторов
// (ARCHITECTURE.md §3.9), поэтому `owen_decompose` и `frontier_vertex` строят
// инцидентность по `Model` через `model_graph_incidence`, а не по числовому графу.
// Deviation: `ogcs_graph::ConstraintGraph` is a numeric graph without identifiers
// (ARCHITECTURE.md §3.9), so `owen_decompose` and `frontier_vertex` derive the
// incidence from `Model` via `model_graph_incidence` instead.
// Паросочетание, DM и SCC реализованы здесь приватно и итеративно: сигнатуры
// этих функций в присланных контрактах `ogcs-graph` отсутствуют, изобретать
// их в чужом крейте запрещено (AGENTS.md §3).
// Matching, DM and SCC are implemented privately and iteratively here: signatures
// of these functions are absent from the provided `ogcs-graph` contracts, and
// inventing them in a foreign crate is forbidden (AGENTS.md §3).

use core::mem::discriminant;

use ogcs_constraints::AnalyticPattern;
use ogcs_core::{ConstraintId, DetMap, EntityId, Error, Result, VarId};
use ogcs_geometry::ParamLayout;
use ogcs_model::Model;

use crate::subsystem::{at, ref_at, ref_mut_at, Subsystem, SubsystemKind};

/// Результат декомпозиции: блоки, порядок, пере- и недоопределённые части.
/// Decomposition result: blocks, order, over- and under-determined parts.
///
/// # Математика / Math
/// `MATH.md` §13: DM выделяет пере-/хорошо-/недоопределённые части, BTF задаёт порядок.
/// `MATH.md` §13: DM separates over/well/under-determined parts, BTF gives the order.
///
/// # Единицы / Units
/// Идентификаторы безразмерны. / Identifiers are dimensionless.
///
/// # Ошибки / Errors
/// Формируется функцией `structural_decompose`, ошибок сама не порождает.
/// Produced by `structural_decompose`; raises no errors itself.
#[derive(Clone)]
pub struct Decomposition {
    /// Блоки в порядке создания. / Blocks in creation order.
    pub subsystems: Vec<Subsystem>,
    /// Топологический порядок: индексы/номера блоков.
    /// Topological order: block numbers.
    pub order: Vec<u32>,
    /// Ограничения переопределённой части. / Constraints of the over-determined part.
    pub over: Vec<ConstraintId>,
    /// Свободные (непарные) переменные. / Free (unmatched) variables.
    pub under: Vec<VarId>,
}

/// Инцидентность модели: сущности, ограничения, невязки, подсказки.
/// Model incidence: entities, constraints, residuals, hints.
pub(crate) struct Incidence {
    pub entities: Vec<EntityId>,
    pub ent_index: DetMap<EntityId, u32>,
    pub ent_vars: Vec<Vec<VarId>>,
    pub constraints: Vec<ConstraintId>,
    pub con_entities: Vec<Vec<u32>>,
    /// Переменные, от которых фактически зависит каждое ограничение.
    /// Variables each constraint actually depends on.
    pub con_vars: Vec<Vec<VarId>>,
    pub residual: Vec<usize>,
    pub dof: Vec<usize>,
    pub driven: Vec<bool>,
    pub hint: Vec<Option<AnalyticPattern>>,
    pub kind: Vec<u32>,
}

/// Инцидентность графа без геометрии (для Оуэна и Frontier).
/// Geometry-free graph incidence (for Owen and Frontier).
pub(crate) struct GraphIncidence {
    pub entities: Vec<EntityId>,
    pub constraints: Vec<ConstraintId>,
    pub con_entities: Vec<Vec<u32>>,
    pub hints: Vec<Option<AnalyticPattern>>,
}

/// Структурная декомпозиция модели: компоненты → DM → BTF.
/// Structural decomposition of the model: components → DM → BTF.
///
/// # Математика / Math
/// `MATH.md` §13: максимальное паросочетание, DM-разложение, SCC/BTF.
/// `MATH.md` §13: maximum matching, DM decomposition, SCC/BTF.
/// `MATH.md` §14: порядок «компоненты связности → DM → BTF».
///
/// # Единицы / Units
/// Безразмерные идентификаторы. / Dimensionless identifiers.
///
/// # Ошибки / Errors
/// `InvalidModel` — висячая ссылка или индекс вне диапазона.
/// `InvalidModel` — dangling reference or index out of range.
///
/// # Сложность / Complexity
/// O(E√V) на паросочетание, O(V+E) на SCC; итеративно, без рекурсии.
/// O(E√V) for matching, O(V+E) for SCC; iterative, no recursion.
/// Бюджет и отмена задаются вызывающим (`ogcs-solver`): контракт не принимает `Budget`.
/// Budget and cancellation belong to the caller (`ogcs-solver`): the contract takes no `Budget`.
pub fn structural_decompose(m: &Model, l: &ParamLayout) -> Result<Decomposition> {
    let (inc, comps) = model_components(m, l)?;
    let mut out = empty_decomposition();
    for ents in &comps {
        let part = decompose_component(&inc, l, ents)?;
        merge_into(&mut out, &part);
    }
    Ok(out)
}

/// Пустой результат декомпозиции. / Empty decomposition result.
pub(crate) fn empty_decomposition() -> Decomposition {
    Decomposition {
        subsystems: Vec::new(),
        order: Vec::new(),
        over: Vec::new(),
        under: Vec::new(),
    }
}

/// Слияние компонентной декомпозиции с перенумерацией блоков.
/// Merging a per-component decomposition with block renumbering.
///
/// # Математика / Math
/// `MATH.md` §13: компоненты независимы, конкатенация порядков топологична.
/// `MATH.md` §13: components are independent, concatenation of orders is topological.
pub(crate) fn merge_into(dst: &mut Decomposition, src: &Decomposition) {
    let base = dst.subsystems.len() as u32;
    for s in &src.subsystems {
        let mut c = s.clone();
        c.id = base.saturating_add(s.id);
        dst.subsystems.push(c);
    }
    for &o in &src.order {
        dst.order.push(base.saturating_add(o));
    }
    dst.over.extend_from_slice(&src.over);
    dst.under.extend_from_slice(&src.under);
}

/// Инцидентность модели. / Model incidence.
///
/// # Ошибки / Errors
/// `InvalidModel` — ограничение ссылается на неизвестную сущность.
/// `InvalidModel` — a constraint references an unknown entity.
pub(crate) fn incidence(m: &Model, l: &ParamLayout) -> Result<Incidence> {
    let entities: Vec<EntityId> = m.entity_ids().collect();
    let mut ent_index: DetMap<EntityId, u32> = DetMap::new();
    let mut ent_vars: Vec<Vec<VarId>> = Vec::with_capacity(entities.len());
    for (i, &e) in entities.iter().enumerate() {
        ent_index.insert(e, i as u32);
        ent_vars.push(m.vars_of(e).to_vec());
    }

    let mut constraints = Vec::new();
    let mut con_entities = Vec::new();
    let mut con_vars = Vec::new();
    let mut residual = Vec::new();
    let mut dof = Vec::new();
    let mut driven = Vec::new();
    let mut hint = Vec::new();
    let mut kind = Vec::new();
    let mut kinds = Vec::new();

    for cid in m.constraint_ids() {
        let c = match m.constraint(cid) {
            Some(c) => c,
            None => return Err(Error::InvalidModel("decompose: constraint is missing")),
        };
        let mut es: Vec<u32> = Vec::with_capacity(c.arity());
        for &e in c.entities() {
            let idx = match ent_index.get(&e) {
                Some(&i) => i,
                None => {
                    return Err(Error::InvalidModel(
                        "decompose: unknown entity in constraint",
                    ))
                }
            };
            es.push(idx);
        }
        es.sort();
        es.dedup();
        let d = discriminant(&c.kind());
        let ord = match kinds.iter().position(|x| *x == d) {
            Some(p) => p as u32,
            None => {
                kinds.push(d);
                (kinds.len() as u32).saturating_sub(1)
            }
        };
        let mut cv = c.dependency_vars(l);
        let mut deduped: Vec<VarId> = Vec::with_capacity(cv.len());
        for v in cv.drain(..) {
            if !deduped.contains(&v) {
                deduped.push(v);
            }
        }
        constraints.push(cid);
        con_entities.push(es);
        con_vars.push(deduped);
        residual.push(c.residual_count());
        dof.push(c.dof_removed());
        driven.push(c.is_driven());
        hint.push(c.analytic_hint());
        kind.push(ord);
    }

    Ok(Incidence {
        entities,
        ent_index,
        ent_vars,
        constraints,
        con_entities,
        con_vars,
        residual,
        dof,
        driven,
        hint,
        kind,
    })
}

/// Инцидентность графа по модели (для Оуэна и Frontier).
/// Graph incidence derived from the model (for Owen and Frontier).
///
/// # Ошибки / Errors
/// `InvalidModel` — ограничение ссылается на неизвестную сущность.
/// `InvalidModel` — a constraint references an unknown entity.
pub(crate) fn model_graph_incidence(m: &Model) -> Result<GraphIncidence> {
    let l = m.layout();
    let inc = incidence(m, &l)?;
    Ok(GraphIncidence {
        entities: inc.entities,
        constraints: inc.constraints,
        con_entities: inc.con_entities,
        hints: inc.hint,
    })
}

/// Компоненты связности по сущностям (union-find, итеративно).
/// Entity-level connected components (union-find, iterative).
///
/// # Математика / Math
/// `MATH.md` §13: компоненты связности; сложность O(V+E·α).
/// `MATH.md` §13: connected components; complexity O(V+E·α).
pub(crate) fn entity_components(n_ent: usize, con_entities: &[Vec<u32>]) -> Vec<Vec<u32>> {
    let mut parent: Vec<u32> = (0..n_ent as u32).collect();
    for es in con_entities {
        let first = match es.first() {
            Some(&f) => f,
            None => continue,
        };
        let root = uf_find(&mut parent, first);
        for &e in es.iter().skip(1) {
            let r2 = uf_find(&mut parent, e);
            if r2 != root {
                if let Some(slot) = parent.get_mut(r2 as usize) {
                    *slot = root;
                }
            }
        }
    }
    let mut groups: DetMap<u32, Vec<u32>> = DetMap::new();
    for v in 0..n_ent as u32 {
        let r = uf_find(&mut parent, v);
        match groups.get_mut(&r) {
            Some(list) => list.push(v),
            None => {
                groups.insert(r, vec![v]);
            }
        }
    }
    let mut out: Vec<Vec<u32>> = Vec::new();
    for (_, list) in groups.iter() {
        let mut l = list.clone();
        l.sort();
        out.push(l);
    }
    out.sort_by(|a, b| a.first().cmp(&b.first()));
    out
}

/// Итеративный поиск корня union-find со сжатием пути.
/// Iterative union-find root search with path compression.
pub(crate) fn uf_find(parent: &mut [u32], v: u32) -> u32 {
    let mut root = v;
    loop {
        match parent.get(root as usize) {
            Some(&p) if p != root => root = p,
            _ => break,
        }
    }
    let mut cur = v;
    while cur != root {
        let next = match parent.get(cur as usize) {
            Some(&p) => p,
            None => break,
        };
        if let Some(slot) = parent.get_mut(cur as usize) {
            *slot = root;
        }
        cur = next;
    }
    root
}

/// Модель → инцидентность и компоненты. / Model → incidence and components.
pub(crate) fn model_components(m: &Model, l: &ParamLayout) -> Result<(Incidence, Vec<Vec<u32>>)> {
    let inc = incidence(m, l)?;
    let comps = entity_components(inc.entities.len(), &inc.con_entities);
    Ok((inc, comps))
}

/// Декомпозиция одной компоненты: DM + BTF.
/// Decomposition of a single component: DM + BTF.
///
/// # Математика / Math
/// `MATH.md` §13: ориентация рёбер (парные col→row, непарные row→col),
/// достижимость от свободных строк/столбцов, SCC хорошо определённой части.
/// `MATH.md` §13: edge orientation (matched col→row, unmatched row→col),
/// reachability from free rows/columns, SCC of the well-determined part.
///
/// # Ошибки / Errors
/// `InvalidModel` — рассогласование индексов. / `InvalidModel` — index mismatch.
pub(crate) fn decompose_component(
    inc: &Incidence,
    _l: &ParamLayout,
    ents: &[u32],
) -> Result<Decomposition> {
    let mut out = empty_decomposition();
    if ents.is_empty() {
        return Ok(out);
    }

    let mut local: DetMap<u32, u32> = DetMap::new();
    for (i, &e) in ents.iter().enumerate() {
        local.insert(e, i as u32);
    }

    let mut cons: Vec<u32> = Vec::new();
    for (ci, ce) in inc.con_entities.iter().enumerate() {
        if let Some(&e0) = ce.first() {
            if local.contains_key(&e0) {
                cons.push(ci as u32);
            }
        }
    }

    let mut col_var: Vec<VarId> = Vec::new();
    for &e in ents {
        let vars = ref_at(&inc.ent_vars, e as usize)?;
        col_var.extend_from_slice(vars);
    }
    let mut col_of_var: DetMap<VarId, usize> = DetMap::new();
    for (i, &v) in col_var.iter().enumerate() {
        col_of_var.insert(v, i);
    }

    let mut con_cols: Vec<Vec<usize>> = Vec::with_capacity(cons.len());
    let mut row_con: Vec<usize> = Vec::new();
    for (li, &ci) in cons.iter().enumerate() {
        let mut cols: Vec<usize> = Vec::new();
        for &e in ref_at(&inc.con_entities, ci as usize)?.iter() {
            if !local.contains_key(&e) {
                return Err(Error::InvalidModel("decompose: entity outside component"));
            }
        }
        for &v in ref_at(&inc.con_vars, ci as usize)?.iter() {
            match col_of_var.get(&v) {
                Some(&c) => cols.push(c),
                None => {
                    return Err(Error::InvalidModel(
                        "decompose: constraint variable outside component",
                    ))
                }
            }
        }
        cols.sort();
        cols.dedup();
        let rc = at(&inc.residual, ci as usize)?;
        for _ in 0..rc {
            row_con.push(li);
        }
        con_cols.push(cols);
    }

    let mut adj: Vec<Vec<usize>> = Vec::with_capacity(row_con.len());
    for &li in &row_con {
        adj.push(ref_at(&con_cols, li)?.clone());
    }

    let n_rows = adj.len();
    let n_cols = col_var.len();
    let n_nodes = n_rows.saturating_add(n_cols);
    let (pair_u, pair_v) = max_matching(&adj, n_cols)?;

    let mut fwd: Vec<Vec<usize>> = vec![Vec::new(); n_nodes];
    let mut rev: Vec<Vec<usize>> = vec![Vec::new(); n_nodes];
    for r in 0..n_rows {
        for &v in ref_at(&adj, r)?.iter() {
            let matched = at(&pair_u, r)? == Some(v);
            let (a, b) = if matched {
                (n_rows.saturating_add(v), r)
            } else {
                (r, n_rows.saturating_add(v))
            };
            ref_mut_at(&mut fwd, a)?.push(b);
            ref_mut_at(&mut rev, b)?.push(a);
        }
    }

    let mut seeds_over = Vec::new();
    for r in 0..n_rows {
        if at(&pair_u, r)?.is_none() {
            seeds_over.push(r);
        }
    }
    let mut seeds_under = Vec::new();
    for c in 0..n_cols {
        if at(&pair_v, c)?.is_none() {
            seeds_under.push(n_rows.saturating_add(c));
        }
    }
    let over_mark = reach(&seeds_over, &fwd)?;
    let under_mark = reach(&seeds_under, &rev)?;
    let well: Vec<bool> = (0..n_nodes)
        .map(|i| !at(&over_mark, i).unwrap_or(false) && !at(&under_mark, i).unwrap_or(false))
        .collect();

    let sccs = scc_order(&fwd, &well)?;
    for comp in sccs {
        let mut rows: Vec<usize> = Vec::new();
        let mut own_cols: Vec<usize> = Vec::new();
        for &n in &comp {
            if n < n_rows {
                rows.push(n);
            } else {
                own_cols.push(n.saturating_sub(n_rows));
            }
        }
        if rows.is_empty() {
            continue;
        }
        rows.sort();
        own_cols.sort();
        let mut all_cols: Vec<usize> = Vec::new();
        for &r in &rows {
            all_cols.extend_from_slice(ref_at(&adj, r)?);
        }
        all_cols.sort();
        all_cols.dedup();

        let mut eqs_local: Vec<usize> = Vec::new();
        for &r in &rows {
            eqs_local.push(at(&row_con, r)?);
        }
        eqs_local.sort();
        eqs_local.dedup();

        let mut vars = Vec::with_capacity(all_cols.len());
        let mut inputs = Vec::new();
        let mut outputs = Vec::new();
        for &c in &all_cols {
            let v = at(&col_var, c)?;
            vars.push(v);
            if own_cols.binary_search(&c).is_ok() {
                outputs.push(v);
            } else {
                inputs.push(v);
            }
        }
        let eqs = global_eqs(inc, &cons, &eqs_local)?;
        let kind = block_kind(inc, &cons, &eqs_local)?;
        let id = out.subsystems.len() as u32;
        out.subsystems.push(Subsystem {
            id,
            kind,
            vars,
            eqs,
            inputs,
            outputs,
        });
        out.order.push(id);
    }

    let pieces = undirected_components(&fwd, &rev, &under_mark, &over_mark)?;
    for piece in pieces {
        let mut rows: Vec<usize> = Vec::new();
        let mut cols: Vec<usize> = Vec::new();
        for &n in &piece {
            if n < n_rows {
                rows.push(n);
            } else {
                cols.push(n.saturating_sub(n_rows));
            }
        }
        if rows.is_empty() && cols.is_empty() {
            continue;
        }
        rows.sort();
        cols.sort();
        let mut eqs_local: Vec<usize> = Vec::new();
        for &r in &rows {
            eqs_local.push(at(&row_con, r)?);
        }
        eqs_local.sort();
        eqs_local.dedup();
        let mut all_cols = cols.clone();
        for &r in &rows {
            all_cols.extend_from_slice(ref_at(&adj, r)?);
        }
        all_cols.sort();
        all_cols.dedup();
        let mut vars = Vec::new();
        let mut inputs = Vec::new();
        let mut outputs = Vec::new();
        for &c in &all_cols {
            let v = at(&col_var, c)?;
            vars.push(v);
            if at(&pair_v, c)?.is_none() {
                outputs.push(v);
            } else {
                inputs.push(v);
            }
        }
        let eqs = global_eqs(inc, &cons, &eqs_local)?;
        let id = out.subsystems.len() as u32;
        out.subsystems.push(Subsystem {
            id,
            kind: SubsystemKind::Numeric,
            vars,
            eqs,
            inputs,
            outputs,
        });
        out.order.push(id);
    }

    let mut over_cons: Vec<u32> = Vec::new();
    for r in 0..n_rows {
        if at(&over_mark, r)? {
            let li = at(&row_con, r)?;
            over_cons.push(at(&cons, li)?);
        }
    }
    for (ci, ce) in inc.con_entities.iter().enumerate() {
        if ce.is_empty() && at(&inc.residual, ci)? > 0 {
            over_cons.push(ci as u32);
        }
    }
    over_cons.sort();
    over_cons.dedup();
    for ci in over_cons {
        out.over.push(at(&inc.constraints, ci as usize)?);
    }
    for c in 0..n_cols {
        if at(&pair_v, c)?.is_none() {
            out.under.push(at(&col_var, c)?);
        }
    }
    Ok(out)
}

/// Глобальные идентификаторы ограничений блока.
/// Global constraint identifiers of a block.
fn global_eqs(inc: &Incidence, cons: &[u32], eqs_local: &[usize]) -> Result<Vec<ConstraintId>> {
    let mut eqs = Vec::with_capacity(eqs_local.len());
    for &li in eqs_local {
        let ci = at(cons, li)?;
        eqs.push(at(&inc.constraints, ci as usize)?);
    }
    Ok(eqs)
}

/// Класс блока по подсказкам и признаку driven.
/// Block class from hints and the driven flag.
///
/// # Математика / Math
/// `MATH.md` §14–§15: аналитика допустима, только если все ограничения блока
/// дают один и тот же шаблон; иначе блок численный.
/// `MATH.md` §14–§15: analytics apply only if all block constraints yield the same
/// pattern; otherwise the block is numerical.
fn block_kind(inc: &Incidence, cons: &[u32], eqs_local: &[usize]) -> Result<SubsystemKind> {
    if eqs_local.is_empty() {
        return Ok(SubsystemKind::Numeric);
    }
    let mut all_driven = true;
    let mut first: Option<AnalyticPattern> = None;
    let mut same = true;
    for &li in eqs_local {
        let ci = at(cons, li)? as usize;
        if !at(&inc.driven, ci)? {
            all_driven = false;
        }
        match ref_at(&inc.hint, ci)? {
            Some(h) => match &first {
                None => first = Some(*h),
                Some(f) => {
                    if discriminant(f) != discriminant(h) {
                        same = false;
                    }
                }
            },
            None => same = false,
        }
    }
    if all_driven {
        return Ok(SubsystemKind::Expression);
    }
    if same {
        if let Some(p) = first {
            return Ok(SubsystemKind::Analytic(p));
        }
    }
    Ok(SubsystemKind::Numeric)
}

/// Максимальное паросочетание (Хопкрофт–Карп, итеративный DFS).
/// Maximum matching (Hopcroft–Karp, iterative DFS).
///
/// # Математика / Math
/// `MATH.md` §13, §19: O(E√V); структурный DOF = n_var − |matching|.
/// `MATH.md` §13, §19: O(E√V); structural DOF = n_var − |matching|.
/// Паросочетание: `pair_u[r] = Some(c)`, `pair_v[c] = Some(r)`.
/// Matching: `pair_u[r] = Some(c)`, `pair_v[c] = Some(r)`.
type Matching = (Vec<Option<usize>>, Vec<Option<usize>>);

pub(crate) fn max_matching(adj: &[Vec<usize>], n_cols: usize) -> Result<Matching> {
    let n_rows = adj.len();
    let inf = usize::MAX;
    let mut pair_u: Vec<Option<usize>> = vec![None; n_rows];
    let mut pair_v: Vec<Option<usize>> = vec![None; n_cols];
    let mut dist: Vec<usize> = vec![inf; n_rows];
    let mut queue: Vec<usize> = Vec::with_capacity(n_rows);
    let mut s_rows: Vec<usize> = Vec::with_capacity(n_rows);
    let mut s_pos: Vec<usize> = Vec::with_capacity(n_rows);

    let limit = n_rows.saturating_add(1);
    for _ in 0..limit {
        for d in dist.iter_mut() {
            *d = inf;
        }
        queue.clear();
        for u in 0..n_rows {
            if at(&pair_u, u)?.is_none() {
                *ref_mut_at(&mut dist, u)? = 0;
                queue.push(u);
            }
        }
        let mut found = false;
        let mut head = 0usize;
        while head < queue.len() {
            let u = at(&queue, head)?;
            head = head.saturating_add(1);
            for &v in ref_at(adj, u)?.iter() {
                match at(&pair_v, v)? {
                    None => found = true,
                    Some(w) => {
                        if at(&dist, w)? == inf {
                            *ref_mut_at(&mut dist, w)? = at(&dist, u)?.saturating_add(1);
                            queue.push(w);
                        }
                    }
                }
            }
        }
        if !found {
            break;
        }
        for start in 0..n_rows {
            if at(&pair_u, start)?.is_some() {
                continue;
            }
            s_rows.clear();
            s_pos.clear();
            s_rows.push(start);
            s_pos.push(0);
            while !s_rows.is_empty() {
                let depth = s_rows.len().saturating_sub(1);
                let u = at(&s_rows, depth)?;
                let row = ref_at(adj, u)?;
                let mut advanced = false;
                let mut augmented = false;
                while at(&s_pos, depth)? < row.len() {
                    let v = at(row, at(&s_pos, depth)?)?;
                    *ref_mut_at(&mut s_pos, depth)? = at(&s_pos, depth)?.saturating_add(1);
                    match at(&pair_v, v)? {
                        None => {
                            let mut col = v;
                            while let Some(r) = s_rows.pop() {
                                s_pos.pop();
                                let prev = at(&pair_u, r)?;
                                *ref_mut_at(&mut pair_u, r)? = Some(col);
                                *ref_mut_at(&mut pair_v, col)? = Some(r);
                                match prev {
                                    Some(c) => col = c,
                                    None => break,
                                }
                            }
                            augmented = true;
                            break;
                        }
                        Some(w) => {
                            if at(&dist, w)? == at(&dist, u)?.saturating_add(1) {
                                s_rows.push(w);
                                s_pos.push(0);
                                advanced = true;
                                break;
                            }
                        }
                    }
                }
                if augmented {
                    break;
                }
                if !advanced {
                    *ref_mut_at(&mut dist, u)? = inf;
                    s_rows.pop();
                    s_pos.pop();
                }
            }
        }
    }
    Ok((pair_u, pair_v))
}

/// Достижимость из семян по ориентированному графу (итеративно).
/// Reachability from seeds in a directed graph (iterative).
fn reach(seeds: &[usize], adj: &[Vec<usize>]) -> Result<Vec<bool>> {
    let n = adj.len();
    let mut mark = vec![false; n];
    let mut stack: Vec<usize> = Vec::with_capacity(n);
    for &s in seeds {
        if s < n && !at(&mark, s)? {
            *ref_mut_at(&mut mark, s)? = true;
            stack.push(s);
        }
    }
    while let Some(v) = stack.pop() {
        for &w in ref_at(adj, v)?.iter() {
            if w < n && !at(&mark, w)? {
                *ref_mut_at(&mut mark, w)? = true;
                stack.push(w);
            }
        }
    }
    Ok(mark)
}

/// SCC Тарьяна (итеративно); порядок выдачи — обратный топологический.
/// Tarjan SCC (iterative); emission order is reverse topological.
///
/// # Математика / Math
/// `MATH.md` §13: SCC + BTF; рёбра направлены «зависимый → зависимость»,
/// поэтому порядок выдачи Тарьяна — порядок решения.
/// `MATH.md` §13: SCC + BTF; edges point "dependent → dependency", hence
/// Tarjan's emission order is the solve order.
pub(crate) fn scc_order(adj: &[Vec<usize>], allowed: &[bool]) -> Result<Vec<Vec<usize>>> {
    let n = adj.len();
    let mut index: Vec<u32> = vec![0; n];
    let mut low: Vec<u32> = vec![0; n];
    let mut on_stack: Vec<bool> = vec![false; n];
    let mut stack: Vec<usize> = Vec::with_capacity(n);
    let mut frames: Vec<(usize, usize)> = Vec::with_capacity(n);
    let mut timer: u32 = 1;
    let mut out: Vec<Vec<usize>> = Vec::new();

    for start in 0..n {
        if !at(allowed, start)? || at(&index, start)? != 0 {
            continue;
        }
        *ref_mut_at(&mut index, start)? = timer;
        *ref_mut_at(&mut low, start)? = timer;
        timer = timer.saturating_add(1);
        stack.push(start);
        *ref_mut_at(&mut on_stack, start)? = true;
        frames.push((start, 0));

        while !frames.is_empty() {
            let top = frames.len().saturating_sub(1);
            let (v, pos) = at(&frames, top)?;
            let neighbors = ref_at(adj, v)?;
            if pos < neighbors.len() {
                ref_mut_at(&mut frames, top)?.1 = pos.saturating_add(1);
                let w = at(neighbors, pos)?;
                if !at(allowed, w)? {
                    continue;
                }
                if at(&index, w)? == 0 {
                    *ref_mut_at(&mut index, w)? = timer;
                    *ref_mut_at(&mut low, w)? = timer;
                    timer = timer.saturating_add(1);
                    stack.push(w);
                    *ref_mut_at(&mut on_stack, w)? = true;
                    frames.push((w, 0));
                } else if at(&on_stack, w)? {
                    let cand = at(&index, w)?;
                    if cand < at(&low, v)? {
                        *ref_mut_at(&mut low, v)? = cand;
                    }
                }
            } else {
                frames.pop();
                if at(&low, v)? == at(&index, v)? {
                    let mut comp = Vec::new();
                    while let Some(w) = stack.pop() {
                        *ref_mut_at(&mut on_stack, w)? = false;
                        comp.push(w);
                        if w == v {
                            break;
                        }
                    }
                    comp.sort();
                    out.push(comp);
                }
                if let Some(&(p, _)) = frames.last() {
                    let cand = at(&low, v)?;
                    if cand < at(&low, p)? {
                        *ref_mut_at(&mut low, p)? = cand;
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Компоненты недоопределённой части по неориентированной связности.
/// Components of the under-determined part by undirected connectivity.
fn undirected_components(
    fwd: &[Vec<usize>],
    rev: &[Vec<usize>],
    under: &[bool],
    over: &[bool],
) -> Result<Vec<Vec<usize>>> {
    let n = fwd.len();
    let mut seen = vec![false; n];
    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut stack: Vec<usize> = Vec::with_capacity(n);
    for s in 0..n {
        if !at(under, s)? || at(over, s)? || at(&seen, s)? {
            continue;
        }
        *ref_mut_at(&mut seen, s)? = true;
        stack.push(s);
        let mut comp = Vec::new();
        while let Some(v) = stack.pop() {
            comp.push(v);
            for &w in ref_at(fwd, v)?.iter() {
                if at(under, w)? && !at(over, w)? && !at(&seen, w)? {
                    *ref_mut_at(&mut seen, w)? = true;
                    stack.push(w);
                }
            }
            for &w in ref_at(rev, v)?.iter() {
                if at(under, w)? && !at(over, w)? && !at(&seen, w)? {
                    *ref_mut_at(&mut seen, w)? = true;
                    stack.push(w);
                }
            }
        }
        comp.sort();
        out.push(comp);
    }
    out.sort_by(|a, b| a.first().cmp(&b.first()));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matching_finds_maximum_on_path_graph() {
        let adj = vec![vec![0usize, 1], vec![1], vec![1, 2]];
        let (pu, pv) = max_matching(&adj, 3).unwrap();
        let size = pu.iter().filter(|x| x.is_some()).count();
        assert_eq!(size, 3);
        assert!(pv.iter().all(|x| x.is_some()));
    }

    #[test]
    fn matching_handles_rectangular_deficiency() {
        let adj = vec![vec![0usize], vec![0], vec![0]];
        let (pu, pv) = max_matching(&adj, 1).unwrap();
        assert_eq!(pu.iter().filter(|x| x.is_some()).count(), 1);
        assert_eq!(pv.iter().filter(|x| x.is_some()).count(), 1);
    }

    #[test]
    fn components_split_disjoint_groups() {
        let con = vec![vec![0u32, 1], vec![2u32, 3]];
        let comps = entity_components(4, &con);
        assert_eq!(comps.len(), 2);
        assert_eq!(comps[0], vec![0, 1]);
        assert_eq!(comps[1], vec![2, 3]);
    }

    #[test]
    fn scc_emits_dependencies_first() {
        // 0 → 1 (0 зависит от 1), 1 — самодостаточен.
        // 0 → 1 (0 depends on 1), 1 is self-contained.
        let adj = vec![vec![1usize], Vec::new()];
        let allowed = vec![true, true];
        let sccs = scc_order(&adj, &allowed).unwrap();
        assert_eq!(sccs.len(), 2);
        assert_eq!(sccs[0], vec![1]);
        assert_eq!(sccs[1], vec![0]);
    }

    #[test]
    fn scc_groups_cycle_into_one_block() {
        let adj = vec![vec![1usize], vec![0]];
        let allowed = vec![true, true];
        let sccs = scc_order(&adj, &allowed).unwrap();
        assert_eq!(sccs.len(), 1);
        assert_eq!(sccs[0], vec![0, 1]);
    }

    #[test]
    fn merge_renumbers_block_ids() {
        let mut a = empty_decomposition();
        a.subsystems.push(Subsystem {
            id: 0,
            kind: SubsystemKind::Numeric,
            vars: Vec::new(),
            eqs: Vec::new(),
            inputs: Vec::new(),
            outputs: Vec::new(),
        });
        a.order.push(0);
        let mut b = empty_decomposition();
        merge_into(&mut b, &a);
        merge_into(&mut b, &a);
        assert_eq!(b.subsystems.len(), 2);
        assert_eq!(b.subsystems[1].id, 1);
        assert_eq!(b.order, vec![0, 1]);
    }
}
