// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/free_motions.rs
// Назначение: свободные движения как базис нуль-пространства якобиана.
// Purpose   : free motions as a basis of the Jacobian null space.
//
// Математика: MATH.md §9 (N = V[:, rank:]), §13 (структурные компоненты), §17 (подвижность)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: классификация `MotionKind` — эвристика по поддержке вектора и
// совпадению/параллельности перемещений сущностей (координаты в контракт не
// передаются). Формулы MATH.md классификацию не задают; отступление зафиксировано.
// Assumption: `MotionKind` classification is a heuristic based on the vector
// support and on equality/parallelism of per-entity displacements (coordinates
// are not passed by the contract). MATH.md does not define the classification;
// the deviation is recorded.

use core::ops::Range;

use ogcs_core::{EntityId, Error, Ids, Result};
use ogcs_geometry::ParamLayout;
use ogcs_sparse::Csr;

use crate::rank::{csr_view, dense_of, qr_null_space, CsrView, Dense, DENSE_LIMIT, EPS_GUARD};

/// Тип свободного движения. / Kind of free motion.
///
/// # Математика / Math
/// `MATH.md` §17: подвижность механизма; тип — подсказка для интерфейса.
/// `MATH.md` §17: mechanism mobility; the kind is a UI hint.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MotionKind {
    /// Перенос. / Translation.
    Translation,
    /// Поворот. / Rotation.
    Rotation,
    /// Масштабирование. / Scaling.
    Scaling,
    /// Деформация. / Flex.
    Flex,
}

/// Свободное движение: направление в пространстве переменных.
/// Free motion: a direction in the variable space.
///
/// # Математика / Math
/// `MATH.md` §9: столбец базиса нуль-пространства, нормированный по Евклиду.
/// `MATH.md` §9: a Euclidean-normalized null-space basis column.
///
/// # Единицы / Units
/// Безразмерное направление; масштаб задаётся вызывающим.
/// Dimensionless direction; the magnitude is set by the caller.
pub struct FreeMotion {
    /// Компоненты по всем переменным раскладки. / Components over all layout variables.
    pub direction: Vec<f64>,
    /// Затронутые сущности. / Affected entities.
    pub entities: Ids,
    /// Тип движения. / Motion kind.
    pub kind: MotionKind,
}

/// Базис свободных движений по компонентам связности.
/// Basis of free motions per connected component.
///
/// # Математика / Math
/// `MATH.md` §9: `N = V[:, rank:]` — здесь ортогональное дополнение к `range(Jᵀ)`
/// через QR с накоплением Q; компоненты обрабатываются независимо (§13).
/// `MATH.md` §9: `N = V[:, rank:]` — here the orthogonal complement of `range(Jᵀ)`
/// via QR with Q accumulation; components are handled independently (§13).
///
/// # Единицы / Units
/// `tol` — относительный порог ранга. / `tol` is the relative rank threshold.
///
/// # Ошибки / Errors
/// `InvalidModel` — некорректный CSR или `tol`; `BudgetExceeded` — компонента
/// больше плотного предела `DENSE_LIMIT`.
/// `InvalidModel` — malformed CSR or `tol`; `BudgetExceeded` — a component exceeds
/// the dense limit `DENSE_LIMIT`.
///
/// # Сложность / Complexity
/// O(Σ k³) по компонентам, k ≤ DENSE_LIMIT; без рекурсии.
/// O(Σ k³) over components, k ≤ DENSE_LIMIT; no recursion.
pub fn free_motions(j: &Csr, l: &ParamLayout, tol: f64) -> Result<Vec<FreeMotion>> {
    if !tol.is_finite() || tol <= 0.0 {
        return Err(Error::InvalidModel("analysis: invalid rank tolerance"));
    }
    let view = csr_view(j)?;
    let n_cols = view.n_cols;
    let ents = l.entities();
    let mut ranges: Vec<(EntityId, Range<usize>)> = Vec::with_capacity(ents.len());
    for &e in ents {
        ranges.push((e, l.entity_range(e)));
    }

    let comps = column_components(&view)?;
    let mut out = Vec::new();
    for comp in comps {
        if comp.len() > DENSE_LIMIT {
            return Err(Error::BudgetExceeded);
        }
        let rows = rows_of_columns(&view, &comp)?;
        if rows.len() > DENSE_LIMIT {
            return Err(Error::BudgetExceeded);
        }
        let basis: Vec<Vec<f64>> = if rows.is_empty() {
            let mut b = Vec::with_capacity(comp.len());
            for i in 0..comp.len() {
                let mut v = vec![0.0; comp.len()];
                if let Some(slot) = v.get_mut(i) {
                    *slot = 1.0;
                }
                b.push(v);
            }
            b
        } else {
            let a = transposed_block(&view, &comp, &rows)?;
            qr_null_space(&a, tol)?
        };
        for local in basis {
            let mut dir = vec![0.0; n_cols];
            for (i, &c) in comp.iter().enumerate() {
                let v = *crate::rank::at_f64(&local, i)?;
                if let Some(slot) = dir.get_mut(c) {
                    *slot = v;
                }
            }
            normalize(&mut dir);
            let (entities, kind) = classify(&dir, &ranges, tol);
            out.push(FreeMotion {
                direction: dir,
                entities,
                kind,
            });
        }
    }
    Ok(out)
}

/// Компоненты связности по столбцам (union-find).
/// Column connected components (union-find).
fn column_components(v: &CsrView<'_>) -> Result<Vec<Vec<usize>>> {
    let mut parent: Vec<usize> = (0..v.n_cols).collect();
    for r in 0..v.n_rows {
        let row = crate::rank::csr_row(v, r)?;
        let first = match row.first() {
            Some(&(c, _)) => c,
            None => continue,
        };
        let root = uf_find(&mut parent, first);
        for &(c, _) in row.iter().skip(1) {
            let other = uf_find(&mut parent, c);
            if other != root {
                if let Some(slot) = parent.get_mut(other) {
                    *slot = root;
                }
            }
        }
    }
    let mut groups: ogcs_core::DetMap<usize, Vec<usize>> = ogcs_core::DetMap::new();
    for c in 0..v.n_cols {
        let r = uf_find(&mut parent, c);
        match groups.get_mut(&r) {
            Some(list) => list.push(c),
            None => {
                groups.insert(r, vec![c]);
            }
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    for (_, list) in groups.iter() {
        let mut l = list.clone();
        l.sort();
        out.push(l);
    }
    out.sort_by(|a, b| a.first().cmp(&b.first()));
    Ok(out)
}

/// Итеративный union-find. / Iterative union-find.
fn uf_find(parent: &mut [usize], v: usize) -> usize {
    let mut root = v;
    loop {
        match parent.get(root) {
            Some(&p) if p != root => root = p,
            _ => break,
        }
    }
    let mut cur = v;
    while cur != root {
        let next = match parent.get(cur) {
            Some(&p) => p,
            None => break,
        };
        if let Some(slot) = parent.get_mut(cur) {
            *slot = root;
        }
        cur = next;
    }
    root
}

/// Строки, затрагивающие столбцы компоненты. / Rows touching the component columns.
fn rows_of_columns(v: &CsrView<'_>, comp: &[usize]) -> Result<Vec<usize>> {
    let mut rows = Vec::new();
    for r in 0..v.n_rows {
        let row = crate::rank::csr_row(v, r)?;
        if row.iter().any(|&(c, _)| comp.binary_search(&c).is_ok()) {
            rows.push(r);
        }
    }
    Ok(rows)
}

/// Транспонированный блок компоненты. / Transposed block of a component.
fn transposed_block(v: &CsrView<'_>, comp: &[usize], rows: &[usize]) -> Result<Dense> {
    let mut d = Dense::zeros(comp.len(), rows.len());
    for (j, &r) in rows.iter().enumerate() {
        for &(c, x) in crate::rank::csr_row(v, r)?.iter() {
            if let Ok(pos) = comp.binary_search(&c) {
                d.add(pos, j, x)?;
            }
        }
    }
    let _ = dense_of;
    Ok(d)
}

/// Евклидова нормировка. / Euclidean normalization.
fn normalize(v: &mut [f64]) {
    let mut scale = 0.0f64;
    for &x in v.iter() {
        scale = scale.max(x.abs());
    }
    if scale <= EPS_GUARD {
        return;
    }
    let mut s = 0.0;
    for &x in v.iter() {
        let t = x / scale;
        s += t * t;
    }
    let n = scale * s.sqrt();
    if n <= EPS_GUARD {
        return;
    }
    for x in v.iter_mut() {
        *x /= n;
    }
}

/// Поддержка вектора и эвристический тип движения.
/// Vector support and heuristic motion kind.
fn classify(
    dir: &[f64],
    ranges: &[(EntityId, Range<usize>)],
    tol: f64,
) -> (Ids, MotionKind) {
    let mut entities = Ids::new();
    let mut slices: Vec<&[f64]> = Vec::new();
    for (e, r) in ranges {
        let start = r.start.min(dir.len());
        let end = r.end.min(dir.len());
        if start >= end {
            continue;
        }
        let s = match dir.get(start..end) {
            Some(s) => s,
            None => continue,
        };
        let mut n = 0.0f64;
        for &x in s {
            n += x * x;
        }
        if n.sqrt() > tol {
            entities.push(*e);
            slices.push(s);
        }
    }
    if slices.len() <= 1 {
        return (entities, MotionKind::Flex);
    }
    let reference = match slices.first() {
        Some(s) => *s,
        None => return (entities, MotionKind::Flex),
    };
    let mut identical = true;
    let mut parallel = true;
    let mut equal_norm = true;
    let rn = norm(reference);
    for s in slices.iter().skip(1) {
        if s.len() != reference.len() {
            identical = false;
            parallel = false;
            equal_norm = false;
            break;
        }
        let n = norm(s);
        let mut dot = 0.0;
        for (i, &x) in s.iter().enumerate() {
            let y = reference.get(i).copied().unwrap_or(0.0);
            dot += x * y;
            if (x - y).abs() > tol * (1.0 + y.abs()) {
                identical = false;
            }
        }
        if (dot.abs() - n * rn).abs() > tol * (1.0 + n * rn) {
            parallel = false;
        }
        if (n - rn).abs() > tol * (1.0 + rn) {
            equal_norm = false;
        }
    }
    let kind = if identical {
        MotionKind::Translation
    } else if parallel {
        MotionKind::Scaling
    } else if equal_norm {
        MotionKind::Rotation
    } else {
        MotionKind::Flex
    };
    (entities, kind)
}

/// Евклидова норма среза. / Euclidean norm of a slice.
fn norm(s: &[f64]) -> f64 {
    let mut scale = 0.0f64;
    for &x in s {
        scale = scale.max(x.abs());
    }
    if scale <= EPS_GUARD {
        return 0.0;
    }
    let mut acc = 0.0;
    for &x in s {
        let t = x / scale;
        acc += t * t;
    }
    scale * acc.sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn components_split_independent_columns() {
        let rp = [0u32, 2, 3];
        let ci = [0u32, 1, 2];
        let va = [1.0, 1.0, 1.0];
        let v = CsrView {
            n_rows: 2,
            n_cols: 3,
            row_ptr: &rp,
            col_idx: &ci,
            values: &va,
        };
        let comps = column_components(&v).unwrap();
        assert_eq!(comps.len(), 2);
        assert_eq!(comps[0], vec![0, 1]);
        assert_eq!(comps[1], vec![2]);
    }

    #[test]
    fn normalization_produces_unit_vector() {
        let mut v = vec![3.0, 4.0, 0.0];
        normalize(&mut v);
        assert!((norm(&v) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn zero_vector_stays_zero() {
        let mut v = vec![0.0, 0.0];
        normalize(&mut v);
        assert_eq!(v, vec![0.0, 0.0]);
    }
}
