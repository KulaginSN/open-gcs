// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-solver (уровень 6)
// Файл   : src/warm_start.rs
// Назначение: тёплый старт из прежнего состояния и предиктор по скорости.
// Purpose   : warm start from the previous state and a velocity predictor.
//
// Математика: MATH.md §19 (1–3 итерации с тёплым стартом), §12.12 (перезапуск)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `DirtySet` индексирует блоки, а не переменные, и раскладка в сигнатуру
// не передаётся, поэтому тёплый старт konservативен: при отсутствии изменений
// состояние берётся целиком из прежнего, иначе сохраняются новые значения, а
// неконечные восстанавливаются из прежних.
// Assumption: `DirtySet` indexes blocks, not variables, and the layout is not passed
// to the signature, so the warm start is conservative: with no changes the whole state
// is taken from the previous one, otherwise new values are kept and non-finite ones
// are restored from the previous state.

use crate::incremental::DirtySet;

/// Тёплый старт: перенести прежние значения там, где это безопасно.
/// Warm start: transfer previous values where it is safe.
///
/// # Математика / Math
/// `MATH.md` §19: тёплый старт даёт 1–3 итерации в интерактиве.
/// `MATH.md` §19: a warm start yields 1–3 iterations in interactive mode.
///
/// # Единицы / Units
/// Безразмерные параметры. / Dimensionless parameters.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: лишние компоненты игнорируются.
/// Returns no errors: extra components are ignored.
///
/// # Сложность / Complexity
/// O(n), без аллокаций. / O(n), allocation-free.
pub fn warm_start(x: &mut [f64], prev: &[f64], dirty: &DirtySet) {
    let n = x.len().min(prev.len());
    let clean = !dirty.structure_changed && dirty.blocks.len() == 0;
    if clean {
        for i in 0..n {
            if let (Some(dst), Some(&src)) = (x.get_mut(i), prev.get(i)) {
                if src.is_finite() {
                    *dst = src;
                }
            }
        }
        return;
    }
    for i in 0..n {
        let keep = match x.get(i) {
            Some(&v) => v.is_finite(),
            None => false,
        };
        if keep {
            continue;
        }
        if let (Some(dst), Some(&src)) = (x.get_mut(i), prev.get(i)) {
            if src.is_finite() {
                *dst = src;
            }
        }
    }
}

/// Предиктор: линейная экстраполяция по скорости.
/// Predictor: linear extrapolation by velocity.
///
/// # Математика / Math
/// `x = prev + v·dt` — предиктор перетаскивания (ARCHITECTURE.md §13).
/// `x = prev + v·dt` — the drag predictor (ARCHITECTURE.md §13).
///
/// # Единицы / Units
/// `dt` в единицах времени вызывающего; результат безразмерный.
/// `dt` is in the caller's time units; the result is dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: неконечные данные оставляют значение прежним.
/// Returns no errors: non-finite data leaves the value unchanged.
///
/// # Сложность / Complexity
/// O(n), без аллокаций. / O(n), allocation-free.
pub fn extrapolate(x: &mut [f64], prev: &[f64], velocity: &[f64], dt: f64) {
    if !dt.is_finite() {
        return;
    }
    let n = x.len().min(prev.len()).min(velocity.len());
    for i in 0..n {
        let p = match prev.get(i) {
            Some(&v) => v,
            None => continue,
        };
        let v = match velocity.get(i) {
            Some(&v) => v,
            None => continue,
        };
        let value = p + v * dt;
        if !value.is_finite() {
            continue;
        }
        if let Some(dst) = x.get_mut(i) {
            *dst = value;
        }
    }
}

/// Собрать локальные значения блока из полного состояния.
/// Gather block-local values from the full state.
pub(crate) fn gather_block(
    base: &[f64],
    sub: &ogcs_decompose::Subsystem,
    layout: &ogcs_geometry::ParamLayout,
    out: &mut Vec<f64>,
) {
    out.clear();
    for &v in sub.vars.iter() {
        let idx = layout.index_of(v);
        let value = match base.get(idx) {
            Some(&x) if x.is_finite() => x,
            _ => 0.0,
        };
        out.push(value);
    }
}

/// Разнести локальные значения блока в полное состояние.
/// Scatter block-local values into the full state.
pub(crate) fn scatter_block(
    sub: &ogcs_decompose::Subsystem,
    layout: &ogcs_geometry::ParamLayout,
    local: &[f64],
    full: &mut [f64],
) {
    for (k, &v) in sub.vars.iter().enumerate() {
        let idx = layout.index_of(v);
        let value = match local.get(k) {
            Some(&x) if x.is_finite() => x,
            _ => continue,
        };
        if let Some(slot) = full.get_mut(idx) {
            *slot = value;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_core::BitSet;

    fn dirty(n: usize, structure: bool) -> DirtySet {
        DirtySet {
            components: BitSet::with_len(0),
            blocks: BitSet::with_len(n),
            structure_changed: structure,
        }
    }

    #[test]
    fn clean_state_is_copied_from_previous() {
        let mut x = vec![0.0, 0.0];
        let prev = [1.0, 2.0];
        warm_start(&mut x, &prev, &dirty(0, false));
        assert_eq!(x, vec![1.0, 2.0]);
    }

    #[test]
    fn dirty_state_keeps_new_values() {
        let mut x = vec![5.0, 6.0];
        let prev = [1.0, 2.0];
        let mut d = dirty(2, false);
        d.blocks.set(0);
        warm_start(&mut x, &prev, &d);
        assert_eq!(x, vec![5.0, 6.0]);
    }

    #[test]
    fn non_finite_values_are_restored() {
        let mut x = vec![f64::NAN, 6.0];
        let prev = [1.0, 2.0];
        let mut d = dirty(2, true);
        d.blocks.set(1);
        warm_start(&mut x, &prev, &d);
        assert_eq!(x[0], 1.0);
        assert_eq!(x[1], 6.0);
    }

    #[test]
    fn extrapolation_is_linear() {
        let mut x = vec![0.0, 0.0];
        extrapolate(&mut x, &[1.0, 2.0], &[3.0, 4.0], 0.5);
        assert_eq!(x, vec![2.5, 4.0]);
    }

    #[test]
    fn non_finite_dt_is_ignored() {
        let mut x = vec![9.0];
        extrapolate(&mut x, &[1.0], &[1.0], f64::NAN);
        assert_eq!(x, vec![9.0]);
    }
}
