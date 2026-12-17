// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/rubber_band.rs
// Назначение: мягкое следование — ближайшее допустимое положение цели.
// Purpose   : soft following — the nearest feasible target position.
//
// Математика: MATH.md §12.6 (минимальное изменение), §19 (интерактив),
//             §8 (устойчивая норма), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: точная проекция на допустимое множество требует невязок, а `Model`
// в сигнатуру не передаётся. Консервативная эвристика: цель удерживается в пределах
// характерного размера затронутой подсистемы (расстояния между парами координат
// её переменных). При отсутствии других переменных цель не ограничивается.
// Assumption: an exact projection onto the feasible set requires residuals, but
// `Model` is not passed to the signature. Conservative heuristic: the target is kept
// within the characteristic extent of the affected subsystem (distances between
// coordinate pairs of its variables). With no other variables the target is unbounded.

use ogcs_math::Vec2;

use crate::reduced::ReducedSystem;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
const EPS_GUARD: f64 = 1e-300;

/// Ближайшее допустимое положение цели. / Nearest feasible target position.
///
/// # Математика / Math
/// `d = target − anchor`; если `|d| > R`, то `anchor + d·R/|d|`, где `R` — характерный
/// размер подсистемы; иначе цель достижима и возвращается без изменения.
/// `d = target − anchor`; if `|d| > R` then `anchor + d·R/|d|` with `R` the subsystem
/// extent; otherwise the target is reachable and returned unchanged.
///
/// # Единицы / Units
/// Безразмерные координаты плоскости. / Dimensionless plane coordinates.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: недостаточные данные дают исходную цель.
/// Returns no errors: insufficient data yields the original target.
///
/// # Сложность / Complexity
/// O(n) по числу переменных, без аллокаций. / O(n) over variables, allocation-free.
pub fn nearest_feasible(target: Vec2, red: &ReducedSystem, x: &[f64]) -> Vec2 {
    if !target.x.is_finite() || !target.y.is_finite() {
        return Vec2::new(0.0, 0.0);
    }
    let ax = match x.first() {
        Some(&v) if v.is_finite() => v,
        _ => return target,
    };
    let ay = match x.get(1) {
        Some(&v) if v.is_finite() => v,
        _ => return target,
    };
    if red.vars.len() < 2 {
        return target;
    }

    let mut radius = 0.0f64;
    let mut i = 2usize;
    while i.saturating_add(1) < x.len() {
        let px = match x.get(i) {
            Some(&v) if v.is_finite() => v,
            _ => {
                i = i.saturating_add(2);
                continue;
            }
        };
        let py = match x.get(i.saturating_add(1)) {
            Some(&v) if v.is_finite() => v,
            _ => {
                i = i.saturating_add(2);
                continue;
            }
        };
        let d = (px - ax).hypot(py - ay);
        if d.is_finite() {
            radius = radius.max(d);
        }
        i = i.saturating_add(2);
    }
    if radius <= EPS_GUARD {
        return target;
    }

    let dx = target.x - ax;
    let dy = target.y - ay;
    let len = dx.hypot(dy);
    if !len.is_finite() || len <= radius {
        return target;
    }
    let k = radius / len;
    Vec2::new(ax + dx * k, ay + dy * k)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn red(n: usize) -> ReducedSystem {
        ReducedSystem {
            vars: vec![ogcs_core::VarId::default(); n],
            eqs: Vec::new(),
            frozen: Vec::new(),
        }
    }

    #[test]
    fn reachable_target_is_unchanged() {
        let r = red(4);
        let x = [0.0, 0.0, 3.0, 4.0];
        let t = nearest_feasible(Vec2::new(1.0, 1.0), &r, &x);
        assert_eq!(t.x, 1.0);
        assert_eq!(t.y, 1.0);
    }

    #[test]
    fn far_target_is_clamped_to_extent() {
        let r = red(4);
        let x = [0.0, 0.0, 3.0, 4.0];
        let t = nearest_feasible(Vec2::new(100.0, 0.0), &r, &x);
        assert!((t.x - 5.0).abs() < 1e-12);
        assert!(t.y.abs() < 1e-12);
    }

    #[test]
    fn single_variable_target_is_free() {
        let r = red(1);
        let x = [0.0];
        let t = nearest_feasible(Vec2::new(9.0, 9.0), &r, &x);
        assert_eq!(t.x, 9.0);
    }

    #[test]
    fn non_finite_target_is_rejected() {
        let r = red(4);
        let x = [0.0, 0.0, 1.0, 1.0];
        let t = nearest_feasible(Vec2::new(f64::NAN, 0.0), &r, &x);
        assert_eq!(t.x, 0.0);
    }
}
