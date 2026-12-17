// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/normalize.rs
// Назначение: пакетная ренормализация параметров сущностей после шага решателя.
// Purpose   : batch renormalization of entity parameters after a solver step.
//
// Математика: MATH.md §7 (нормализация после шага), §8 (нормализация углов),
//             §12 (дрейф нормировки), DECISIONS D-015
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::entity::Entity;

/// Ренормализует параметры всех переданных сущностей.
/// Renormalizes the parameters of all the given entities.
///
/// # Математика / Math
/// `MATH.md` §7, §12, D-015: нормировка выполняется после каждого шага
/// решателя; уравнение нормировки как ограничение не вводится — дрейф гасится
/// этой процедурой. Каждая сущность нормализует собственный блок параметров
/// (`Entity::normalize`), идемпотентно.
/// `MATH.md` §7, §12, D-015: normalization runs after every solver step; the
/// normalization equation is never added as a constraint — drift is damped by
/// this procedure. Each entity normalizes its own parameter block
/// (`Entity::normalize`), idempotently.
///
/// # Детерминизм / Determinism
/// Обход в порядке итератора; результат не зависит от числа потоков.
/// Traversal follows the iterator order; the result is thread-count independent.
///
/// # Сложность / Complexity
/// O(суммы стоимостей `normalize`), итеративно, без аллокаций.
/// O(sum of the `normalize` costs), iterative, allocation-free.
///
/// # Единицы / Units
/// Безразмерные внутренние величины; углы в радианах.
/// Dimensionless internal quantities; angles in radians.
///
/// # Ошибки / Errors
/// Паник нет: короткие срезы трактуются реализациями сущностей.
/// No panics: short slices are handled by the entity implementations.
pub fn renormalize_all<'a>(entities: impl Iterator<Item = (&'a dyn Entity, &'a mut [f64])>) {
    for (e, p) in entities {
        e.normalize(p);
    }
}

#[cfg(test)]
mod tests {
    use super::renormalize_all;
    use crate::d2::circle::Circle2;
    use crate::d2::ellipse::Ellipse2;
    use crate::d2::point::Point2;
    use crate::d3::frame::Frame3;
    use crate::entity::Entity;
    use core::f64::consts::PI;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn renormalize_all_fixes_negative_radius() {
        let mut p = [0.0, 0.0, -5.0];
        let items: Vec<(&dyn Entity, &mut [f64])> = vec![(&Circle2, &mut p)];
        renormalize_all(items.into_iter());
        assert!(close(p[2], 5.0));
    }

    #[test]
    fn renormalize_all_processes_every_entity() {
        let mut p_point = [1.0, 2.0];
        let mut p_circle = [0.0, 0.0, -3.0];
        let mut p_ellipse = [0.0, 0.0, -4.0, -2.0, 3.0 * PI];
        let items: Vec<(&dyn Entity, &mut [f64])> = vec![
            (&Point2, &mut p_point),
            (&Circle2, &mut p_circle),
            (&Ellipse2, &mut p_ellipse),
        ];
        renormalize_all(items.into_iter());
        assert!(close(p_point[0], 1.0));
        assert!(close(p_circle[2], 3.0));
        assert!(close(p_ellipse[2], 4.0));
        assert!(close(p_ellipse[3], 2.0));
        assert!(close(p_ellipse[4], PI));
    }

    #[test]
    fn renormalize_all_is_idempotent() {
        let mut p = [0.0, 0.0, -7.0];
        let items: Vec<(&dyn Entity, &mut [f64])> = vec![(&Circle2, &mut p)];
        renormalize_all(items.into_iter());
        let once = p;
        let items2: Vec<(&dyn Entity, &mut [f64])> = vec![(&Circle2, &mut p)];
        renormalize_all(items2.into_iter());
        assert_eq!(p, once);
    }

    #[test]
    fn renormalize_all_normalizes_frames() {
        let mut p = [1.0, 2.0, 3.0, 0.0, 0.0, 3.0 * PI];
        let before = Frame3::get(&p);
        let items: Vec<(&dyn Entity, &mut [f64])> = vec![(&Frame3, &mut p)];
        renormalize_all(items.into_iter());
        let after = Frame3::get(&p);
        let v = ogcs_math::Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        };
        let a = before.apply_point(v);
        let b = after.apply_point(v);
        assert!(close(a.x, b.x));
        assert!(close(a.y, b.y));
        assert!(close(a.z, b.z));
    }

    #[test]
    fn renormalize_all_of_empty_iterator_is_noop() {
        let items: Vec<(&dyn Entity, &mut [f64])> = Vec::new();
        renormalize_all(items.into_iter());
    }
}
