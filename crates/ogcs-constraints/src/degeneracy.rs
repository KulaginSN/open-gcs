// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/degeneracy.rs
// Назначение: перечисление вырождений и общий детектор по сущностям ограничения.
// Purpose   : the degeneracy enumeration and a shared detector over constraint entities.
//
// Математика: MATH.md §4 (вырождения ZeroLength, ZeroRadius, коллинеарность), §5 (оси)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — core, math, geometry.

use crate::constraint::{Constraint, EvalCtx};
use crate::formulation::{circle_radius, dir3, line2_ends, p2, params};
use ogcs_core::{EntityId, EPS_GUARD, TAU_ANGULAR};

/// Вырождение конфигурации ограничения.
/// A constraint-configuration degeneracy.
///
/// # Математика / Math
/// `MATH.md` §4: вырождения фиксируются на верхнем уровне, чтобы численный решатель
/// не сошёлся к сингулярной точке ветвления; невязка обязана оставаться конечной.
/// `MATH.md` §4: degeneracies are recorded upstream so the numeric solver does not
/// converge to a singular branch point; the residual must stay finite.
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: an enumeration.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Degeneracy {
    /// Нулевая длина прямой. / A zero-length line.
    ZeroLength {
        /// Вырожденная прямая. / The degenerate line.
        e: EntityId,
    },
    /// Нулевой радиус окружности. / A zero-radius circle.
    ZeroRadius {
        /// Вырожденная окружность. / The degenerate circle.
        e: EntityId,
    },
    /// Совпадающие (соосные) направления. / Coincident (coaxial) directions.
    CoincidentAxes {
        /// Первая ось. / The first axis.
        a: EntityId,
        /// Вторая ось. / The second axis.
        b: EntityId,
    },
    /// Схлопнувшийся треугольник (коллинеарные точки).
    /// A collapsed triangle (collinear points).
    CollapsedTriangle {
        /// Три коллинеарные точки. / The three collinear points.
        pts: [EntityId; 3],
    },
    /// Почти-сингулярная система связей. / A nearly singular relation system.
    NearSingular {
        /// Оценка числа обусловленности. / An estimate of the condition number.
        cond: f64,
    },
}

/// Общий детектор вырождений по сущностям ограничения.
/// A shared degeneracy detector over the constraint's entities.
///
/// Сначала спрашивается собственный детектор ограничения; затем выполняется
/// геометрический скан: нулевая длина прямой, нулевой радиус окружности,
/// совпадающие направления и коллинеарные тройки точек.
/// The constraint's own detector is queried first; then a geometric scan runs:
/// zero-length lines, zero-radius circles, coincident directions and collinear
/// point triples.
///
/// # Математика / Math
/// `MATH.md` §4: `L → 0`, `R → 0`, коллинеарные точки; `MATH.md` §5: `c → 0`
/// для почти параллельных осей.
/// `MATH.md` §4: `L → 0`, `R → 0`, collinear points; `MATH.md` §5: `c → 0` for
/// nearly parallel axes.
///
/// # Детерминизм / Determinism
/// Обход сущностей — в порядке, заданном ограничением; тройки точек — по возрастанию
/// позиций. / Entities are walked in the constraint's order; point triples by position.
///
/// # Ошибки / Errors
/// Паник нет: неизвестные сущности пропускаются. / No panics: unknown entities are skipped.
pub fn detect(c: &dyn Constraint, ctx: &EvalCtx) -> Option<Degeneracy> {
    if let Some(d) = c.degeneracy(ctx) {
        return Some(d);
    }
    let ents = c.entities();
    let mut points: Vec<(EntityId, ogcs_math::Vec2)> = Vec::new();
    let mut dirs: Vec<(EntityId, ogcs_math::Vec3)> = Vec::new();
    for &e in ents {
        let p = params(ctx, e);
        match p.len() {
            // Окружность: cx, cy, r. / A circle: cx, cy, r.
            3 => {
                if circle_radius(p) <= EPS_GUARD {
                    return Some(Degeneracy::ZeroRadius { e });
                }
            }
            // Прямая: ax, ay, bx, by. / A line: ax, ay, bx, by.
            4 => {
                let (a, b) = line2_ends(p);
                if (a - b).norm() <= EPS_GUARD {
                    return Some(Degeneracy::ZeroLength { e });
                }
            }
            _ => {}
        }
        if p.len() >= 2 {
            points.push((e, p2(p)));
        }
        // Направление 3D распознаётся парой углов; отличить от точки нельзя без
        // вида сущности, поэтому направления собираются из 2-параметровых блоков.
        // A 3D direction is a two-angle pair; it cannot be told from a point
        // without the entity kind, so directions are gathered from 2-param blocks.
        if p.len() == 2 {
            dirs.push((e, dir3(p)));
        }
    }
    // Совпадающие направления (соосность). / Coincident directions (coaxiality).
    for i in 0..dirs.len() {
        for j in (i + 1)..dirs.len() {
            let (ea, da) = dirs[i];
            let (eb, db) = dirs[j];
            if da.cross(db).norm() <= TAU_ANGULAR && da.dot(db) > 0.0 {
                return Some(Degeneracy::CoincidentAxes { a: ea, b: eb });
            }
        }
    }
    // Коллинеарные тройки точек. / Collinear point triples.
    for i in 0..points.len() {
        for j in (i + 1)..points.len() {
            for k in (j + 1)..points.len() {
                let (ea, a) = points[i];
                let (eb, b) = points[j];
                let (ec, cc) = points[k];
                if (b - a).cross(cc - a).abs() <= EPS_GUARD {
                    return Some(Degeneracy::CollapsedTriangle { pts: [ea, eb, ec] });
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::{detect, Degeneracy};
    use crate::constraint::{Constraint, ConstraintKind, EvalCtx};
    use crate::testutil::{ctx, eids};
    use ogcs_autodiff::JacobianBlock;
    use ogcs_core::{EntityId, Result};

    /// Ограничение-носитель списка сущностей для детектора.
    /// A carrier constraint exposing an entity list for the detector.
    struct Carrier(Vec<EntityId>);

    impl Constraint for Carrier {
        fn kind(&self) -> ConstraintKind {
            ConstraintKind::Coincident
        }
        fn arity(&self) -> usize {
            self.0.len()
        }
        fn entities(&self) -> &[EntityId] {
            &self.0
        }
        fn residual_count(&self) -> usize {
            0
        }
        fn residuals(&self, _ctx: &EvalCtx, _out: &mut [f64]) -> Result<()> {
            Ok(())
        }
        fn jacobian(&self, _ctx: &EvalCtx, _out: &mut JacobianBlock) -> Result<()> {
            Ok(())
        }
        fn dof_removed(&self) -> usize {
            0
        }
    }

    #[test]
    fn detect_normal_configuration_is_none() {
        let id = eids(2);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0]), (id[1], 2, &[1.0, 2.0])]);
        let got = detect(&Carrier(vec![id[0], id[1]]), &c.eval());
        assert_eq!(got, None);
    }

    #[test]
    fn detect_zero_length_line_boundary() {
        let id = eids(1);
        let c = ctx(&[(id[0], 4, &[1.0, 1.0, 1.0, 1.0])]);
        let got = detect(&Carrier(vec![id[0]]), &c.eval());
        assert_eq!(got, Some(Degeneracy::ZeroLength { e: id[0] }));
    }

    #[test]
    fn detect_zero_radius_circle() {
        let id = eids(1);
        let c = ctx(&[(id[0], 3, &[0.0, 0.0, 0.0])]);
        let got = detect(&Carrier(vec![id[0]]), &c.eval());
        assert_eq!(got, Some(Degeneracy::ZeroRadius { e: id[0] }));
    }

    #[test]
    fn detect_collapsed_triangle() {
        let id = eids(3);
        let c = ctx(&[
            (id[0], 2, &[0.0, 0.0]),
            (id[1], 2, &[1.0, 0.0]),
            (id[2], 2, &[2.0, 0.0]),
        ]);
        let got = detect(&Carrier(id.clone()), &c.eval());
        assert_eq!(
            got,
            Some(Degeneracy::CollapsedTriangle {
                pts: [id[0], id[1], id[2]]
            })
        );
    }

    #[test]
    fn detect_unknown_entity_is_skipped_without_panic() {
        let id = eids(1);
        let c = ctx(&[(id[0], 2, &[0.0, 0.0])]);
        let missing = eids(2)[1];
        let got = detect(&Carrier(vec![missing]), &c.eval());
        assert_eq!(got, None);
    }
}
