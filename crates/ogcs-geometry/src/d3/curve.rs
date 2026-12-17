// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/curve.rs
// Назначение: составная пространственная кривая — вид без собственных параметров.
// Purpose   : a composite space curve — a kind without own parameters.
//
// Математика: MATH.md §2 (кривые как ссылки на примитивы), §15 (кампозиты путей)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;

/// Вид пространственной кривой. / The kind of a space curve.
///
/// Состав вариантов контрактом не задан; перечислены базовые виды кривых,
/// встречающиеся в каталоге сопряжений (`MATH.md` §5: Cam/Path).
/// The variant list is not fixed by the contract; the base curve kinds used by
/// the mating catalog are listed (`MATH.md` §5: Cam/Path).
///
/// # Единицы / Units
/// Не применимо: перечисление. / Not applicable: an enumeration.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Curve3Kind {
    /// Прямая/отрезок. / A line/segment.
    Line,
    /// Окружность или дуга. / A circle or arc.
    #[default]
    Circle,
    /// Эллипс или эллиптическая дуга. / An ellipse or elliptic arc.
    Ellipse,
    /// B-сплайн. / A B-spline.
    BSpline,
    /// NURBS-кривая. / A NURBS curve.
    Nurbs,
}

/// Составная пространственная кривая заданного вида.
/// A composite space curve of the given kind.
///
/// # Математика / Math
/// `MATH.md` §2: кривая — ссылка на примитив; собственных параметров у обёртки
/// нет, параметры живут в примитиве (`Circle3`, `Ellipse3`, сплайны и т.д.).
/// `MATH.md` §2: the curve references a primitive; the wrapper has no own
/// parameters, they live in the primitive (`Circle3`, `Ellipse3`, splines, …).
///
/// # Единицы / Units
/// Не применимо. / Not applicable.
///
/// # Ограничения / Limitations
/// `CurveEval` не реализуется: вычисление требует развернуть примитив (нет
/// `Model`, D-008). / `CurveEval` is not implemented: evaluation needs the
/// primitive resolved (no `Model`, D-008).
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Curve3 {
    /// Вид кривой. / The curve kind.
    pub kind: Curve3Kind,
}

impl Entity for Curve3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Curve3
    }

    /// Собственных параметров нет: они у примитива.
    /// No own parameters: they belong to the primitive.
    fn param_count(&self) -> usize {
        0
    }

    fn dof(&self) -> usize {
        0
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Обёртка не требует ренормализации. / The wrapper needs no renormalization.
    fn normalize(&self, _p: &mut [f64]) {}

    /// Пустой бокс: примитив неизвестен без `Model`.
    /// An empty box: the primitive is unknown without `Model`.
    fn bbox(&self, _p: &[f64]) -> BBox {
        BBox::default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::{Curve3, Curve3Kind};
    use crate::entity::{Entity, EntityKind};
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    #[test]
    fn curve3_param_count_and_dof_are_zero() {
        let c = Curve3 {
            kind: Curve3Kind::Line,
        };
        assert_eq!(c.param_count(), 0);
        assert_eq!(c.dof(), 0);
        assert_eq!(c.kind(), EntityKind::Curve3);
    }

    #[test]
    fn curve3_kind_variants_are_distinct() {
        let all = [
            Curve3Kind::Line,
            Curve3Kind::Circle,
            Curve3Kind::Ellipse,
            Curve3Kind::BSpline,
            Curve3Kind::Nurbs,
        ];
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate() {
                assert_eq!(a == b, i == j);
            }
        }
    }

    #[test]
    fn curve3_kind_default_is_circle() {
        assert_eq!(Curve3Kind::default(), Curve3Kind::Circle);
        assert_eq!(Curve3::default().kind, Curve3Kind::Circle);
    }

    #[test]
    fn curve3_has_no_internal_residuals() {
        let c = Curve3::default();
        let mut r = [3.0; 1];
        assert_eq!(c.internal_residuals(&[], &mut r), 0);
        assert!(close(r[0], 3.0));
    }

    #[test]
    fn curve3_normalize_is_idempotent() {
        let c = Curve3::default();
        let mut p: [f64; 0] = [];
        c.normalize(&mut p);
        assert_eq!(p.len(), 0);
    }

    #[test]
    fn curve3_bbox_is_empty_by_design() {
        let c = Curve3::default();
        let b = c.bbox(&[]);
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn curve3_as_any_downcasts() {
        let c = Curve3 {
            kind: Curve3Kind::BSpline,
        };
        let e: &dyn Entity = &c;
        assert!(e.as_any().downcast_ref::<Curve3>().is_some());
    }
}
