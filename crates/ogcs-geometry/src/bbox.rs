// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/bbox.rs
// Назначение: габаритный параллелепипед и характерный масштаб модели.
// Purpose   : the bounding box and the characteristic model scale.
//
// Математика: MATH.md §1 (s = diagonal(bbox модели) — характерный масштаб)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use ogcs_math::Vec3;

/// Масштаб по умолчанию для пустой модели. / Default scale of an empty model.
const UNIT_SCALE: f64 = 1.0;

/// Осевой габаритный параллелепипед. / An axis-aligned bounding box.
///
/// # Математика / Math
/// `MATH.md` §1: `s = diagonal(bbox)` — характерный масштаб модели, от которого
/// зависят все допуски (`Tolerances::for_scale`).
/// `MATH.md` §1: `s = diagonal(bbox)` is the characteristic model scale that all
/// tolerances depend on (`Tolerances::for_scale`).
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины. / Dimensionless internal length units.
///
/// # Вырождения / Degeneracies
/// Пустой бокс: `min = +∞`, `max = −∞`, диагональ `0`.
/// An empty box has `min = +∞`, `max = −∞` and a zero diagonal.
///
/// # Ошибки / Errors
/// Тип-данные: проверок и паник нет. / A data type: no checks, no panics.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BBox {
    /// Минимальный угол. / The minimum corner.
    pub min: Vec3,
    /// Максимальный угол. / The maximum corner.
    pub max: Vec3,
}

impl Default for BBox {
    /// Пустой бокс — нейтральный элемент объединения.
    /// The empty box — the identity element of union.
    fn default() -> Self {
        Self {
            min: Vec3 {
                x: f64::INFINITY,
                y: f64::INFINITY,
                z: f64::INFINITY,
            },
            max: Vec3 {
                x: f64::NEG_INFINITY,
                y: f64::NEG_INFINITY,
                z: f64::NEG_INFINITY,
            },
        }
    }
}

impl BBox {
    /// Объединение с другим боксом (покоординатные min/max).
    /// Union with another box (component-wise min/max).
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn union(&mut self, o: &BBox) {
        self.min.x = self.min.x.min(o.min.x);
        self.min.y = self.min.y.min(o.min.y);
        self.min.z = self.min.z.min(o.min.z);
        self.max.x = self.max.x.max(o.max.x);
        self.max.y = self.max.y.max(o.max.y);
        self.max.z = self.max.z.max(o.max.z);
    }

    /// Длина диагонали; для пустого бокса — `0`.
    /// The diagonal length; `0` for an empty box.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: `s = |max − min|`. / `MATH.md` §1: `s = |max − min|`.
    ///
    /// # Единицы / Units
    /// Безразмерные внутренние единицы длины. / Dimensionless internal length units.
    pub fn diagonal(&self) -> f64 {
        let d = self.max - self.min;
        if !d.x.is_finite() || !d.y.is_finite() || !d.z.is_finite() {
            return 0.0;
        }
        if d.x < 0.0 || d.y < 0.0 || d.z < 0.0 {
            return 0.0;
        }
        d.norm()
    }
}

/// Характерный масштаб модели по габаритам всех сущностей.
/// The characteristic model scale from the bounding boxes of all entities.
///
/// # Математика / Math
/// `MATH.md` §1: `s = diagonal(объединения bbox)`; при вырождении — `1.0`,
/// что согласовано с `Tolerances::for_scale`.
/// `MATH.md` §1: `s = diagonal(union of boxes)`; on degeneracy `1.0`, matching
/// `Tolerances::for_scale`.
///
/// # Сложность / Complexity
/// O(числа боксов), без аллокаций. / O(number of boxes), allocation-free.
///
/// # Единицы / Units
/// Безразмерные внутренние единицы длины. / Dimensionless internal length units.
///
/// # Вырождения / Degeneracies
/// Пустой набор или нулевая диагональ → `1.0`.
/// An empty set or a zero diagonal yields `1.0`.
pub fn model_scale(bboxes: &[BBox]) -> f64 {
    let mut all = BBox::default();
    for b in bboxes {
        all.union(b);
    }
    let s = all.diagonal();
    if !s.is_finite() || s <= 0.0 {
        return UNIT_SCALE;
    }
    s
}

#[cfg(test)]
mod tests {
    use super::{model_scale, BBox};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::Vec3;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn unit_box() -> BBox {
        BBox {
            min: Vec3 {
                x: 0.0,
                y: 0.0,
                z: 0.0,
            },
            max: Vec3 {
                x: 1.0,
                y: 1.0,
                z: 1.0,
            },
        }
    }

    #[test]
    fn bbox_default_is_empty() {
        let b = BBox::default();
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn bbox_diagonal_of_unit_cube_is_sqrt_three() {
        assert!(close(unit_box().diagonal(), 3.0f64.sqrt()));
    }

    #[test]
    fn bbox_union_covers_both() {
        let mut a = unit_box();
        let b = BBox {
            min: Vec3 {
                x: -2.0,
                y: 0.5,
                z: 0.0,
            },
            max: Vec3 {
                x: 0.5,
                y: 3.0,
                z: 1.0,
            },
        };
        a.union(&b);
        assert!(close(a.min.x, -2.0));
        assert!(close(a.max.y, 3.0));
    }

    #[test]
    fn bbox_union_with_empty_is_identity() {
        let mut a = unit_box();
        let before = a;
        a.union(&BBox::default());
        assert_eq!(a, before);
    }

    #[test]
    fn bbox_empty_union_with_box_is_box() {
        let mut a = BBox::default();
        a.union(&unit_box());
        assert_eq!(a, unit_box());
    }

    #[test]
    fn model_scale_of_empty_set_is_one() {
        assert!(close(model_scale(&[]), 1.0));
    }

    #[test]
    fn model_scale_of_point_box_is_one() {
        let b = BBox {
            min: Vec3::default(),
            max: Vec3::default(),
        };
        assert!(close(model_scale(&[b]), 1.0));
    }

    #[test]
    fn model_scale_matches_union_diagonal() {
        let a = unit_box();
        let b = BBox {
            min: Vec3 {
                x: 3.0,
                y: 0.0,
                z: 0.0,
            },
            max: Vec3 {
                x: 4.0,
                y: 0.0,
                z: 0.0,
            },
        };
        // Объединение: [0,4] × [0,1] × [0,1] → диагональ √18.
        // Union: [0,4] × [0,1] × [0,1] → diagonal √18.
        assert!(close(model_scale(&[a, b]), 18.0f64.sqrt()));
    }

    #[test]
    fn bbox_diagonal_of_inverted_box_is_zero() {
        let b = BBox {
            min: Vec3 {
                x: 1.0,
                y: 1.0,
                z: 1.0,
            },
            max: Vec3 {
                x: 0.0,
                y: 0.0,
                z: 0.0,
            },
        };
        assert!(close(b.diagonal(), 0.0));
    }
}
