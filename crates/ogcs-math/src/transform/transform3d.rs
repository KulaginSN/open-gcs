// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/transform/transform3d.rs
// Назначение: жёсткое преобразование пространства — точка, направление, обращение, композиция.
// Purpose   : rigid space transform — point, direction, inverse, composition.
//
// Математика: MATH.md §7 (кватернионы, нормировка после шага), §5 (сопряжения 3D)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::transform::quaternion::Quat;
use crate::vector::vec3::Vec3;

/// Жёсткое преобразование пространства: `p' = rot·p + trans`.
/// Rigid space transform: `p' = rot·p + trans`.
///
/// # Математика / Math
/// `MATH.md` §7: поворот — единичный кватернион Гамильтона; композиция
/// нормируется после шага, уравнение нормировки не вводится (D-015).
/// `MATH.md` §7: the rotation is a unit Hamilton quaternion; composition is
/// normalised after the step, no normalisation equation is added (D-015).
///
/// # Единицы / Units
/// `trans` — внутренние безразмерные единицы длины; поворот безразмерный.
/// `trans` is in internal dimensionless length units; the rotation is dimensionless.
///
/// # Ошибки / Errors
/// Паник нет; вырожденный кватернион нормируется в единичный.
/// No panics; a degenerate quaternion is normalised to the identity.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Transform3 {
    /// Поворот. / The rotation.
    pub rot: Quat,
    /// Перенос. / The translation.
    pub trans: Vec3,
}

impl Transform3 {
    /// Тождественное преобразование: единичный поворот без переноса.
    /// The identity transform: a unit rotation with no translation.
    #[inline]
    pub fn identity() -> Self {
        Self {
            rot: Quat::identity(),
            trans: Vec3 {
                x: 0.0,
                y: 0.0,
                z: 0.0,
            },
        }
    }

    /// Преобразование по повороту и переносу.
    /// A transform from a rotation and a translation.
    #[inline]
    pub fn from_rotation_translation(rot: Quat, trans: Vec3) -> Self {
        Self { rot, trans }
    }

    /// Применяет к точке: `rot·p + trans`.
    /// Applies to a point: `rot·p + trans`.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn apply_point(&self, p: Vec3) -> Vec3 {
        self.rot.rotate(p) + self.trans
    }

    /// Применяет к направлению: только поворот, перенос не влияет.
    /// Applies to a direction: rotation only, translation has no effect.
    pub fn apply_dir(&self, d: Vec3) -> Vec3 {
        self.rot.rotate(d)
    }

    /// Обратное преобразование: `q⁻¹ = conj(q)` для единичного кватерниона,
    /// `t⁻¹ = −q⁻¹·t`.
    /// Inverse transform: `q⁻¹ = conj(q)` for a unit quaternion, `t⁻¹ = −q⁻¹·t`.
    pub fn inverse(&self) -> Self {
        let q = self.rot.normalize();
        let inv = Quat {
            w: q.w,
            x: -q.x,
            y: -q.y,
            z: -q.z,
        };
        Self {
            rot: inv,
            trans: inv.rotate(-self.trans),
        }
    }

    /// Композиция `self ∘ o`: сначала `o`, затем `self`.
    /// Composition `self ∘ o`: first `o`, then `self`.
    ///
    /// # Математика / Math
    /// `MATH.md` §7: произведение кватернионов с нормировкой после шага.
    /// `MATH.md` §7: quaternion product with normalisation after the step.
    pub fn compose(&self, o: &Self) -> Self {
        Self {
            rot: (self.rot * o.rot).normalize(),
            trans: self.rot.rotate(o.trans) + self.trans,
        }
    }

    /// Определитель линейной части (матрицы поворота).
    /// The determinant of the linear part (the rotation matrix).
    ///
    /// # Математика / Math
    /// `MATH.md` §8: знак определителя отличает собственный поворот (`+1`) от
    /// зеркального отражения (`−1`); перенос на определитель не влияет.
    /// `MATH.md` §8: the determinant sign separates a proper rotation (`+1`) from a
    /// mirror reflection (`−1`); the translation does not affect it.
    ///
    /// # Единицы / Units
    /// Безразмерный определитель. / A dimensionless determinant.
    ///
    /// # Ошибки / Errors
    /// Паник нет; вырожденный кватернион нормируется в единичный.
    /// No panics; a degenerate quaternion normalizes to the identity.
    pub fn determinant(&self) -> f64 {
        self.rot.to_matrix().det()
    }
}

#[cfg(test)]
mod tests {
    use super::Transform3;
    use crate::transform::quaternion::Quat;
    use crate::vector::vec3::Vec3;
    use core::f64::consts::PI;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn close_vec(a: Vec3, b: Vec3) -> bool {
        close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z)
    }

    fn sample() -> Transform3 {
        Transform3 {
            rot: Quat::from_axis_angle(
                Vec3 {
                    x: 0.0,
                    y: 0.0,
                    z: 1.0,
                },
                PI / 2.0,
            ),
            trans: Vec3 {
                x: 1.0,
                y: 2.0,
                z: -3.0,
            },
        }
    }

    #[test]
    fn transform3_default_is_identity() {
        let t = Transform3::default();
        assert_eq!(t.rot, Quat::identity());
        assert_eq!(t.trans, Vec3::default());
        let p = Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        };
        assert!(close_vec(t.apply_point(p), p));
    }

    #[test]
    fn transform3_apply_point_rotates_then_translates() {
        let t = sample();
        let got = t.apply_point(Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        });
        assert!(close_vec(
            got,
            Vec3 {
                x: 1.0,
                y: 3.0,
                z: -3.0
            }
        ));
    }

    #[test]
    fn transform3_apply_dir_ignores_translation() {
        let t = sample();
        let got = t.apply_dir(Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        });
        assert!(close_vec(
            got,
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn transform3_apply_dir_preserves_norm() {
        let t = sample();
        let d = Vec3 {
            x: 2.0,
            y: -3.0,
            z: 6.0,
        };
        assert!(close(t.apply_dir(d).norm(), d.norm()));
    }

    #[test]
    fn transform3_inverse_undoes_point_mapping() {
        let t = sample();
        let p = Vec3 {
            x: -4.0,
            y: 0.5,
            z: 2.0,
        };
        let back = t.inverse().apply_point(t.apply_point(p));
        assert!(close_vec(back, p));
    }

    #[test]
    fn transform3_compose_matches_sequential_application() {
        let a = sample();
        let b = Transform3 {
            rot: Quat::from_axis_angle(
                Vec3 {
                    x: 1.0,
                    y: 0.0,
                    z: 0.0,
                },
                0.6,
            ),
            trans: Vec3 {
                x: -1.0,
                y: 0.0,
                z: 4.0,
            },
        };
        let p = Vec3 {
            x: 0.25,
            y: -1.5,
            z: 2.0,
        };
        let seq = a.apply_point(b.apply_point(p));
        let comp = a.compose(&b).apply_point(p);
        assert!(close_vec(comp, seq));
    }

    #[test]
    fn transform3_compose_with_inverse_is_identity() {
        let t = sample();
        let id = t.compose(&t.inverse());
        let p = Vec3 {
            x: 3.0,
            y: -2.0,
            z: 1.0,
        };
        assert!(close_vec(id.apply_point(p), p));
    }

    #[test]
    fn transform3_inverse_normalizes_degenerate_rotation() {
        let t = Transform3 {
            rot: Quat {
                w: 0.0,
                x: 0.0,
                y: 0.0,
                z: 0.0,
            },
            trans: Vec3 {
                x: 1.0,
                y: 1.0,
                z: 1.0,
            },
        };
        let inv = t.inverse();
        assert_eq!(inv.rot, Quat::identity());
        assert!(close_vec(
            inv.trans,
            Vec3 {
                x: -1.0,
                y: -1.0,
                z: -1.0
            }
        ));
    }
}
