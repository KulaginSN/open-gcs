// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-geometry (уровень 2)
// Файл   : src/d3/frame.rs
// Назначение: локальная система координат — перенос и поворот в касательном пространстве.
// Purpose   : a local coordinate frame — translation and rotation in the tangent space.
//
// Математика: MATH.md §2 (Frame3: t 3 + so3 3 → 6 DOF), §7 (SO(3)/SE(3),
//             exp_so3/log_so3, нормализация после шага)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use crate::bbox::BBox;
use crate::entity::{Entity, EntityKind};
use core::any::Any;
use ogcs_math::{exp_so3, log_so3, Transform3, Vec3};

/// Читает параметр; вне границ — ноль. / Reads a parameter; zero out of range.
#[inline]
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Записывает параметр; вне границ — нет действия.
/// Writes a parameter; out of range is a no-op.
#[inline]
fn put(p: &mut [f64], i: usize, v: f64) {
    if let Some(slot) = p.get_mut(i) {
        *slot = v;
    }
}

/// Локальная система координат: параметры `tx, ty, tz, ωx, ωy, ωz`.
/// A local coordinate frame: parameters `tx, ty, tz, ωx, ωy, ωz`.
///
/// # Математика / Math
/// `MATH.md` §2: `Frame3 | t 3 + so3 3 | 6 DOF`; `MATH.md` §7: поворот хранится
/// вектором касательного пространства `ω`, отображение — `exp_so3(ω)`,
/// приращение — `q ← normalize(exp_so3(δω) ⊗ q)`, нормализация после шага (D-015).
/// `MATH.md` §2: `Frame3 | t 3 + so3 3 | 6 DOF`; `MATH.md` §7: the rotation is
/// stored as a tangent vector `ω`, mapped by `exp_so3(ω)`; increments use
/// `q ← normalize(exp_so3(δω) ⊗ q)` with normalization after the step (D-015).
///
/// # Единицы / Units
/// Перенос — безразмерные внутренние единицы длины; поворот — радианы.
/// Translation in dimensionless internal length units; rotation in radians.
///
/// # Вырождения / Degeneracies
/// Неконечный вектор поворота: `get` даёт тождественный поворот,
/// `apply_tangent_delta` и `normalize` не изменяют параметры.
/// A non-finite rotation vector: `get` yields the identity rotation,
/// `apply_tangent_delta` and `normalize` leave the parameters unchanged.
///
/// # Ошибки / Errors
/// Паник нет. / No panics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Frame3;

impl Frame3 {
    /// Индекс `tx`. / Index of `tx`.
    const TX: usize = 0;
    /// Индекс `ty`. / Index of `ty`.
    const TY: usize = 1;
    /// Индекс `tz`. / Index of `tz`.
    const TZ: usize = 2;
    /// Индекс `ωx`. / Index of `ωx`.
    const WX: usize = 3;
    /// Индекс `ωy`. / Index of `ωy`.
    const WY: usize = 4;
    /// Индекс `ωz`. / Index of `ωz`.
    const WZ: usize = 5;

    /// Вектор поворота из параметров. / The rotation vector from parameters.
    fn omega(p: &[f64]) -> Vec3 {
        Vec3 {
            x: at(p, Self::WX),
            y: at(p, Self::WY),
            z: at(p, Self::WZ),
        }
    }

    /// Конечные ли компоненты вектора. / Whether the vector components are finite.
    fn finite(v: Vec3) -> bool {
        v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
    }

    /// Преобразование фрейма: перенос и поворот из касательного вектора.
    /// The frame transform: translation and rotation from the tangent vector.
    ///
    /// # Математика / Math
    /// `MATH.md` §7: `exp_so3(ω)`; неконечный `ω` даёт тождественный поворот.
    /// `MATH.md` §7: `exp_so3(ω)`; a non-finite `ω` gives the identity rotation.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    pub fn get(p: &[f64]) -> Transform3 {
        let trans = Vec3 {
            x: at(p, Self::TX),
            y: at(p, Self::TY),
            z: at(p, Self::TZ),
        };
        let w = Self::omega(p);
        let rot = if Self::finite(w) {
            exp_so3(w)
        } else {
            ogcs_math::Quat::identity()
        };
        Transform3 { rot, trans }
    }

    /// Применяет приращение в касательном пространстве: `t += δt`,
    /// `q ← normalize(exp_so3(δω) ⊗ q)`, результат возвращается в `ω`.
    /// Applies a tangent-space increment: `t += δt`,
    /// `q ← normalize(exp_so3(δω) ⊗ q)`, the result is mapped back to `ω`.
    ///
    /// # Математика / Math
    /// `MATH.md` §7: обновление поворота локальным приращением; нормализация
    /// после шага решает дрейф; `log_so3` возвращает поворот в главную область.
    /// `MATH.md` §7: rotation update by a local increment; normalization after the
    /// step addresses drift; `log_so3` returns the rotation to the principal range.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    ///
    /// # Вырождения / Degeneracies
    /// Неконечное приращение не применяется. / A non-finite increment is ignored.
    pub fn apply_tangent_delta(p: &mut [f64], dxi: &[f64; 6]) {
        for &v in dxi.iter() {
            if !v.is_finite() {
                return;
            }
        }
        for i in 0..3 {
            let di = dxi.get(i).copied().unwrap_or(0.0);
            if let Some(slot) = p.get_mut(i) {
                *slot += di;
            }
        }
        let w = Self::omega(p);
        if !Self::finite(w) {
            return;
        }
        let q = exp_so3(w);
        let dw = Vec3 {
            x: dxi.get(Self::WX).copied().unwrap_or(0.0),
            y: dxi.get(Self::WY).copied().unwrap_or(0.0),
            z: dxi.get(Self::WZ).copied().unwrap_or(0.0),
        };
        let dq = exp_so3(dw);
        let qn = (dq * q).normalize();
        let w2 = log_so3(qn);
        put(p, Self::WX, w2.x);
        put(p, Self::WY, w2.y);
        put(p, Self::WZ, w2.z);
    }
}

impl Entity for Frame3 {
    fn kind(&self) -> EntityKind {
        EntityKind::Frame3
    }

    fn param_count(&self) -> usize {
        6
    }

    fn dof(&self) -> usize {
        6
    }

    fn internal_residuals(&self, _p: &[f64], _r: &mut [f64]) -> usize {
        0
    }

    /// Поворот возвращается в главную область через `log_so3(exp_so3(ω))`.
    /// The rotation is brought back to the principal range via `log_so3(exp_so3(ω))`.
    ///
    /// # Математика / Math
    /// `MATH.md` §7: нормализация после шага; идемпотентна на главной области.
    /// `MATH.md` §7: normalization after the step; idempotent on the principal range.
    fn normalize(&self, p: &mut [f64]) {
        let w = Self::omega(p);
        if !Self::finite(w) {
            return;
        }
        let w2 = log_so3(exp_so3(w));
        put(p, Self::WX, w2.x);
        put(p, Self::WY, w2.y);
        put(p, Self::WZ, w2.z);
    }

    /// Габариты начала фрейма. / Bounds of the frame origin.
    fn bbox(&self, p: &[f64]) -> BBox {
        let c = Vec3 {
            x: at(p, Self::TX),
            y: at(p, Self::TY),
            z: at(p, Self::TZ),
        };
        BBox { min: c, max: c }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::Frame3;
    use crate::entity::{Entity, EntityKind};
    use core::f64::consts::{FRAC_PI_2, PI};
    use ogcs_core::TAU_RELATIVE;
    use ogcs_math::Vec3;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn close_vec(a: Vec3, b: Vec3) -> bool {
        close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z)
    }

    #[test]
    fn frame3_param_count_and_dof_match_math_table() {
        assert_eq!(Frame3.param_count(), 6);
        assert_eq!(Frame3.dof(), 6);
        assert_eq!(Frame3.kind(), EntityKind::Frame3);
    }

    #[test]
    fn frame3_get_of_zero_params_is_identity() {
        let t = Frame3::get(&[0.0; 6]);
        let v = Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        };
        assert!(close_vec(t.apply_point(v), v));
    }

    #[test]
    fn frame3_get_applies_translation() {
        let t = Frame3::get(&[1.0, -2.0, 3.0, 0.0, 0.0, 0.0]);
        let v = t.apply_point(Vec3::default());
        assert!(close_vec(
            v,
            Vec3 {
                x: 1.0,
                y: -2.0,
                z: 3.0
            }
        ));
    }

    #[test]
    fn frame3_get_applies_rotation() {
        // Поворот на π/2 вокруг z: x → y.
        // A rotation by π/2 about z: x → y.
        let t = Frame3::get(
            &[0.0; 3]
                .iter()
                .chain([0.0, 0.0, FRAC_PI_2].iter())
                .copied()
                .collect::<Vec<_>>(),
        );
        let v = t.apply_point(Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        });
        assert!(close_vec(
            v,
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn frame3_apply_tangent_delta_translates() {
        let mut p = [0.0; 6];
        Frame3::apply_tangent_delta(&mut p, &[1.0, 2.0, 3.0, 0.0, 0.0, 0.0]);
        assert!(close(p[0], 1.0));
        assert!(close(p[1], 2.0));
        assert!(close(p[2], 3.0));
    }

    #[test]
    fn frame3_apply_tangent_delta_rotates() {
        let mut p = [0.0; 6];
        Frame3::apply_tangent_delta(
            &mut p,
            &[0.0; 3]
                .iter()
                .chain([0.0, 0.0, FRAC_PI_2].iter())
                .copied()
                .collect::<Vec<f64>>()
                .try_into()
                .unwrap_or([0.0; 6]),
        );
        let t = Frame3::get(&p);
        let v = t.apply_point(Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        });
        assert!(close_vec(
            v,
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn frame3_apply_tangent_delta_accumulates_rotation() {
        let mut p = [0.0; 6];
        let half: [f64; 6] = [0.0, 0.0, 0.0, 0.0, 0.0, FRAC_PI_2 / 2.0];
        Frame3::apply_tangent_delta(&mut p, &half);
        Frame3::apply_tangent_delta(&mut p, &half);
        let t = Frame3::get(&p);
        let v = t.apply_point(Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        });
        assert!(close_vec(
            v,
            Vec3 {
                x: 0.0,
                y: 1.0,
                z: 0.0
            }
        ));
    }

    #[test]
    fn frame3_apply_tangent_delta_ignores_non_finite() {
        let mut p = [0.0; 6];
        Frame3::apply_tangent_delta(&mut p, &[f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!(close(p[0], 0.0));
    }

    #[test]
    fn frame3_has_no_internal_residuals() {
        let mut r = [7.0; 1];
        assert_eq!(Frame3.internal_residuals(&[0.0; 6], &mut r), 0);
        assert!(close(r[0], 7.0));
    }

    #[test]
    fn frame3_normalize_wraps_large_rotation() {
        let mut p = [0.0, 0.0, 0.0, 0.0, 0.0, 3.0 * PI];
        let before = Frame3::get(&p);
        Frame3.normalize(&mut p);
        let after = Frame3::get(&p);
        let v = Vec3 {
            x: 1.0,
            y: 2.0,
            z: 3.0,
        };
        assert!(close_vec(before.apply_point(v), after.apply_point(v)));
        let w = Vec3 {
            x: p[3],
            y: p[4],
            z: p[5],
        };
        assert!(w.norm() <= PI + 1.0e-9);
    }

    #[test]
    fn frame3_normalize_is_idempotent() {
        let mut p = [1.0, 2.0, 3.0, 0.4, -0.7, 5.0];
        Frame3.normalize(&mut p);
        let once = p;
        Frame3.normalize(&mut p);
        assert_eq!(p, once);
    }

    #[test]
    fn frame3_normalize_ignores_non_finite() {
        let mut p = [0.0, 0.0, 0.0, f64::NAN, 0.0, 0.0];
        Frame3.normalize(&mut p);
        assert!(p[3].is_nan());
    }

    #[test]
    fn frame3_bbox_is_origin_point() {
        let b = Frame3.bbox(&[4.0, 5.0, -6.0, 0.0, 0.0, 0.0]);
        assert!(close(b.min.x, 4.0));
        assert!(close(b.max.z, -6.0));
        assert!(close(b.diagonal(), 0.0));
    }

    #[test]
    fn frame3_as_any_downcasts() {
        let e: &dyn Entity = &Frame3;
        assert!(e.as_any().downcast_ref::<Frame3>().is_some());
    }
}
