// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d3/plane_align.rs
// Назначение: совмещение плоскостей (две ветви по знаку нормали).
// Purpose   : plane alignment (two branches by the normal sign).
//
// Математика: MATH.md §15 (совмещение осей/нормалей), §5 (Coplanar), §7 (кватернионы)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{Error, Result, SmallVec};
use ogcs_math::{Transform3, Vec3};

use crate::axis_align::rotation_between;
use crate::frame_from_points::{finite3, make_transform, mul3, quat_rotate, sub3};

/// Плоскость: опорная точка и нормаль. / Plane: base point and normal.
///
/// # Математика / Math
/// `MATH.md` §2: Plane3 — origin 3 + normal 2, два калибровочных сдвига в плоскости.
/// `MATH.md` §2: Plane3 — origin 3 + normal 2, two gauge shifts inside the plane.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
#[derive(Clone, Copy, Debug)]
pub struct PlaneData {
    /// Опорная точка. / Base point.
    pub origin: Vec3,
    /// Нормаль. / Normal.
    pub normal: Vec3,
}

/// Совместить плоскость `a` с плоскостью `b`: две ветви.
/// Align plane `a` with plane `b`: two branches.
///
/// # Математика / Math
/// `MATH.md` §15: поворот нормали `n̂_a → ±n̂_b` (две ветви), перенос
/// `t = o_b − R·o_a` делает опорные точки совпадающими (§5 Coplanar).
/// `MATH.md` §15: rotate the normal `n̂_a → ±n̂_b` (two branches); the translation
/// `t = o_b − R·o_a` makes the base points coincide (§5 Coplanar).
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — неконечные данные или нулевая нормаль.
/// `InvalidModel` — non-finite data or a zero normal.
pub fn align_planes(a: PlaneData, b: PlaneData) -> Result<SmallVec<Transform3, 2>> {
    if !finite3(a.origin) || !finite3(a.normal) || !finite3(b.origin) || !finite3(b.normal) {
        return Err(Error::InvalidModel("analytic: non-finite plane data"));
    }
    let mut out: SmallVec<Transform3, 2> = SmallVec::new();
    for sign in [1.0f64, -1.0f64] {
        let target = mul3(b.normal, sign);
        let q = rotation_between(a.normal, target)?;
        let t = sub3(b.origin, quat_rotate(q, a.origin));
        out.push(make_transform(q, t));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame_from_points::{norm3, v3};

    #[test]
    fn two_branches_are_produced() {
        let a = PlaneData {
            origin: v3(0.0, 0.0, 0.0),
            normal: v3(0.0, 0.0, 1.0),
        };
        let b = PlaneData {
            origin: v3(1.0, 2.0, 3.0),
            normal: v3(0.0, 1.0, 0.0),
        };
        let r = align_planes(a, b).unwrap();
        assert_eq!(r.len(), 2);
    }

    #[test]
    fn rotation_aligns_normal() {
        let a = v3(0.0, 0.0, 1.0);
        let b = v3(1.0, 0.0, 0.0);
        let q = rotation_between(a, b).unwrap();
        let r = quat_rotate(q, a);
        assert!(norm3(sub3(r, b)) < 1e-9);
    }

    #[test]
    fn zero_normal_is_error() {
        let a = PlaneData {
            origin: v3(0.0, 0.0, 0.0),
            normal: v3(0.0, 0.0, 0.0),
        };
        let b = PlaneData {
            origin: v3(0.0, 0.0, 0.0),
            normal: v3(0.0, 0.0, 1.0),
        };
        assert!(align_planes(a, b).is_err());
    }
}
