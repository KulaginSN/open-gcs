// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d3/axis_align.rs
// Назначение: совмещение осей поворотом и переносом, вариант flip.
// Purpose   : axis alignment by rotation and translation, with the flip variant.
//
// Математика: MATH.md §15 (совмещение осей), §7 (кватернион из оси и угла),
//             §5 (устойчивый базис при почти параллельных осях)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)

use ogcs_core::{Error, Result};
use ogcs_math::{Transform3, Vec3};

use crate::frame_from_points::{
    add3, complement_basis, cross3, dot3, finite3, make_transform, mul3, norm3,
    quat_from_axis_angle, sub3, unit3, v3,
};
use crate::point_two_distances::{lin_eps, scale_of, TAU_ANGULAR};

/// Ось: опорная точка и направление. / Axis: base point and direction.
///
/// # Математика / Math
/// `MATH.md` §2: Axis/Line3 — origin 3 + dir 2, калибровочное скольжение вдоль оси.
/// `MATH.md` §2: Axis/Line3 — origin 3 + dir 2, gauge sliding along the axis.
///
/// # Единицы / Units
/// Безразмерные; направление нормируется внутри. / Dimensionless; direction normalized inside.
#[derive(Clone, Copy, Debug)]
pub struct AxisData {
    /// Опорная точка. / Base point.
    pub origin: Vec3,
    /// Направление. / Direction.
    pub dir: Vec3,
}

/// Совместить ось `a` с осью `b`. / Align axis `a` with axis `b`.
///
/// # Математика / Math
/// `MATH.md` §15: `ось = â × b̂`, `угол = atan2(|â×b̂|, â·b̂)`, `q = from_axis_angle`;
/// при `flip` целевое направление `−b̂`. Перенос: `t = o_b − R·o_a`.
/// `MATH.md` §15: same formulas; with `flip` the target direction is `−b̂`.
/// Translation: `t = o_b − R·o_a`.
///
/// # Единицы / Units
/// Углы в радианах; допуск `τ_ang`. / Angles in radians; tolerance `τ_ang`.
///
/// # Ошибки / Errors
/// `InvalidModel` — неконечные данные или нулевое направление.
/// `InvalidModel` — non-finite data or a zero direction.
///
/// # Вырождения / Degeneracies
/// Почти параллельные оси: при `â·b̂ > 0` — единичный поворот, иначе разворот на π
/// вокруг устойчивой перпендикулярной оси (`MATH.md` §5).
/// Nearly parallel axes: identity when `â·b̂ > 0`, otherwise a π turn about a stable
/// perpendicular axis (`MATH.md` §5).
pub fn align_axes(a: AxisData, b: AxisData, flip: bool) -> Result<Transform3> {
    if !finite3(a.origin) || !finite3(a.dir) || !finite3(b.origin) || !finite3(b.dir) {
        return Err(Error::InvalidModel("analytic: non-finite axis data"));
    }
    let target = if flip { mul3(b.dir, -1.0) } else { b.dir };
    let q = rotation_between(a.dir, target)?;
    let rotated = crate::frame_from_points::quat_rotate(q, a.origin);
    let t = sub3(b.origin, rotated);
    Ok(make_transform(q, t))
}

/// Кватернион поворота `â → b̂`. / Rotation quaternion taking `â` to `b̂`.
///
/// # Математика / Math
/// `MATH.md` §15: `atan2(|cross|, dot)` — устойчиво у 0 и π (§3).
pub(crate) fn rotation_between(from: Vec3, to: Vec3) -> Result<[f64; 4]> {
    let ua = unit3(from).ok_or(Error::InvalidModel("analytic: zero axis direction"))?;
    let ub = unit3(to).ok_or(Error::InvalidModel("analytic: zero axis direction"))?;
    let k = cross3(ua, ub);
    let c = norm3(k);
    let d = dot3(ua, ub);
    let s = scale_of(&[c, d]);
    let eps = lin_eps(s).max(TAU_ANGULAR);
    if c <= eps {
        if d >= 0.0 {
            return Ok([1.0, 0.0, 0.0, 0.0]);
        }
        let (e1, _) = complement_basis(ua);
        return Ok(quat_from_axis_angle(e1, core::f64::consts::PI));
    }
    let angle = c.atan2(d);
    Ok(quat_from_axis_angle(k, angle))
}

/// Проверка выравнивания направлений (для размещения тела).
/// Direction alignment check (for body placement).
pub(crate) fn directions_match(a: Vec3, b: Vec3, eps: f64) -> bool {
    let ua = match unit3(a) {
        Some(u) => u,
        None => return false,
    };
    let ub = match unit3(b) {
        Some(u) => u,
        None => return false,
    };
    norm3(cross3(ua, ub)) <= eps.max(TAU_ANGULAR) && dot3(ua, ub) > 0.0
}

/// Нулевой вектор (служебный). / Zero vector (internal).
pub(crate) fn zero3() -> Vec3 {
    v3(0.0, 0.0, 0.0)
}

/// Сдвиг точки (служебный). / Point shift (internal).
pub(crate) fn shift(p: Vec3, d: Vec3) -> Vec3 {
    add3(p, d)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame_from_points::{quat_rotate, v3};

    fn axis(o: Vec3, d: Vec3) -> AxisData {
        AxisData { origin: o, dir: d }
    }

    #[test]
    fn rotation_maps_direction_onto_target() {
        let a = axis(v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0));
        let b = axis(v3(0.0, 0.0, 0.0), v3(0.0, 1.0, 0.0));
        assert!(align_axes(a, b, false).is_ok());
        let q = rotation_between(a.dir, b.dir).unwrap();
        let r = quat_rotate(q, a.dir);
        assert!(norm3(sub3(r, b.dir)) < 1e-9);
    }

    #[test]
    fn flip_reverses_target() {
        let a = v3(1.0, 0.0, 0.0);
        let b = v3(1.0, 0.0, 0.0);
        let q = rotation_between(a, mul3(b, -1.0)).unwrap();
        let r = quat_rotate(q, a);
        assert!(norm3(sub3(r, mul3(b, -1.0))) < 1e-9);
    }

    #[test]
    fn antiparallel_axes_use_pi_turn() {
        let q = rotation_between(v3(0.0, 0.0, 1.0), v3(0.0, 0.0, -1.0)).unwrap();
        let r = quat_rotate(q, v3(0.0, 0.0, 1.0));
        assert!(norm3(sub3(r, v3(0.0, 0.0, -1.0))) < 1e-9);
    }

    #[test]
    fn zero_direction_is_error() {
        assert!(rotation_between(v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)).is_err());
    }
}
