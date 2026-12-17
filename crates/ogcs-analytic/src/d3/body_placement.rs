// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d3/body_placement.rs
// Назначение: размещение тела по типовым сопряжениям (до четырёх ветвей).
// Purpose   : body placement from typical mates (up to four branches).
//
// Математика: MATH.md §5 (Insert/Revolute, Coplanar, Coaxial), §15 (совмещение осей),
//             §16 (ветви), §1 (допуски)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение (D-018, Q-001): `MateSpec` непрозрачен в контракте; принято минимально
// работоспособное определение — необязательные пары «точка/ось/плоскость» и флаг
// разворота. Это покрывает Insert/Revolute (точка + ось) и Coplanar (плоскости).
// Assumption (D-018, Q-001): `MateSpec` is opaque in the contract; the minimal
// workable definition uses optional point/axis/plane pairs and a flip flag, which
// covers Insert/Revolute (point + axis) and Coplanar (planes).

use ogcs_core::{Result, SmallVec};
use ogcs_math::{Transform3, Vec3};

use crate::axis_align::{directions_match, rotation_between, shift};
use crate::frame_from_points::{
    finite3, make_transform, mul3, norm3, quat_rotate, sub3,
};
use crate::plane_align::PlaneData;
use crate::point_two_distances::{lin_eps, scale_of, TAU_ANGULAR};
use crate::AxisData;

/// Сопряжение: что совмещается. / Mate: what is aligned.
///
/// # Математика / Math
/// `MATH.md` §5: Insert/Revolute — совпадение опорных точек (3) + оси (2);
/// Coplanar — плоскости (3).
/// `MATH.md` §5: Insert/Revolute — base point coincidence (3) plus axes (2);
/// Coplanar — planes (3).
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
#[derive(Clone, Copy, Debug)]
pub struct MateSpec {
    /// Пара совпадающих точек (тело, цель). / Coincident point pair (body, target).
    pub point: Option<(Vec3, Vec3)>,
    /// Пара осей (тело, цель). / Axis pair (body, target).
    pub axes: Option<(AxisData, AxisData)>,
    /// Пара плоскостей (тело, цель). / Plane pair (body, target).
    pub planes: Option<(PlaneData, PlaneData)>,
    /// Разворот оси на 180°. / Flip the axis by 180°.
    pub flip: bool,
}

/// Разместить тело по сопряжениям. / Place a body from mates.
///
/// # Математика / Math
/// `MATH.md` §15: поворот из совмещения осей/нормалей (две ветви по знаку),
/// перенос из совпадения опорных точек; ветви проверяются по всем сопряжениям.
/// `MATH.md` §15: rotation from axis/normal alignment (two sign branches),
/// translation from base point coincidence; branches are verified against all mates.
///
/// # Единицы / Units
/// Безразмерные; допуски `τ_lin·s`, `τ_ang`. / Dimensionless; tolerances as above.
///
/// # Ошибки / Errors
/// `InvalidModel` — нулевые направления в осях. Пустой набор означает, что ни одна
/// ветвь не удовлетворяет всем сопряжениям.
/// `InvalidModel` — zero axis directions. An empty set means no branch satisfies
/// all mates.
pub fn place_body(
    mates: &[MateSpec],
    current: &Transform3,
) -> Result<SmallVec<Transform3, 4>> {
    let mut out: SmallVec<Transform3, 4> = SmallVec::new();
    if mates.is_empty() {
        out.push(current.clone());
        return Ok(out);
    }
    let s = mates_scale(mates);
    let eps = lin_eps(s).max(TAU_ANGULAR);

    let mut rots: SmallVec<[f64; 4], 2> = SmallVec::new();
    for m in mates {
        if let Some((a, b)) = &m.axes {
            let target = if m.flip { mul3(b.dir, -1.0) } else { b.dir };
            rots.push(rotation_between(a.dir, target)?);
            rots.push(rotation_between(a.dir, mul3(target, -1.0))?);
            break;
        }
        if let Some((a, b)) = &m.planes {
            rots.push(rotation_between(a.normal, b.normal)?);
            rots.push(rotation_between(a.normal, mul3(b.normal, -1.0))?);
            break;
        }
    }
    if rots.is_empty() {
        rots.push([1.0, 0.0, 0.0, 0.0]);
    }

    for q in rots.iter() {
        let q = *q;
        let t = match translation_for(mates, q) {
            Some(t) => t,
            None => {
                if out.len() < 4 {
                    out.push(current.clone());
                }
                continue;
            }
        };
        if !mates_satisfied(mates, q, t, eps) {
            continue;
        }
        if out.len() < 4 {
            out.push(make_transform(q, t));
        }
    }
    Ok(out)
}

/// Перенос из первого сопряжения, задающего точку.
/// Translation from the first mate that fixes a point.
fn translation_for(mates: &[MateSpec], q: [f64; 4]) -> Option<Vec3> {
    for m in mates {
        if let Some((a, b)) = &m.point {
            return Some(sub3(*b, quat_rotate(q, *a)));
        }
    }
    for m in mates {
        if let Some((a, b)) = &m.axes {
            return Some(sub3(b.origin, quat_rotate(q, a.origin)));
        }
    }
    for m in mates {
        if let Some((a, b)) = &m.planes {
            return Some(sub3(b.origin, quat_rotate(q, a.origin)));
        }
    }
    None
}

/// Проверка всех сопряжений для кандидата. / Verification of all mates for a candidate.
fn mates_satisfied(mates: &[MateSpec], q: [f64; 4], t: Vec3, eps: f64) -> bool {
    for m in mates {
        if let Some((a, b)) = &m.point {
            let pa = shift(quat_rotate(q, *a), t);
            if !finite3(pa) || norm3(sub3(pa, *b)) > eps {
                return false;
            }
        }
        if let Some((a, b)) = &m.axes {
            let da = quat_rotate(q, a.dir);
            let target = if m.flip { mul3(b.dir, -1.0) } else { b.dir };
            if !directions_match(da, target, eps) {
                return false;
            }
        }
        if let Some((a, b)) = &m.planes {
            let na = quat_rotate(q, a.normal);
            let ok = directions_match(na, b.normal, eps)
                || directions_match(na, mul3(b.normal, -1.0), eps);
            if !ok {
                return false;
            }
        }
    }
    true
}

/// Характерный масштаб сопряжений. / Characteristic scale of the mates.
fn mates_scale(mates: &[MateSpec]) -> f64 {
    let mut vals: SmallVec<f64, 32> = SmallVec::new();
    for m in mates {
        if let Some((a, b)) = &m.point {
            vals.push(a.x);
            vals.push(a.y);
            vals.push(a.z);
            vals.push(b.x);
            vals.push(b.y);
            vals.push(b.z);
        }
        if let Some((a, b)) = &m.axes {
            vals.push(a.origin.x);
            vals.push(b.origin.x);
            vals.push(norm3(a.dir));
            vals.push(norm3(b.dir));
        }
        if let Some((a, b)) = &m.planes {
            vals.push(a.origin.x);
            vals.push(b.origin.x);
            vals.push(norm3(a.normal));
            vals.push(norm3(b.normal));
        }
    }
    scale_of(&vals)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame_from_points::{identity_transform, v3};

    fn axis(o: Vec3, d: Vec3) -> AxisData {
        AxisData { origin: o, dir: d }
    }

    #[test]
    fn empty_mates_keep_current_placement() {
        let cur = identity_transform();
        let r = place_body(&[], &cur).unwrap();
        assert_eq!(r.len(), 1);
    }

    #[test]
    fn coaxial_mate_produces_candidates() {
        let m = MateSpec {
            point: Some((v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0))),
            axes: Some((
                axis(v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)),
                axis(v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)),
            )),
            planes: None,
            flip: false,
        };
        let r = place_body(&[m], &identity_transform()).unwrap();
        assert!(!r.is_empty());
        assert!(r.len() <= 4);
    }

    #[test]
    fn contradictory_mates_give_no_placement() {
        let m1 = MateSpec {
            point: Some((v3(0.0, 0.0, 0.0), v3(0.0, 0.0, 0.0))),
            axes: None,
            planes: None,
            flip: false,
        };
        let m2 = MateSpec {
            point: Some((v3(0.0, 0.0, 0.0), v3(10.0, 0.0, 0.0))),
            axes: None,
            planes: None,
            flip: false,
        };
        let r = place_body(&[m1, m2], &identity_transform()).unwrap();
        assert!(r.is_empty());
    }
}
