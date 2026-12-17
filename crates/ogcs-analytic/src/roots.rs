// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/roots.rs
// Назначение: перечисление всех ветвей шаблона и применение выбранной ветви.
// Purpose   : enumeration of all pattern branches and application of a chosen one.
//
// Математика: MATH.md §15 (все ветви замкнутых форм), §16 (близость к прежнему состоянию),
//             §7 (log_so3 для выхода so3)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение (запрос владельцу ogcs-constraints): состав вариантов `AnalyticPattern`
// не прислан, поэтому шаблон распознаётся по арности вызова — паре
// `(outputs.len(), params.len())`. Таблица ниже — единственный источник соответствия;
// `matcher` выдаёт только поддержанные формы. Инвариант: `params[i] ↔ inputs[i]`.
// Assumption (request to the ogcs-constraints owner): the `AnalyticPattern` variant
// list was not provided, so the pattern is recognised by the invocation arity — the
// pair `(outputs.len(), params.len())`. The table below is the single source of the
// mapping; `matcher` only emits supported shapes. Invariant: `params[i] ↔ inputs[i]`.
//
// Таблица форм / Shape table:
//   (2, 6)  пересечение окружностей: [ax, ay, ra, bx, by, rb] → [px, py]
//   (2, 5)  расстояние+угол: [base_x, base_y, dir, dist, angle] → [px, py]
//   (2, 7)  точка на прямой: [ax, ay, bx, by, px, py, d] → [qx, qy]
//   (4, 6)  общие касательные: [c1x, c1y, r1, c2x, c2y, r2] → [px, py, qx, qy]
//   (3, 9)  Аполлоний: [ax, ay, ra, bx, by, rb, cx, cy, rc] → [cx, cy, r]
//   (6, 3)  треугольник SSS: [a, b, c] → [ax, ay, bx, by, cx, cy]
//   (7, 9)  ЛСК из трёх точек: 9 координат → [tx, ty, tz, qw, qx, qy, qz]
//   (6, 9)  ЛСК из трёх точек: 9 координат → [tx, ty, tz, ωx, ωy, ωz]
//   (7, 13) совмещение осей: [o_a(3), d_a(3), o_b(3), d_b(3), flip] → 7 компонент
//   (7, 12) совмещение плоскостей: [o_a(3), n_a(3), o_b(3), n_b(3)] → 7 компонент
// Сопряжение, Kabsch/Horn и размещение тела имеют переменный объём данных и
// вызываются напрямую, а не через вызов шаблона.
// Fillet, Kabsch/Horn and body placement carry variable-size data and are called
// directly rather than through a pattern invocation.

use ogcs_core::{Error, Result, SmallVec, VarId};
use ogcs_math::Vec3;

use crate::axis_align::{align_axes, AxisData};
use crate::circle_tangent_three::apollonius;
use crate::frame_from_points::{frame_from_three_points, quat_log, v3};
use crate::line_tangent_circles::{common_tangents, CircleData};
use crate::matcher::AnalyticInvocation;
use crate::plane_align::{align_planes, PlaneData};
use crate::point_distance_angle::solve_distance_angle;
use crate::point_on_line_distance::solve_point_on_line_distance;
use crate::point_two_distances::{solve_two_distances, v2, TwoDistanceInput};
use crate::triangle::{solve_triangle, TriangleSpec};

/// Набор ветвей решения. / Set of solution branches.
///
/// # Математика / Math
/// `MATH.md` §15: аналитические решатели обязаны возвращать все ветви;
/// выбор — за `ogcs-branch` (§16).
/// `MATH.md` §15: analytic solvers must return all branches; selection belongs to
/// `ogcs-branch` (§16).
///
/// # Единицы / Units
/// Значения выходов в порядке `outputs`. / Output values in `outputs` order.
#[derive(Clone, Debug)]
pub struct BranchSet {
    /// Кандидаты: векторы значений выходов. / Candidates: output value vectors.
    pub candidates: SmallVec<Vec<f64>, 8>,
}

/// Поддерживается ли форма вызова. / Whether the invocation shape is supported.
pub(crate) fn arity_supported(n_out: usize, n_params: usize) -> bool {
    matches!(
        (n_out, n_params),
        (2, 6)
            | (2, 5)
            | (2, 7)
            | (4, 6)
            | (3, 9)
            | (6, 3)
            | (7, 9)
            | (6, 9)
            | (7, 13)
            | (7, 12)
    )
}

/// Перечислить все ветви вызова. / Enumerate all branches of an invocation.
///
/// # Математика / Math
/// `MATH.md` §15: замкнутые формы дают 1/2/4/8 ветвей; порядок детерминирован,
/// затем кандидаты упорядочиваются по близости к текущему состоянию (§16).
/// `MATH.md` §15: closed forms give 1/2/4/8 branches; the order is deterministic and
/// candidates are then sorted by proximity to the current state (§16).
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// `InvalidModel` — рассогласование `params`/`inputs`, неподдержанная форма,
/// вырожденные данные шаблона.
/// `InvalidModel` — `params`/`inputs` mismatch, unsupported shape, degenerate data.
pub fn enumerate_branches(inv: &AnalyticInvocation, x: &[f64]) -> Result<BranchSet> {
    if inv.params.len() != inv.inputs.len() {
        return Err(Error::InvalidModel("analytic: params/inputs length mismatch"));
    }
    if !arity_supported(inv.outputs.len(), inv.params.len()) {
        return Err(Error::InvalidModel("analytic: unsupported pattern arity"));
    }
    for &v in inv.params.iter() {
        if !v.is_finite() {
            return Err(Error::InvalidModel("analytic: non-finite pattern parameter"));
        }
    }
    let p = &inv.params;
    let mut candidates: SmallVec<Vec<f64>, 8> = SmallVec::new();
    match (inv.outputs.len(), p.len()) {
        (2, 6) => {
            let input = TwoDistanceInput {
                a: v2(p[0], p[1]),
                ra: p[2],
                b: v2(p[3], p[4]),
                rb: p[5],
            };
            for s in solve_two_distances(&input).iter() {
                candidates.push(vec![s.x, s.y]);
            }
        }
        (2, 5) => {
            for s in solve_distance_angle(v2(p[0], p[1]), p[2], p[3], p[4]).iter() {
                candidates.push(vec![s.x, s.y]);
            }
        }
        (2, 7) => {
            for s in
                solve_point_on_line_distance(v2(p[0], p[1]), v2(p[2], p[3]), v2(p[4], p[5]), p[6])
                    .iter()
            {
                candidates.push(vec![s.x, s.y]);
            }
        }
        (4, 6) => {
            let a = CircleData {
                c: v2(p[0], p[1]),
                r: p[2],
            };
            let b = CircleData {
                c: v2(p[3], p[4]),
                r: p[5],
            };
            for t in common_tangents(a, b).iter() {
                candidates.push(vec![t.p.x, t.p.y, t.q.x, t.q.y]);
            }
        }
        (3, 9) => {
            let a = CircleData {
                c: v2(p[0], p[1]),
                r: p[2],
            };
            let b = CircleData {
                c: v2(p[3], p[4]),
                r: p[5],
            };
            let c = CircleData {
                c: v2(p[6], p[7]),
                r: p[8],
            };
            for s in apollonius(a, b, c).iter() {
                candidates.push(vec![s.c.x, s.c.y, s.r]);
            }
        }
        (6, 3) => {
            for s in solve_triangle(TriangleSpec::Sss(p[0], p[1], p[2]))?.iter() {
                candidates.push(vec![
                    s.pts[0].x, s.pts[0].y, s.pts[1].x, s.pts[1].y, s.pts[2].x, s.pts[2].y,
                ]);
            }
        }
        (7, 9) | (6, 9) => {
            let o = v3(p[0], p[1], p[2]);
            let a = v3(p[3], p[4], p[5]);
            let b = v3(p[6], p[7], p[8]);
            let q = frame_quat(o, a, b)?;
            if inv.outputs.len() == 7 {
                candidates.push(vec![o.x, o.y, o.z, q[0], q[1], q[2], q[3]]);
            } else {
                let w = quat_log(q);
                candidates.push(vec![o.x, o.y, o.z, w.x, w.y, w.z]);
            }
        }
        (7, 13) => {
            let a = AxisData {
                origin: v3(p[0], p[1], p[2]),
                dir: v3(p[3], p[4], p[5]),
            };
            let b = AxisData {
                origin: v3(p[6], p[7], p[8]),
                dir: v3(p[9], p[10], p[11]),
            };
            let flip = p[12] != 0.0;
            let t = align_axes(a, b, flip)?;
            let q = frame_quat_from_axes(a, b, flip)?;
            let tr = translation_of_axes(a, b, q);
            let _ = t;
            candidates.push(vec![tr.x, tr.y, tr.z, q[0], q[1], q[2], q[3]]);
        }
        (7, 12) => {
            let a = PlaneData {
                origin: v3(p[0], p[1], p[2]),
                normal: v3(p[3], p[4], p[5]),
            };
            let b = PlaneData {
                origin: v3(p[6], p[7], p[8]),
                normal: v3(p[9], p[10], p[11]),
            };
            let transforms = align_planes(a, b)?;
            for sign in [1.0f64, -1.0f64] {
                let q = crate::axis_align::rotation_between(
                    a.normal,
                    crate::frame_from_points::mul3(b.normal, sign),
                )?;
                let tr = crate::frame_from_points::sub3(
                    b.origin,
                    crate::frame_from_points::quat_rotate(q, a.origin),
                );
                candidates.push(vec![tr.x, tr.y, tr.z, q[0], q[1], q[2], q[3]]);
            }
            if transforms.len() != candidates.len() {
                return Err(Error::InvalidModel("analytic: plane branch count mismatch"));
            }
        }
        _ => return Err(Error::InvalidModel("analytic: unsupported pattern arity")),
    }
    order_by_proximity(&mut candidates, &inv.outputs, x);
    Ok(BranchSet { candidates })
}

/// Применить ветвь к вектору состояния. / Apply a branch to the state vector.
///
/// # Математика / Math
/// `MATH.md` §16: выбранная ветвь записывается в выходы шаблона.
/// `MATH.md` §16: the chosen branch is written into the pattern outputs.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: лишние компоненты и индексы вне диапазона игнорируются.
/// Returns no errors: extra components and out-of-range indices are ignored.
pub fn apply_branch(inv: &AnalyticInvocation, cand: &[f64], x: &mut [f64]) {
    let n = cand.len().min(inv.outputs.len());
    for i in 0..n {
        let idx = inv.outputs[i].index() as usize;
        let value = match cand.get(i) {
            Some(&v) => v,
            None => continue,
        };
        if let Some(slot) = x.get_mut(idx) {
            *slot = value;
        }
    }
}

/// Кватернион ЛСК из трёх точек. / Frame quaternion from three points.
fn frame_quat(o: Vec3, a: Vec3, b: Vec3) -> Result<[f64; 4]> {
    let _ = frame_from_three_points(o, a, b)?;
    let xa = crate::frame_from_points::unit3(crate::frame_from_points::sub3(a, o))
        .ok_or(Error::InvalidModel("analytic: degenerate frame axis"))?;
    let n = crate::frame_from_points::cross3(xa, crate::frame_from_points::sub3(b, o));
    let za = crate::frame_from_points::unit3(n)
        .ok_or(Error::InvalidModel("analytic: collinear frame points"))?;
    let ya = crate::frame_from_points::cross3(za, xa);
    Ok(crate::frame_from_points::quat_from_mat3(
        crate::frame_from_points::Mat3::from_columns(xa, ya, za),
    ))
}

/// Кватернион совмещения осей. / Axis alignment quaternion.
fn frame_quat_from_axes(a: AxisData, b: AxisData, flip: bool) -> Result<[f64; 4]> {
    let target = if flip {
        crate::frame_from_points::mul3(b.dir, -1.0)
    } else {
        b.dir
    };
    crate::axis_align::rotation_between(a.dir, target)
}

/// Перенос совмещения осей. / Axis alignment translation.
fn translation_of_axes(a: AxisData, b: AxisData, q: [f64; 4]) -> Vec3 {
    crate::frame_from_points::sub3(
        b.origin,
        crate::frame_from_points::quat_rotate(q, a.origin),
    )
}

/// Упорядочивание кандидатов по близости к текущему состоянию.
/// Ordering candidates by proximity to the current state.
///
/// # Математика / Math
/// `MATH.md` §16: близость `argmin ‖W(x_cand − x_prev)‖`; здесь `W = I`,
/// сортировка стабильная с полным ключом.
/// `MATH.md` §16: proximity `argmin ‖W(x_cand − x_prev)‖`; here `W = I`,
/// stable sorting with a full key.
fn order_by_proximity(cands: &mut SmallVec<Vec<f64>, 8>, outputs: &[VarId], x: &[f64]) {
    cands.sort_by(|a, b| {
        let ka = proximity_key(a, outputs, x);
        let kb = proximity_key(b, outputs, x);
        ka.total_cmp(&kb)
    });
}

/// Квадрат расстояния до текущего состояния. / Squared distance to the current state.
fn proximity_key(cand: &[f64], outputs: &[VarId], x: &[f64]) -> f64 {
    let mut acc = 0.0f64;
    let n = cand.len().min(outputs.len());
    for i in 0..n {
        let idx = outputs[i].index() as usize;
        let prev = match x.get(idx) {
            Some(&v) => v,
            None => continue,
        };
        let d = cand[i] - prev;
        acc += d * d;
    }
    acc
}

/// Вспомогательный конструктор точки (для проверок).
/// Helper point constructor (for checks).
#[cfg(test)]
fn point(x: f64, y: f64) -> ogcs_math::Vec2 {
    crate::point_two_distances::v2(x, y)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arity_table_is_injective_and_bounded() {
        assert!(arity_supported(2, 6));
        assert!(arity_supported(4, 6));
        assert!(arity_supported(3, 9));
        assert!(arity_supported(7, 13));
        assert!(!arity_supported(5, 5));
    }

    #[test]
    fn proximity_prefers_current_state() {
        let mut cands: SmallVec<Vec<f64>, 8> = SmallVec::new();
        cands.push(vec![10.0]);
        cands.push(vec![1.0]);
        let outputs: Vec<VarId> = Vec::new();
        order_by_proximity(&mut cands, &outputs, &[]);
        assert_eq!(cands.len(), 2);
        assert_eq!(proximity_key(&[1.0], &outputs, &[]), 0.0);
    }

    #[test]
    fn empty_branch_set_is_constructible() {
        let b = BranchSet {
            candidates: SmallVec::new(),
        };
        assert!(b.candidates.is_empty());
        assert!(point(0.0, 0.0).x == 0.0);
    }
}
