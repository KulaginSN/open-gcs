// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analytic (уровень 5)
// Файл   : src/d2/triangle.rs
// Назначение: построение треугольника по SSS/SAS/ASA/SSA со всеми ветвями.
// Purpose   : triangle construction from SSS/SAS/ASA/SSA with all branches.
//
// Математика: MATH.md §15 (треугольники), §4 (вырождение: коллинеарность), §1 (допуски)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Соглашение о порядке аргументов (контракт задаёт только три числа):
// Argument order convention (the contract only fixes three numbers):
//   Sss(a, b, c)      — стороны, `a` напротив вершины A. / sides, `a` opposite A.
//   Sas(b, A, c)      — две стороны и угол между ними. / two sides and the included angle.
//   Asa(A, c, B)      — два угла и сторона между ними. / two angles and the included side.
//   Ssa(a, b, A)      — сторона `a` напротив A, сторона `b`, угол A. / SSA data.
// Размещение: A = (0,0), B = (c,0), C в верхней полуплоскости; зеркальная ветвь — `mirrored`.
// Placement: A = (0,0), B = (c,0), C in the upper half-plane; the mirrored branch is flagged.

use ogcs_core::{Error, Result, SmallVec};
use ogcs_math::Vec2;

use crate::point_two_distances::{lin_eps, scale_of, v2, EPS_GUARD, TAU_ANGULAR};

/// Способ задания треугольника. / Triangle specification.
///
/// # Математика / Math
/// `MATH.md` §15: SSS — теорема косинусов, SAS — `a² = b²+c²−2bc·cos A`,
/// ASA — теорема синусов, SSA — `sin B = b·sin A/a` (две ветви).
/// `MATH.md` §15: the four classical constructions.
///
/// # Единицы / Units
/// Длины безразмерные, углы в радианах. / Lengths dimensionless, angles in radians.
#[derive(Clone, Copy, Debug)]
pub enum TriangleSpec {
    /// Три стороны. / Three sides.
    Sss(f64, f64, f64),
    /// Две стороны и угол между ними. / Two sides and the included angle.
    Sas(f64, f64, f64),
    /// Два угла и сторона между ними. / Two angles and the included side.
    Asa(f64, f64, f64),
    /// Две стороны и угол напротив одной из них. / Two sides and a non-included angle.
    Ssa(f64, f64, f64),
}

/// Решение треугольника. / Triangle solution.
///
/// # Единицы / Units
/// Безразмерные координаты. / Dimensionless coordinates.
#[derive(Clone, Copy, Debug)]
pub struct TriangleSolution {
    /// Вершины A, B, C. / Vertices A, B, C.
    pub pts: [Vec2; 3],
    /// Зеркальная ветвь. / Mirrored branch.
    pub mirrored: bool,
}

/// Построить треугольник: до двух ветвей.
/// Build a triangle: up to two branches.
///
/// # Математика / Math
/// `MATH.md` §15: SSS/SAS/ASA дают прямую и зеркальную ветви; SSA — до двух
/// конфигураций угла B (`B` и `π−B`) в прямой ориентации.
/// `MATH.md` §15: SSS/SAS/ASA give the direct and mirrored branches; SSA gives up to
/// two configurations of angle B (`B` and `π−B`) in the direct orientation.
///
/// # Единицы / Units
/// Углы в радианах; допуски `τ_lin·s`, `τ_ang`. / Angles in radians; tolerances as above.
///
/// # Ошибки / Errors
/// `InvalidModel` — некорректные данные, нарушение неравенства треугольника,
/// коллинеарность (вырождение). / `InvalidModel` — invalid data, violated triangle
/// inequality, collinearity (degeneracy).
pub fn solve_triangle(spec: TriangleSpec) -> Result<SmallVec<TriangleSolution, 2>> {
    let mut out: SmallVec<TriangleSolution, 2> = SmallVec::new();
    match spec {
        TriangleSpec::Sss(a, b, c) => {
            let s = scale_of(&[a, b, c]);
            let eps = lin_eps(s);
            if a <= eps || b <= eps || c <= eps {
                return Err(Error::InvalidModel("analytic: non-positive triangle side"));
            }
            if a + b < c - eps || a + c < b - eps || b + c < a - eps {
                return Err(Error::InvalidModel(
                    "analytic: triangle inequality violated",
                ));
            }
            let cos_a = (b * b + c * c - a * a) / (2.0 * b * c);
            if !cos_a.is_finite() || cos_a.abs() > 1.0 + TAU_ANGULAR {
                return Err(Error::InvalidModel("analytic: invalid SSS data"));
            }
            let ca = cos_a.clamp(-1.0, 1.0);
            let sa = (1.0 - ca * ca).max(0.0).sqrt();
            if sa <= TAU_ANGULAR {
                return Err(Error::InvalidModel("analytic: degenerate triangle"));
            }
            push_pair(&mut out, c, b * ca, b * sa);
        }
        TriangleSpec::Sas(b, ang, c) => {
            let s = scale_of(&[b, c]);
            let eps = lin_eps(s);
            if b <= eps || c <= eps {
                return Err(Error::InvalidModel("analytic: non-positive triangle side"));
            }
            if !(ang > TAU_ANGULAR && ang < core::f64::consts::PI - TAU_ANGULAR) {
                return Err(Error::InvalidModel("analytic: invalid SAS angle"));
            }
            let (sa, ca) = ang.sin_cos();
            push_pair(&mut out, c, b * ca, b * sa);
        }
        TriangleSpec::Asa(ang_a, c, ang_b) => {
            let s = scale_of(&[c]);
            let eps = lin_eps(s);
            if c <= eps {
                return Err(Error::InvalidModel("analytic: non-positive triangle side"));
            }
            let sum = ang_a + ang_b;
            if ang_a <= TAU_ANGULAR
                || ang_b <= TAU_ANGULAR
                || sum >= core::f64::consts::PI - TAU_ANGULAR
            {
                return Err(Error::InvalidModel("analytic: invalid ASA angles"));
            }
            let sin_c = sum.sin();
            if sin_c.abs() <= EPS_GUARD {
                return Err(Error::InvalidModel("analytic: degenerate triangle"));
            }
            let b = c * ang_b.sin() / sin_c;
            let (sa, ca) = ang_a.sin_cos();
            push_pair(&mut out, c, b * ca, b * sa);
        }
        TriangleSpec::Ssa(a, b, ang_a) => {
            let s = scale_of(&[a, b]);
            let eps = lin_eps(s);
            if a <= eps || b <= eps {
                return Err(Error::InvalidModel("analytic: non-positive triangle side"));
            }
            if !(ang_a > TAU_ANGULAR && ang_a < core::f64::consts::PI - TAU_ANGULAR) {
                return Err(Error::InvalidModel("analytic: invalid SSA angle"));
            }
            let sin_a = ang_a.sin();
            let sin_b = b * sin_a / a;
            if sin_b > 1.0 + TAU_ANGULAR {
                return Err(Error::InvalidModel("analytic: SSA has no solution"));
            }
            let sb = sin_b.clamp(-1.0, 1.0);
            let b1 = sb.asin();
            let candidates = [b1, core::f64::consts::PI - b1];
            let (sa, ca) = ang_a.sin_cos();
            for ang_b in candidates.iter() {
                let ang_c = core::f64::consts::PI - ang_a - ang_b;
                if ang_c <= TAU_ANGULAR {
                    continue;
                }
                let c = a * ang_c.sin() / sin_a;
                if c <= eps || !c.is_finite() {
                    continue;
                }
                if out.len() < 2 {
                    out.push(TriangleSolution {
                        pts: [v2(0.0, 0.0), v2(c, 0.0), v2(b * ca, b * sa)],
                        mirrored: false,
                    });
                }
            }
            if out.is_empty() {
                return Err(Error::InvalidModel("analytic: degenerate triangle"));
            }
        }
    }
    if out.is_empty() {
        return Err(Error::InvalidModel("analytic: degenerate triangle"));
    }
    Ok(out)
}

/// Прямая и зеркальная ветви. / Direct and mirrored branches.
fn push_pair(out: &mut SmallVec<TriangleSolution, 2>, c: f64, cx: f64, cy: f64) {
    if !c.is_finite() || !cx.is_finite() || !cy.is_finite() {
        return;
    }
    out.push(TriangleSolution {
        pts: [v2(0.0, 0.0), v2(c, 0.0), v2(cx, cy)],
        mirrored: false,
    });
    out.push(TriangleSolution {
        pts: [v2(0.0, 0.0), v2(c, 0.0), v2(cx, -cy)],
        mirrored: true,
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point_two_distances::{norm2, sub2};

    #[test]
    fn sss_gives_two_mirrored_branches() {
        let r = solve_triangle(TriangleSpec::Sss(3.0, 4.0, 5.0)).unwrap();
        assert_eq!(r.len(), 2);
        assert!(r[0].mirrored != r[1].mirrored);
        let p = r[0].pts;
        assert!((norm2(sub2(p[1], p[0])) - 5.0).abs() < 1e-9);
        assert!((norm2(sub2(p[2], p[0])) - 4.0).abs() < 1e-9);
        assert!((norm2(sub2(p[2], p[1])) - 3.0).abs() < 1e-9);
    }

    #[test]
    fn sas_matches_law_of_cosines() {
        let ang = core::f64::consts::FRAC_PI_3;
        let r = solve_triangle(TriangleSpec::Sas(3.0, ang, 4.0)).unwrap();
        let p = r[0].pts;
        let a = norm2(sub2(p[2], p[1]));
        let expect = (9.0 + 16.0 - 2.0 * 3.0 * 4.0 * ang.cos()).sqrt();
        assert!((a - expect).abs() < 1e-9);
    }

    #[test]
    fn asa_builds_valid_triangle() {
        let ang = core::f64::consts::FRAC_PI_3;
        let r = solve_triangle(TriangleSpec::Asa(ang, 2.0, ang)).unwrap();
        let p = r[0].pts;
        assert!((norm2(sub2(p[2], p[0])) - 2.0).abs() < 1e-9);
    }

    #[test]
    fn ssa_ambiguous_case_has_two_solutions() {
        let r = solve_triangle(TriangleSpec::Ssa(3.0, 4.0, 0.5)).unwrap();
        assert_eq!(r.len(), 2);
    }

    #[test]
    fn degenerate_sss_is_error() {
        assert!(solve_triangle(TriangleSpec::Sss(1.0, 1.0, 2.0)).is_err());
        assert!(solve_triangle(TriangleSpec::Sss(1.0, 1.0, 5.0)).is_err());
    }
}
