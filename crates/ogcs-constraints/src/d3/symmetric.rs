// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-constraints (уровень 3)
// Файл   : src/d3/symmetric.rs
// Назначение: симметрия двух точек относительно плоскости — три невязки.
// Purpose   : symmetry of two points about a plane — three residuals.
//
// Математика: MATH.md §5 — Symmetric3: отражение относительно плоскости,
//             3 уравнения, 3 DOF.
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3).

use ogcs_core::{EntityId, Result};
use ogcs_math::Vec3;

use crate::constraint::{AnalyticPattern, Constraint, ConstraintKind, EvalCtx};
use crate::degeneracy::Degeneracy;
use crate::formulation::{
    col_of, collect_vars, dir_chart, dir_dphi, dir_dtheta, put_jac, read_vec3, zero_values,
};

/// Число параметров блока плоскости: начало (3) + нормаль (2).
/// Plane block parameter count: origin (3) + normal (2).
const PLANE_PARAMS: usize = 5;
/// Локальный индекс азимута нормали. / Local index of the normal azimuth.
const PLANE_THETA: usize = 3;
/// Локальный индекс возвышения нормали. / Local index of the normal elevation.
const PLANE_PHI: usize = 4;

/// Начало плоскости. / The plane origin.
fn plane_origin(ctx: &EvalCtx, e: EntityId) -> Vec3 {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    Vec3 {
        x: s.first().copied().unwrap_or(0.0),
        y: s.get(1).copied().unwrap_or(0.0),
        z: s.get(2).copied().unwrap_or(0.0),
    }
}

/// Углы нормали плоскости. / The plane normal angles.
fn plane_angles(ctx: &EvalCtx, e: EntityId) -> (f64, f64) {
    let s = ctx.x.get(ctx.layout.range(e)).unwrap_or(&[]);
    (
        s.get(PLANE_THETA).copied().unwrap_or(0.0),
        s.get(PLANE_PHI).copied().unwrap_or(0.0),
    )
}

/// Симметрия двух точек относительно плоскости.
/// Symmetry of two points about a plane.
///
/// # Математика / Math
/// `MATH.md` §5: отражение `reflect(p) = p − 2((p − o)·n̂)n̂`; невязка
/// `r = p_a − reflect(p_b) = p_a − p_b + 2 s n̂`, где `s = (p_b − o)·n̂`.
/// Три уравнения снимают 3 DOF.
/// `MATH.md` §5: the reflection above; the residual is
/// `r = p_a − p_b + 2 s n̂` with `s = (p_b − o)·n̂`. Three equations remove 3 DOF.
///
/// # Раскладка плоскости / Plane layout
/// Пять параметров: начало `(x, y, z)` и нормаль `(θ, φ)` в карте `S²`.
/// Five parameters: the origin `(x, y, z)` and the normal `(θ, φ)` on `S²`.
///
/// # Единицы / Units
/// Внутренние безразмерные (длина). / Dimensionless internal (length).
///
/// # Ошибки / Errors
/// `InvalidModel` — короткий срез. / `InvalidModel` — short output slice.
pub struct Symmetric3 {
    /// Первая точка. / The first point.
    pub a: EntityId,
    /// Вторая точка. / The second point.
    pub b: EntityId,
    /// Плоскость симметрии. / The symmetry plane.
    pub plane: EntityId,
    /// Кэш сущностей. / Entity cache.
    ents: [EntityId; 3],
}

impl Symmetric3 {
    /// Создаёт ограничение симметрии. / Creates a symmetry constraint.
    pub fn new(a: EntityId, b: EntityId, plane: EntityId) -> Self {
        Self {
            a,
            b,
            plane,
            ents: [a, b, plane],
        }
    }
}

impl Constraint for Symmetric3 {
    fn kind(&self) -> ConstraintKind {
        ConstraintKind::Symmetric3
    }

    fn arity(&self) -> usize {
        3
    }

    fn entities(&self) -> &[EntityId] {
        &self.ents
    }

    fn residual_count(&self) -> usize {
        3
    }

    fn residuals(&self, ctx: &EvalCtx, out: &mut [f64]) -> Result<()> {
        if out.len() < 3 {
            return Err(ogcs_core::Error::InvalidModel("symmetric3: out too short"));
        }
        let pa = read_vec3(ctx, self.a);
        let pb = read_vec3(ctx, self.b);
        let o = plane_origin(ctx, self.plane);
        let (th, ph) = plane_angles(ctx, self.plane);
        let n = dir_chart(th, ph);
        let s = (pb - o).dot(n);
        let r = pa - pb + n * (2.0 * s);
        out[0] = r.x;
        out[1] = r.y;
        out[2] = r.z;
        Ok(())
    }

    fn jacobian(&self, ctx: &EvalCtx, out: &mut ogcs_autodiff::JacobianBlock) -> Result<()> {
        let pa = read_vec3(ctx, self.a);
        let pb = read_vec3(ctx, self.b);
        let o = plane_origin(ctx, self.plane);
        let (th, ph) = plane_angles(ctx, self.plane);
        let n = dir_chart(th, ph);
        let nt = dir_dtheta(th, ph);
        let np = dir_dphi(th, ph);
        let w = pb - o;
        let s = w.dot(n);
        let vars = collect_vars(ctx, &[(self.a, 3), (self.b, 3), (self.plane, PLANE_PARAMS)]);
        let ncols = vars.len();
        let mut values = zero_values(3, ncols);
        // ∂r/∂p_a = I₃. / ∂r/∂p_a = I₃.
        for i in 0..3usize {
            if let Some(c) = col_of(&vars, ctx, self.a, i) {
                put_jac(&mut values, i, c, 1.0)?;
            }
        }
        // ∂r/∂p_b = −I₃ + 2 n̂ n̂ᵀ. / ∂r/∂p_b = −I₃ + 2 n̂ n̂ᵀ.
        for i in 0..3usize {
            let ni = match i {
                0 => n.x,
                1 => n.y,
                _ => n.z,
            };
            if let Some(c) = col_of(&vars, ctx, self.b, i) {
                for row in 0..3usize {
                    let nr = match row {
                        0 => n.x,
                        1 => n.y,
                        _ => n.z,
                    };
                    let base = if row == i { -1.0 } else { 0.0 };
                    put_jac(&mut values, row, c, base + 2.0 * nr * ni)?;
                }
            }
        }
        // ∂r/∂o = −2 n̂ n̂ᵀ (через ∂s/∂o = −n̂). / ∂r/∂o = −2 n̂ n̂ᵀ (via ∂s/∂o = −n̂).
        for i in 0..3usize {
            let ni = match i {
                0 => n.x,
                1 => n.y,
                _ => n.z,
            };
            if let Some(c) = col_of(&vars, ctx, self.plane, i) {
                for row in 0..3usize {
                    let nr = match row {
                        0 => n.x,
                        1 => n.y,
                        _ => n.z,
                    };
                    put_jac(&mut values, row, c, -2.0 * nr * ni)?;
                }
            }
        }
        // ∂r/∂(θ,φ) = 2[(∂s/∂q) n̂ + s ∂n̂/∂q], ∂s/∂q = w·∂n̂/∂q.
        // ∂r/∂(θ,φ) = 2[(∂s/∂q) n̂ + s ∂n̂/∂q], ∂s/∂q = w·∂n̂/∂q.
        for (local, dn) in [(PLANE_THETA, nt), (PLANE_PHI, np)] {
            let ds = w.dot(dn);
            let g = dn * (2.0 * s) + n * (2.0 * ds);
            if let Some(c) = col_of(&vars, ctx, self.plane, local) {
                put_jac(&mut values, 0, c, g.x)?;
                put_jac(&mut values, 1, c, g.y)?;
                put_jac(&mut values, 2, c, g.z)?;
            }
        }
        let _ = pa;
        out.row0 = 0;
        out.vars = vars;
        out.values = values.into_values();
        Ok(())
    }

    fn dof_removed(&self) -> usize {
        3
    }

    fn scale(&self, _ctx: &EvalCtx) -> f64 {
        1.0
    }

    fn degeneracy(&self, _ctx: &EvalCtx) -> Option<Degeneracy> {
        None
    }

    fn analytic_hint(&self) -> Option<AnalyticPattern> {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symmetric3_counts_match_math_table() {
        let c = Symmetric3::new(
            crate::testutil::eid_at(0),
            crate::testutil::eid_at(1),
            crate::testutil::eid_at(2),
        );
        assert_eq!(c.residual_count(), 3);
        assert_eq!(c.dof_removed(), 3);
        assert_eq!(c.arity(), 3);
        assert_eq!(c.entities().len(), 3);
    }
}
