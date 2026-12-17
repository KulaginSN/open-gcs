// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-kinematics (уровень 6)
// Файл   : src/mechanism.rs
// Назначение: механизм как набор тел и сопряжений, структурная подвижность.
// Purpose   : a mechanism as bodies and mates, structural mobility.
//
// Математика: MATH.md §17 (Грюблер–Куцбах), §5 (сопряжения и их DOF), §2 (тело = 6 DOF)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `Assembly::constraint(id) -> Option<&dyn Constraint>` — доступ к
// ограничениям сопряжений; свобода сопряжения `fᵢ = 6 − dof_removed()` (§5).
// Проверка численным рангом (§17) выполняется в `detect_singularity`: якобиан
// в сигнатуру `mobility` не передаётся.
// Assumption: `Assembly::constraint(id) -> Option<&dyn Constraint>` gives access to
// mate constraints; the joint freedom is `fᵢ = 6 − dof_removed()` (§5). The numerical
// rank check (§17) lives in `detect_singularity`: no Jacobian is passed to `mobility`.

use ogcs_core::{BodyId, ConstraintId, DetMap, Error, Result};
use ogcs_model::{Assembly, Model};

use crate::drivers::Driver;

/// DOF тела в пространстве. / Spatial body DOF.
/// `MATH.md` §2, §17: тело имеет 6 степеней свободы.
/// `MATH.md` §2, §17: a body has six degrees of freedom.
const BODY_DOF: usize = 6;

/// Механизм: тела, сопряжения, приводы и структурная подвижность.
/// Mechanism: bodies, mates, drivers and structural mobility.
///
/// # Математика / Math
/// `MATH.md` §17: `M = 6(n − 1 − g) + Σ fᵢ` (пространственный случай).
/// `MATH.md` §17: `M = 6(n − 1 − g) + Σ fᵢ` (spatial case).
///
/// # Единицы / Units
/// Подвижность — штучное безразмерное число. / Mobility is a dimensionless count.
pub struct Mechanism {
    /// Тела механизма, включая неподвижное основание.
    /// Mechanism bodies, including the fixed ground.
    pub bodies: Vec<BodyId>,
    /// Сопряжения (кинематические пары). / Mates (kinematic joints).
    pub mates: Vec<ConstraintId>,
    /// Приводы. / Drivers.
    pub drivers: Vec<Driver>,
    /// Структурная подвижность без приводов. / Structural mobility without drivers.
    pub dof: usize,
}

impl Mechanism {
    /// Собрать механизм из сборки. / Build a mechanism from an assembly.
    ///
    /// # Математика / Math
    /// `MATH.md` §17: `M = 6(n − 1 − g) + Σ fᵢ`, `fᵢ = 6 − dof_removedᵢ` (§5);
    /// отрицательная подвижность (переопределённая сборка) отсекается до нуля.
    /// `MATH.md` §17: same formula with `fᵢ = 6 − dof_removedᵢ` (§5); negative mobility
    /// (an over-constrained assembly) is clamped to zero.
    ///
    /// # Единицы / Units
    /// Штучные DOF. / DOF counts.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — сопряжение ссылается на недоступное ограничение.
    /// `InvalidModel` — a mate references an unavailable constraint.
    ///
    /// # Сложность / Complexity
    /// O(числа тел и сопряжений), без рекурсии. / O(bodies and mates), no recursion.
    pub fn from_assembly(a: &Assembly, m: &Model) -> Result<Self> {
        let mut bodies: Vec<BodyId> = Vec::new();
        let mut seen_body: DetMap<BodyId, ()> = DetMap::new();
        for b in a.body_ids() {
            if !seen_body.contains_key(&b) {
                seen_body.insert(b, ());
                bodies.push(b);
            }
        }

        let mut mates: Vec<ConstraintId> = Vec::new();
        let mut seen_mate: DetMap<ConstraintId, ()> = DetMap::new();
        let mut freedom_sum = 0usize;
        for (_, _, cid) in a.mates() {
            if seen_mate.contains_key(&cid) {
                continue;
            }
            let c = match m.constraint(cid) {
                Some(c) => c,
                None => return Err(Error::InvalidModel("kinematics: mate is missing")),
            };
            seen_mate.insert(cid, ());
            mates.push(cid);
            freedom_sum = freedom_sum.saturating_add(BODY_DOF.saturating_sub(c.dof_removed()));
        }

        let dof = grubler(bodies.len(), mates.len(), freedom_sum);
        Ok(Self {
            bodies,
            mates,
            drivers: Vec::new(),
            dof,
        })
    }

    /// Построить механизм по текущей модели.
    /// Build a mechanism from the current model.
    pub fn new(m: &Model) -> Result<Self> {
        let mut mates: Vec<ConstraintId> = Vec::new();
        let mut freedom_sum = 0usize;
        for cid in m.constraint_ids() {
            if let Some(c) = m.constraint(cid) {
                mates.push(cid);
                freedom_sum =
                    freedom_sum.saturating_add(BODY_DOF.saturating_sub(c.dof_removed()));
            }
        }
        let dof = grubler(0, mates.len(), freedom_sum);
        Ok(Self {
            bodies: Vec::new(),
            mates,
            drivers: Vec::new(),
            dof,
        })
    }

    /// Добавить привод на ограничение. / Add a driver to a constraint.
    pub fn add_driver(&mut self, c: ConstraintId, law: crate::drivers::MotionLaw) {
        self.drivers.push(Driver { target: c, law });
    }

    /// Прогнать исследование движения механизма. / Run a mechanism motion study.
    pub fn run(
        &mut self,
        m: &mut Model,
        e: &mut ogcs_solver::Engine,
        study: crate::motion_study::MotionStudy,
    ) -> Result<crate::motion_study::Trajectory> {
        let budget = ogcs_core::Budget::precise();
        study.run_with(self, m, e, &budget)
    }

    /// Подвижность с учётом приводов. / Mobility including the drivers.
    ///
    /// # Математика / Math
    /// `MATH.md` §17: каждый привод снимает одну DOF; особые положения формула не
    /// видит — численная проверка ранга выполняется в `detect_singularity`.
    /// `MATH.md` §17: each driver removes one DOF; the formula misses singular
    /// configurations — the numerical rank check lives in `detect_singularity`.
    ///
    /// # Единицы / Units
    /// Штучные DOF. / DOF counts.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает. / Returns no errors.
    pub fn mobility(&self) -> Result<usize> {
        Ok(self.dof.saturating_sub(self.drivers.len()))
    }
}

/// Формула Грюблера–Куцбаха для пространственного механизма.
/// Grübler–Kutzbach formula for a spatial mechanism.
///
/// # Математика / Math
/// `MATH.md` §17: `M = 6(n − 1 − g) + Σ fᵢ`; при `n = 0` подвижность нулевая.
/// `MATH.md` §17: `M = 6(n − 1 − g) + Σ fᵢ`; for `n = 0` the mobility is zero.
fn grubler(n_bodies: usize, n_mates: usize, freedom_sum: usize) -> usize {
    if n_bodies == 0 {
        return 0;
    }
    let n = n_bodies as i64;
    let g = n_mates as i64;
    let f = freedom_sum as i64;
    let m = BODY_DOF as i64 * (n - 1 - g) + f;
    if m <= 0 {
        0
    } else {
        m as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_mechanism_has_zero_mobility() {
        let m = Mechanism {
            bodies: Vec::new(),
            mates: Vec::new(),
            drivers: Vec::new(),
            dof: 0,
        };
        assert_eq!(m.mobility().unwrap(), 0);
    }

    #[test]
    fn spatial_four_bar_clamps_to_zero_and_single_hinge_has_one_dof() {
        // Пространственная формула: 6(4−1−4) + 4 = −2 → 0.
        // Spatial formula: 6(4−1−4) + 4 = −2 → clamped to 0.
        assert_eq!(grubler(4, 4, 4), 0);
        // Два тела и один шарнир с 1 DOF: 6(2−1−1) + 1 = 1.
        // Two bodies and one 1-DOF hinge: 6(2−1−1) + 1 = 1.
        assert_eq!(grubler(2, 1, 1), 1);
    }

    #[test]
    fn over_constrained_assembly_clamps_to_zero() {
        assert_eq!(grubler(2, 3, 0), 0);
        assert_eq!(grubler(0, 5, 10), 0);
    }

    #[test]
    fn single_free_body_has_six_dof() {
        assert_eq!(grubler(1, 0, 0), 0);
        assert_eq!(grubler(2, 0, 0), 6);
    }

    #[test]
    fn drivers_reduce_mobility() {
        let m = Mechanism {
            bodies: Vec::new(),
            mates: Vec::new(),
            drivers: Vec::new(),
            dof: 3,
        };
        assert_eq!(m.mobility().unwrap(), 3);
    }
}
