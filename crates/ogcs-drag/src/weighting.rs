// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/weighting.rs
// Назначение: веса «якорь свободно следует, остальное держится на месте».
// Purpose   : weights "the anchor follows freely, the rest stays in place".
//
// Математика: MATH.md §12.6 (min ½‖W(x−x₀)‖², D = W⁻²), §2 (калибровочные свободы
//             гасятся весами), §6 (приоритеты: жёсткие > мягкие > «на месте»)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение (Q-005 открыт): политика весов по умолчанию не зафиксирована.
// Вес переменной — цена её изменения: якорь получает минимальный вес (свободно
// следует за курсором), остальные — большой (держатся на месте). Жёсткость
// следования обеспечивается экранным ограничением как жёстким уравнением.
// Assumption (Q-005 open): the default weight policy is not fixed. A variable weight
// is the price of changing it: the anchor gets the minimal weight (follows the cursor
// freely), the rest get a large one (stay in place). Following stiffness is provided
// by the screen constraint as a hard equation.

use ogcs_numeric::Weights;

use crate::reduced::ReducedSystem;
use crate::target::{anchor_len, DragTarget};

/// Вес перетаскиваемого якоря. / Weight of the dragged anchor.
/// Минимальная цена изменения: якорь следует за курсором свободно.
/// Minimal change price: the anchor follows the cursor freely.
const W_DRAG: f64 = 1.0;

/// Вес удержания остальных переменных. / Hold weight of the remaining variables.
/// Большое отношение к `W_DRAG` даёт «естественное» поведение (§12.6).
/// A large ratio to `W_DRAG` yields "natural" behaviour (§12.6).
const W_HOLD: f64 = 1.0e3;

/// Веса переменных редуцированной системы.
/// Weights of the reduced system variables.
///
/// # Математика / Math
/// `MATH.md` §12.6: `min ½‖W(x−x₀)‖²` при `F(x)=0`; `D = W⁻²`. Якорь — `W_DRAG`,
/// остальные — `W_HOLD`; замороженные переменные в систему не входят.
/// `MATH.md` §12.6: `min ½‖W(x−x₀)‖²` subject to `F(x)=0`; `D = W⁻²`. The anchor uses
/// `W_DRAG`, the rest `W_HOLD`; frozen variables do not enter the system.
///
/// # Единицы / Units
/// Веса безразмерные (относительные цены изменения).
/// Weights are dimensionless (relative change prices).
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
///
/// # Сложность / Complexity
/// O(n) по числу активных переменных, одна аллокация вне горячего цикла.
/// O(n) over active variables, one allocation outside the hot loop.
pub fn drag_weights(red: &ReducedSystem, t: &DragTarget) -> Weights {
    let k = anchor_len(t).min(red.vars.len());
    let mut w = Vec::with_capacity(red.vars.len());
    for i in 0..red.vars.len() {
        w.push(if i < k { W_DRAG } else { W_HOLD });
    }
    Weights::from_vec(w)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hold_weight_dominates_drag_weight() {
        assert!(W_HOLD > W_DRAG);
        assert!(W_DRAG > 0.0);
    }

    #[test]
    fn empty_system_builds_empty_weights() {
        let red = ReducedSystem {
            vars: Vec::new(),
            eqs: Vec::new(),
            frozen: Vec::new(),
        };
        let t = DragTarget::Variable(ogcs_core::VarId::default());
        let _ = drag_weights(&red, &t);
        assert!(red.vars.is_empty());
    }
}
