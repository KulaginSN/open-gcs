// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-drag (уровень 6)
// Файл   : src/prediction.rs
// Назначение: экстраполяция стартовой точки по траектории курсора.
// Purpose   : extrapolation of the starting point along the cursor trajectory.
//
// Математика: MATH.md §19 (тёплый старт: 1–3 итерации), §12.12 (перезапуск),
//             §20 (EPS_GUARD); ARCHITECTURE.md §13 (предиктор)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Инвариант: первые две компоненты редуцированного вектора — координаты якоря
// (`affected_subsystem`), поэтому скорость курсора добавляется именно к ним.
// Invariant: the first two components of the reduced vector are the anchor
// coordinates (`affected_subsystem`), so the cursor velocity is added to them.

use ogcs_math::Vec2;

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
const EPS_GUARD: f64 = 1e-300;

/// Предиктор траектории курсора. / Cursor trajectory predictor.
///
/// # Математика / Math
/// `v = (c_k − c_{k−1})/dt`, `x_pred = x + v·dt` — линейный предиктор (§19).
/// `v = (c_k − c_{k−1})/dt`, `x_pred = x + v·dt` — a linear predictor (§19).
///
/// # Единицы / Units
/// Координаты безразмерные, `dt` в единицах времени вызывающего.
/// Coordinates are dimensionless, `dt` is in the caller's time units.
pub struct Predictor {
    last: Vec2,
    velocity: Vec2,
}

impl Default for Predictor {
    /// Нулевой предиктор. / Zero predictor.
    fn default() -> Self {
        Self {
            last: Vec2::new(0.0, 0.0),
            velocity: Vec2::new(0.0, 0.0),
        }
    }
}

impl Predictor {
    /// Учесть новое положение курсора. / Observe a new cursor position.
    ///
    /// # Математика / Math
    /// Конечная разность по времени; при `dt ≤ EPS_GUARD` скорость сохраняется.
    /// A finite time difference; for `dt ≤ EPS_GUARD` the velocity is kept.
    ///
    /// # Единицы / Units
    /// `dt` — время между кадрами. / `dt` is the inter-frame time.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает: неконечные данные игнорируются.
    /// Returns no errors: non-finite data is ignored.
    pub fn observe(&mut self, cursor: Vec2, dt: f64) {
        if !cursor.x.is_finite() || !cursor.y.is_finite() {
            return;
        }
        if dt.is_finite() && dt > EPS_GUARD {
            let vx = (cursor.x - self.last.x) / dt;
            let vy = (cursor.y - self.last.y) / dt;
            if vx.is_finite() && vy.is_finite() {
                self.velocity = Vec2::new(vx, vy);
            }
        }
        self.last = cursor;
    }

    /// Предсказать старт следующего кадра. / Predict the start of the next frame.
    ///
    /// # Математика / Math
    /// `out = x`, затем `out[0] += v_x·dt`, `out[1] += v_y·dt` (якорь первым).
    /// `out = x`, then `out[0] += v_x·dt`, `out[1] += v_y·dt` (anchor first).
    ///
    /// # Единицы / Units
    /// Безразмерные компоненты. / Dimensionless components.
    ///
    /// # Ошибки / Errors
    /// Ошибок не возвращает: лишние компоненты и неконечные значения пропускаются.
    /// Returns no errors: extra components and non-finite values are skipped.
    ///
    /// # Сложность / Complexity
    /// O(n), без аллокаций. / O(n), allocation-free.
    pub fn predict(&self, x: &[f64], dt: f64, out: &mut [f64]) {
        let n = x.len().min(out.len());
        for i in 0..n {
            if let (Some(&src), Some(dst)) = (x.get(i), out.get_mut(i)) {
                *dst = src;
            }
        }
        if !dt.is_finite() {
            return;
        }
        if let Some(dst) = out.get_mut(0) {
            let value = *dst + self.velocity.x * dt;
            if value.is_finite() {
                *dst = value;
            }
        }
        if let Some(dst) = out.get_mut(1) {
            let value = *dst + self.velocity.y * dt;
            if value.is_finite() {
                *dst = value;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn velocity_is_finite_difference() {
        let mut p = Predictor::default();
        p.observe(Vec2::new(0.0, 0.0), 0.0);
        p.observe(Vec2::new(2.0, 4.0), 2.0);
        let mut out = [0.0f64; 2];
        p.predict(&[0.0, 0.0], 1.0, &mut out);
        assert_eq!(out, [1.0, 2.0]);
    }

    #[test]
    fn zero_dt_keeps_previous_velocity() {
        let mut p = Predictor::default();
        p.observe(Vec2::new(0.0, 0.0), 1.0);
        p.observe(Vec2::new(1.0, 0.0), 1.0);
        p.observe(Vec2::new(9.0, 9.0), 0.0);
        let mut out = [0.0f64; 2];
        p.predict(&[0.0, 0.0], 1.0, &mut out);
        assert_eq!(out, [1.0, 0.0]);
    }

    #[test]
    fn prediction_copies_remaining_components() {
        let p = Predictor::default();
        let mut out = [0.0f64; 3];
        p.predict(&[1.0, 2.0, 3.0], 0.5, &mut out);
        assert_eq!(out, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn non_finite_cursor_is_ignored() {
        let mut p = Predictor::default();
        p.observe(Vec2::new(f64::NAN, 0.0), 1.0);
        let mut out = [0.0f64; 2];
        p.predict(&[5.0, 6.0], 1.0, &mut out);
        assert_eq!(out, [5.0, 6.0]);
    }
}
