// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/matrix/mat2.rs
// Назначение: матрица 2×2 на стеке — определитель, обращение, решение с выбором ведущего.
// Purpose   : stack-allocated 2×2 matrix — determinant, inverse, pivoted solve.
//
// Математика: MATH.md §9 (LU: частичный выбор ведущего), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::vector::vec2::Vec2;
use core::ops::Mul;
use ogcs_core::EPS_GUARD;

/// Матрица 2×2, построчное хранение: `m[строка][столбец]`.
/// 2×2 matrix, row-major storage: `m[row][column]`.
///
/// # Математика / Math
/// `MATH.md` §9: решение — Гаусс с частичным выбором ведущего, что эквивалентно
/// LU-разложению `PA = LU` для размера 2.
/// `MATH.md` §9: the solve is Gauss with partial pivoting, equivalent to the
/// `PA = LU` factorisation at size 2.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет: вырождение даёт `None`. Порог — `EPS_GUARD` (машинный ноль);
/// обусловленность оценивает вызывающий через QR/SVD.
/// No panics: degeneracy yields `None`. The threshold is `EPS_GUARD` (machine
/// zero); conditioning is assessed by the caller via QR/SVD.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Mat2 {
    /// Элементы по строкам. / Elements by rows.
    pub m: [[f64; 2]; 2],
}

impl Mat2 {
    /// Определитель `ad − bc`. / Determinant `ad − bc`.
    #[inline]
    pub fn det(self) -> f64 {
        self.m[0][0] * self.m[1][1] - self.m[0][1] * self.m[1][0]
    }

    /// Обратная матрица: столбцы — решения для базисных векторов.
    /// Inverse matrix: the columns are solutions for the basis vectors.
    ///
    /// # Ошибки / Errors
    /// `None` при вырождении (ведущий элемент не превышает `EPS_GUARD`).
    /// `None` on degeneracy (a pivot does not exceed `EPS_GUARD`).
    pub fn inverse(self) -> Option<Self> {
        let c0 = self.solve(Vec2 { x: 1.0, y: 0.0 })?;
        let c1 = self.solve(Vec2 { x: 0.0, y: 1.0 })?;
        Some(Self {
            m: [[c0.x, c1.x], [c0.y, c1.y]],
        })
    }

    /// Решает `A·x = b` с частичным выбором ведущего.
    /// Solves `A·x = b` with partial pivoting.
    ///
    /// # Сложность / Complexity
    /// O(1), без аллокаций. / O(1), allocation-free.
    ///
    /// # Ошибки / Errors
    /// `None`, если после выбора ведущего модуль pivot `≤ EPS_GUARD` либо NaN.
    /// `None` if after pivoting `|pivot| ≤ EPS_GUARD` or it is NaN.
    pub fn solve(self, b: Vec2) -> Option<Vec2> {
        // Выбор ведущего по первому столбцу / pivot selection on the first column.
        let (r0, r1, b0, b1) = if self.m[1][0].abs() > self.m[0][0].abs() {
            (self.m[1], self.m[0], b.y, b.x)
        } else {
            (self.m[0], self.m[1], b.x, b.y)
        };
        if !(r0[0].abs() > EPS_GUARD) {
            return None;
        }
        let f = r1[0] / r0[0];
        let a11 = r1[1] - f * r0[1];
        let rhs1 = b1 - f * b0;
        if !(a11.abs() > EPS_GUARD) {
            return None;
        }
        let y = rhs1 / a11;
        let x = (b0 - r0[1] * y) / r0[0];
        Some(Vec2 { x, y })
    }
}

// Умножение матрицы на вектор: линейное отображение.
// Matrix–vector product: the linear map.
impl Mul<Vec2> for Mat2 {
    type Output = Vec2;
    #[inline]
    fn mul(self, v: Vec2) -> Vec2 {
        Vec2 {
            x: self.m[0][0] * v.x + self.m[0][1] * v.y,
            y: self.m[1][0] * v.x + self.m[1][1] * v.y,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Mat2;
    use crate::vector::vec2::Vec2;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> Mat2 {
        Mat2 {
            m: [[2.0, 1.0], [1.0, 3.0]],
        }
    }

    #[test]
    fn mat2_det_of_diagonal_is_product() {
        let d = Mat2 {
            m: [[3.0, 0.0], [0.0, -4.0]],
        };
        assert!(close(d.det(), -12.0));
    }

    #[test]
    fn mat2_det_of_sample_matches_formula() {
        assert!(close(sample().det(), 5.0));
    }

    #[test]
    fn mat2_solve_returns_known_solution() {
        let a = sample();
        let b = Vec2 { x: 3.0, y: 4.0 };
        let x = a.solve(b);
        assert!(x.is_some());
        if let Some(x) = x {
            assert!(close(x.x, 1.0));
            assert!(close(x.y, 1.0));
            let back = a * x;
            assert!(close(back.x, b.x));
            assert!(close(back.y, b.y));
        }
    }

    #[test]
    fn mat2_solve_with_zero_first_pivot_swaps_rows() {
        let a = Mat2 {
            m: [[0.0, 2.0], [1.0, 1.0]],
        };
        let x = a.solve(Vec2 { x: 4.0, y: 3.0 });
        assert!(x.is_some());
        if let Some(x) = x {
            assert!(close(x.x, 1.0));
            assert!(close(x.y, 2.0));
        }
    }

    #[test]
    fn mat2_solve_singular_returns_none() {
        let a = Mat2 {
            m: [[1.0, 2.0], [2.0, 4.0]],
        };
        assert!(a.solve(Vec2 { x: 1.0, y: 1.0 }).is_none());
    }

    #[test]
    fn mat2_solve_nan_returns_none() {
        let a = Mat2 {
            m: [[f64::NAN, 0.0], [0.0, 1.0]],
        };
        assert!(a.solve(Vec2 { x: 0.0, y: 0.0 }).is_none());
    }

    #[test]
    fn mat2_inverse_reconstructs_identity() {
        let a = sample();
        let inv = a.inverse();
        assert!(inv.is_some());
        if let Some(inv) = inv {
            for e in [Vec2 { x: 1.0, y: 0.0 }, Vec2 { x: 0.0, y: 1.0 }] {
                let got = a * (inv * e);
                assert!(close(got.x, e.x));
                assert!(close(got.y, e.y));
            }
        }
    }

    #[test]
    fn mat2_inverse_singular_returns_none() {
        let a = Mat2 {
            m: [[1.0, 2.0], [2.0, 4.0]],
        };
        assert!(a.inverse().is_none());
    }

    #[test]
    fn mat2_mul_vec_matches_manual_product() {
        let a = sample();
        let v = Vec2 { x: -1.0, y: 2.0 };
        let got = a * v;
        assert!(close(got.x, 0.0));
        assert!(close(got.y, 5.0));
    }

    #[test]
    fn mat2_default_is_zero_matrix() {
        let z = Mat2::default();
        assert!(close(z.det(), 0.0));
        assert!(z.inverse().is_none());
    }
}
