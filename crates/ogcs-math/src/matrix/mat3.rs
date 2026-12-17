// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/matrix/mat3.rs
// Назначение: матрица 3×3 на стеке — определитель, обращение, решение с выбором ведущего.
// Purpose   : stack-allocated 3×3 matrix — determinant, inverse, pivoted solve.
//
// Математика: MATH.md §7 ([ω]×, V, J_r), §9 (частичный выбор ведущего), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::vector::vec3::Vec3;
use core::ops::Mul;
use ogcs_core::EPS_GUARD;

/// Размер матрицы; границы циклов константны, выход за пределы невозможен.
/// Matrix size; loop bounds are constant, out-of-range access is impossible.
const N: usize = 3;

/// Матрица 3×3, построчное хранение: `m[строка][столбец]`.
/// 3×3 matrix, row-major storage: `m[row][column]`.
///
/// Состав полей контрактом не задан (`/* ... */`) и принят минимально
/// работоспособным по D-018 — по образцу `Mat2`.
/// The field layout is not fixed by the contract (`/* ... */`) and is taken
/// minimal-workable per D-018, mirroring `Mat2`.
///
/// # Математика / Math
/// `MATH.md` §7: матрицы поворота, `[ω]×`, `V` и `J_r` живут в этом типе.
/// `MATH.md` §7: rotation matrices, `[ω]×`, `V` and `J_r` use this type.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет: вырождение даёт `None`, порог — `EPS_GUARD`.
/// No panics: degeneracy yields `None`, the threshold is `EPS_GUARD`.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Mat3 {
    /// Элементы по строкам. / Elements by rows.
    pub m: [[f64; N]; N],
}

impl Mat3 {
    /// Единичная матрица. / Identity matrix.
    #[inline]
    pub fn identity() -> Self {
        Self {
            m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        }
    }

    /// Определитель разложением по первой строке.
    /// Determinant by cofactor expansion along the first row.
    pub fn det(self) -> f64 {
        let m = self.m;
        let c0 = m[1][1] * m[2][2] - m[1][2] * m[2][1];
        let c1 = m[1][0] * m[2][2] - m[1][2] * m[2][0];
        let c2 = m[1][0] * m[2][1] - m[1][1] * m[2][0];
        m[0][0] * c0 - m[0][1] * c1 + m[0][2] * c2
    }

    /// Обратная матрица: столбцы — решения для базисных векторов.
    /// Inverse matrix: the columns are solutions for the basis vectors.
    ///
    /// # Ошибки / Errors
    /// `None` при вырождении. / `None` on degeneracy.
    pub fn inverse(self) -> Option<Self> {
        let c0 = self.solve(Vec3 {
            x: 1.0,
            y: 0.0,
            z: 0.0,
        })?;
        let c1 = self.solve(Vec3 {
            x: 0.0,
            y: 1.0,
            z: 0.0,
        })?;
        let c2 = self.solve(Vec3 {
            x: 0.0,
            y: 0.0,
            z: 1.0,
        })?;
        Some(Self {
            m: [[c0.x, c1.x, c2.x], [c0.y, c1.y, c2.y], [c0.z, c1.z, c2.z]],
        })
    }

    /// Решает `A·x = b`: прямой ход Гаусса с частичным выбором ведущего
    /// и обратная подстановка.
    /// Solves `A·x = b`: Gaussian elimination with partial pivoting and back
    /// substitution.
    ///
    /// # Сложность / Complexity
    /// O(N³) = O(1), без аллокаций и без рекурсии.
    /// O(N³) = O(1), allocation-free and non-recursive.
    ///
    /// # Ошибки / Errors
    /// `None`, если ведущий элемент по модулю `≤ EPS_GUARD` либо NaN.
    /// `None` if a pivot is `≤ EPS_GUARD` in magnitude or NaN.
    pub fn solve(self, b: Vec3) -> Option<Vec3> {
        let mut a = self.m;
        let mut rhs = [b.x, b.y, b.z];
        for k in 0..N {
            let mut piv = k;
            for r in (k + 1)..N {
                if a[r][k].abs() > a[piv][k].abs() {
                    piv = r;
                }
            }
            if !(a[piv][k].abs() > EPS_GUARD) {
                return None;
            }
            a.swap(k, piv);
            rhs.swap(k, piv);
            for r in (k + 1)..N {
                let f = a[r][k] / a[k][k];
                for c in k..N {
                    a[r][c] -= f * a[k][c];
                }
                rhs[r] -= f * rhs[k];
            }
        }
        let mut x = [0.0; N];
        for i in (0..N).rev() {
            if !(a[i][i].abs() > EPS_GUARD) {
                return None;
            }
            let mut s = rhs[i];
            for j in (i + 1)..N {
                s -= a[i][j] * x[j];
            }
            x[i] = s / a[i][i];
        }
        Some(Vec3 {
            x: x[0],
            y: x[1],
            z: x[2],
        })
    }
}

// Умножение матрицы на вектор. / Matrix–vector product.
impl Mul<Vec3> for Mat3 {
    type Output = Vec3;
    #[inline]
    fn mul(self, v: Vec3) -> Vec3 {
        Vec3 {
            x: self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            y: self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            z: self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Mat3;
    use crate::vector::vec3::Vec3;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> Mat3 {
        Mat3 {
            m: [[2.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.0, 1.0, 4.0]],
        }
    }

    #[test]
    fn mat3_identity_has_unit_determinant() {
        assert!(close(Mat3::identity().det(), 1.0));
    }

    #[test]
    fn mat3_identity_mul_vec_is_identity_map() {
        let v = Vec3 {
            x: 1.0,
            y: -2.0,
            z: 3.0,
        };
        let got = Mat3::identity() * v;
        assert_eq!(got, v);
    }

    #[test]
    fn mat3_det_matches_cofactor_formula() {
        // 2*(3*4−1*1) − 1*(1*4−1*0) + 0 = 22 − 4 = 18
        assert!(close(sample().det(), 18.0));
    }

    #[test]
    fn mat3_solve_reconstructs_right_hand_side() {
        let a = sample();
        let x_true = Vec3 {
            x: 1.0,
            y: -2.0,
            z: 0.5,
        };
        let b = a * x_true;
        let x = a.solve(b);
        assert!(x.is_some());
        if let Some(x) = x {
            assert!(close(x.x, x_true.x));
            assert!(close(x.y, x_true.y));
            assert!(close(x.z, x_true.z));
        }
    }

    #[test]
    fn mat3_solve_with_zero_first_pivot_swaps_rows() {
        let a = Mat3 {
            m: [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        };
        let x = a.solve(Vec3 {
            x: 2.0,
            y: 3.0,
            z: y2(),
        });
        assert!(x.is_some());
        if let Some(x) = x {
            assert!(close(x.x, 3.0));
            assert!(close(x.y, 2.0));
            assert!(close(x.z, 4.0));
        }
    }

    fn y2() -> f64 {
        4.0
    }

    #[test]
    fn mat3_solve_singular_returns_none() {
        let a = Mat3 {
            m: [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [1.0, 1.0, 1.0]],
        };
        assert!(a
            .solve(Vec3 {
                x: 1.0,
                y: 1.0,
                z: 1.0
            })
            .is_none());
    }

    #[test]
    fn mat3_inverse_reconstructs_identity() {
        let a = sample();
        let inv = a.inverse();
        assert!(inv.is_some());
        if let Some(inv) = inv {
            let basis = [
                Vec3 {
                    x: 1.0,
                    y: 0.0,
                    z: 0.0,
                },
                Vec3 {
                    x: 0.0,
                    y: 1.0,
                    z: 0.0,
                },
                Vec3 {
                    x: 0.0,
                    y: 0.0,
                    z: 1.0,
                },
            ];
            for e in basis {
                let got = a * (inv * e);
                assert!(close(got.x, e.x));
                assert!(close(got.y, e.y));
                assert!(close(got.z, e.z));
            }
        }
    }

    #[test]
    fn mat3_inverse_singular_returns_none() {
        let a = Mat3 {
            m: [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        };
        assert!(a.inverse().is_none());
    }

    #[test]
    fn mat3_default_is_zero_matrix() {
        assert!(close(Mat3::default().det(), 0.0));
    }
}
