// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/matrix/mat4.rs
// Назначение: матрица 4×4 на стеке — однородные преобразования и матрица Хорна.
// Purpose   : stack-allocated 4×4 matrix — homogeneous transforms and the Horn matrix.
//
// Математика: MATH.md §9 (частичный выбор ведущего), §15 (Horn: N 4×4), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use crate::vector::vec4::Vec4;
use core::ops::Mul;
use ogcs_core::EPS_GUARD;

/// Размер матрицы; границы циклов константны.
/// Matrix size; loop bounds are constant.
const N: usize = 4;

/// Матрица 4×4, построчное хранение: `m[строка][столбец]`.
/// 4×4 matrix, row-major storage: `m[row][column]`.
///
/// Состав полей контрактом не задан и принят минимально работоспособным
/// по D-018 — по образцу `Mat2`.
/// The field layout is not fixed by the contract and is taken minimal-workable
/// per D-018, mirroring `Mat2`.
///
/// # Математика / Math
/// `MATH.md` §15 (Horn): симметричная `N` 4×4, её собственный вектор при
/// наибольшем собственном значении — кватернион поворота.
/// `MATH.md` §15 (Horn): the symmetric 4×4 `N`; its eigenvector for the largest
/// eigenvalue is the rotation quaternion.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет: вырождение даёт `None` (`det` — 0.0), порог `EPS_GUARD`.
/// No panics: degeneracy yields `None` (`det` gives 0.0), threshold `EPS_GUARD`.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Mat4 {
    /// Элементы по строкам. / Elements by rows.
    pub m: [[f64; N]; N],
}

impl Mat4 {
    /// Единичная матрица. / Identity matrix.
    pub fn identity() -> Self {
        let mut m = [[0.0; N]; N];
        for i in 0..N {
            m[i][i] = 1.0;
        }
        Self { m }
    }

    /// Определитель через исключение Гаусса с частичным выбором ведущего:
    /// произведение ведущих элементов со знаком перестановки.
    /// Determinant via Gaussian elimination with partial pivoting: the product
    /// of the pivots times the permutation sign.
    ///
    /// # Ошибки / Errors
    /// Вырождение (pivot `≤ EPS_GUARD` или NaN) даёт `0.0`.
    /// Degeneracy (pivot `≤ EPS_GUARD` or NaN) yields `0.0`.
    pub fn det(self) -> f64 {
        let mut a = self.m;
        let mut sign = 1.0;
        for k in 0..N {
            let mut piv = k;
            for r in (k + 1)..N {
                if a[r][k].abs() > a[piv][k].abs() {
                    piv = r;
                }
            }
            if !(a[piv][k].abs() > EPS_GUARD) {
                return 0.0;
            }
            if piv != k {
                a.swap(k, piv);
                sign = -sign;
            }
            for r in (k + 1)..N {
                let f = a[r][k] / a[k][k];
                for c in k..N {
                    a[r][c] -= f * a[k][c];
                }
            }
        }
        let mut d = sign;
        for i in 0..N {
            d *= a[i][i];
        }
        d
    }

    /// Обратная матрица: столбцы — решения для базисных векторов.
    /// Inverse matrix: the columns are solutions for the basis vectors.
    ///
    /// # Ошибки / Errors
    /// `None` при вырождении. / `None` on degeneracy.
    pub fn inverse(self) -> Option<Self> {
        let mut cols = [Vec4::default(); N];
        for (j, col) in cols.iter_mut().enumerate() {
            let mut e = Vec4::default();
            match j {
                0 => e.x = 1.0,
                1 => e.y = 1.0,
                2 => e.z = 1.0,
                _ => e.w = 1.0,
            }
            *col = self.solve(e)?;
        }
        let mut m = [[0.0; N]; N];
        for (r, row) in m.iter_mut().enumerate() {
            for (c, cell) in row.iter_mut().enumerate() {
                let col = cols[c];
                *cell = match r {
                    0 => col.x,
                    1 => col.y,
                    2 => col.z,
                    _ => col.w,
                };
            }
        }
        Some(Self { m })
    }

    /// Решает `A·x = b`: Гаусс с частичным выбором ведущего, обратная подстановка.
    /// Solves `A·x = b`: Gauss with partial pivoting and back substitution.
    ///
    /// # Сложность / Complexity
    /// O(N³) = O(1), без аллокаций и без рекурсии.
    /// O(N³) = O(1), allocation-free and non-recursive.
    ///
    /// # Ошибки / Errors
    /// `None`, если ведущий элемент по модулю `≤ EPS_GUARD` либо NaN.
    /// `None` if a pivot is `≤ EPS_GUARD` in magnitude or NaN.
    pub fn solve(self, b: Vec4) -> Option<Vec4> {
        let mut a = self.m;
        let mut rhs = [b.x, b.y, b.z, b.w];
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
        Some(Vec4 {
            x: x[0],
            y: x[1],
            z: x[2],
            w: x[3],
        })
    }
}

// Умножение матрицы на вектор. / Matrix–vector product.
impl Mul<Vec4> for Mat4 {
    type Output = Vec4;
    #[inline]
    fn mul(self, v: Vec4) -> Vec4 {
        let c = [v.x, v.y, v.z, v.w];
        let mut out = [0.0; N];
        for (r, cell) in out.iter_mut().enumerate() {
            let mut s = 0.0;
            for j in 0..N {
                s += self.m[r][j] * c[j];
            }
            *cell = s;
        }
        Vec4 {
            x: out[0],
            y: out[1],
            z: out[2],
            w: out[3],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Mat4;
    use crate::vector::vec4::Vec4;
    use ogcs_core::TAU_RELATIVE;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TAU_RELATIVE * (1.0 + b.abs())
    }

    fn sample() -> Mat4 {
        Mat4 {
            m: [
                [4.0, 1.0, 0.0, 0.0],
                [1.0, 3.0, 1.0, 0.0],
                [0.0, 1.0, 2.0, 1.0],
                [0.0, 0.0, 1.0, 5.0],
            ],
        }
    }

    #[test]
    fn mat4_identity_has_unit_determinant() {
        assert!(close(Mat4::identity().det(), 1.0));
    }

    #[test]
    fn mat4_identity_mul_vec_is_identity_map() {
        let v = Vec4 {
            x: 1.0,
            y: -2.0,
            z: 3.0,
            w: 4.0,
        };
        assert_eq!(Mat4::identity() * v, v);
    }

    #[test]
    fn mat4_det_of_diagonal_is_product() {
        let mut m = Mat4::default();
        for (i, d) in [1.0, 2.0, 3.0, 4.0].iter().enumerate() {
            m.m[i][i] = *d;
        }
        assert!(close(m.det(), 24.0));
    }

    #[test]
    fn mat4_det_changes_sign_on_row_swap() {
        let mut m = Mat4::identity();
        m.m.swap(0, 1);
        assert!(close(m.det(), -1.0));
    }

    #[test]
    fn mat4_solve_reconstructs_right_hand_side() {
        let a = sample();
        let x_true = Vec4 {
            x: 1.0,
            y: -1.0,
            z: 2.0,
            w: 0.5,
        };
        let b = a * x_true;
        let x = a.solve(b);
        assert!(x.is_some());
        if let Some(x) = x {
            assert!(close(x.x, x_true.x));
            assert!(close(x.y, x_true.y));
            assert!(close(x.z, x_true.z));
            assert!(close(x.w, x_true.w));
        }
    }

    #[test]
    fn mat4_solve_singular_returns_none() {
        let mut m = Mat4::identity();
        m.m[2] = m.m[0];
        assert!(m
            .solve(Vec4 {
                x: 1.0,
                y: 1.0,
                z: 1.0,
                w: 1.0
            })
            .is_none());
    }

    #[test]
    fn mat4_det_singular_is_zero() {
        let mut m = Mat4::identity();
        m.m[3] = m.m[1];
        assert!(close(m.det(), 0.0));
    }

    #[test]
    fn mat4_inverse_reconstructs_identity() {
        let a = sample();
        let inv = a.inverse();
        assert!(inv.is_some());
        if let Some(inv) = inv {
            let basis = [
                Vec4 {
                    x: 1.0,
                    y: 0.0,
                    z: 0.0,
                    w: 0.0,
                },
                Vec4 {
                    x: 0.0,
                    y: 1.0,
                    z: 0.0,
                    w: 0.0,
                },
                Vec4 {
                    x: 0.0,
                    y: 0.0,
                    z: 1.0,
                    w: 0.0,
                },
                Vec4 {
                    x: 0.0,
                    y: 0.0,
                    z: 0.0,
                    w: 1.0,
                },
            ];
            for e in basis {
                let got = a * (inv * e);
                assert!(close(got.x, e.x));
                assert!(close(got.y, e.y));
                assert!(close(got.z, e.z));
                assert!(close(got.w, e.w));
            }
        }
    }

    #[test]
    fn mat4_default_is_zero_matrix() {
        assert!(close(Mat4::default().det(), 0.0));
        assert!(Mat4::default().inverse().is_none());
    }
}
