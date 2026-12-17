// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-math (уровень 1)
// Файл   : src/simd.rs
// Назначение: единственная точка SIMD: F64x4 и примитивы с фиксированным порядком суммирования.
// Purpose   : the single SIMD entry point: F64x4 and primitives with a fixed summation order.
//
// Математика: MATH.md §8 (порядок суммирования фиксирован), §19 (горячие блоки 2–6)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); core::simd под feature = "simd".

/// Число полос вектора. / Number of vector lanes.
const LANES: usize = 4;

/// Четыре полосы `f64`: под `feature = "simd"` — `core::simd::f64x4` (nightly),
/// иначе — скалярный эквивалент с тем же порядком операций.
/// Four `f64` lanes: with `feature = "simd"` this is `core::simd::f64x4`
/// (nightly); otherwise a scalar equivalent with the same operation order.
///
/// # Детерминизм / Determinism
/// Результаты побитово совпадают в обоих режимах: умножение поэлементное,
/// суммирование в фиксированном порядке, без фьюзинга `mul_add`.
/// Results are bitwise identical in both modes: element-wise multiplication,
/// fixed-order summation, no fused `mul_add`.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
#[cfg(feature = "simd")]
pub type F64x4 = core::simd::f64x4;

/// Скалярная замена `core::simd::f64x4` (сборка без `feature = "simd"`).
/// Scalar stand-in for `core::simd::f64x4` (build without `feature = "simd"`).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Ошибки / Errors
/// Паник нет: тип-данные фиксированного размера.
/// No panics: a fixed-size data type.
#[cfg(not(feature = "simd"))]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct F64x4 {
    /// Полосы вектора. / The vector lanes.
    pub lanes: [f64; LANES],
}

#[cfg(not(feature = "simd"))]
impl F64x4 {
    /// Строит вектор из массива. / Builds a vector from an array.
    #[inline]
    pub fn from_array(a: [f64; LANES]) -> Self {
        Self { lanes: a }
    }

    /// Возвращает полосы массивом. / Returns the lanes as an array.
    #[inline]
    pub fn to_array(self) -> [f64; LANES] {
        self.lanes
    }
}

/// Поэлементное произведение как массив (SIMD-ветвь).
/// Element-wise product as an array (SIMD branch).
#[cfg(feature = "simd")]
#[inline]
fn lanes_mul(a: F64x4, b: F64x4) -> [f64; LANES] {
    (a * b).to_array()
}

/// Поэлементное произведение как массив (скалярная ветвь).
/// Element-wise product as an array (scalar branch).
#[cfg(not(feature = "simd"))]
#[inline]
fn lanes_mul(a: F64x4, b: F64x4) -> [f64; LANES] {
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = a.lanes[i] * b.lanes[i];
    }
    out
}

/// Скалярное произведение четырёх полос в фиксированном порядке.
/// The dot product of four lanes in a fixed order.
///
/// # Математика / Math
/// `MATH.md` §8: порядок суммирования фиксирован — `((p₀+p₁)+p₂)+p₃`;
/// компенсация здесь не применяется, чтобы SIMD- и скалярная ветви совпадали
/// побитово (компенсированные суммы — `robust::summation`).
/// `MATH.md` §8: the summation order is fixed — `((p₀+p₁)+p₂)+p₃`; compensation
/// is deliberately not applied so the SIMD and scalar branches match bitwise
/// (compensated sums live in `robust::summation`).
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
///
/// # Сложность / Complexity
/// O(1), без аллокаций. / O(1), allocation-free.
#[inline]
pub fn dot4(a: F64x4, b: F64x4) -> f64 {
    let p = lanes_mul(a, b);
    ((p[0] + p[1]) + p[2]) + p[3]
}

/// Поэлементное `a·b + c` без фьюзинга (SIMD-ветвь).
/// Element-wise `a·b + c` without fusion (SIMD branch).
///
/// # Детерминизм / Determinism
/// Умножение и сложение разделены: результат побитово равен скалярной ветви.
/// Multiplication and addition are separate: the result is bitwise equal to the
/// scalar branch.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
#[cfg(feature = "simd")]
#[inline]
pub fn mul_add4(a: F64x4, b: F64x4, c: F64x4) -> F64x4 {
    let p = lanes_mul(a, b);
    let cc = c.to_array();
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = p[i] + cc[i];
    }
    F64x4::from_array(out)
}

/// Поэлементное `a·b + c` без фьюзинга (скалярная ветвь).
/// Element-wise `a·b + c` without fusion (scalar branch).
///
/// # Детерминизм / Determinism
/// Тот же порядок операций, что и в SIMD-ветви.
/// The same operation order as in the SIMD branch.
///
/// # Единицы / Units
/// Безразмерные внутренние величины. / Dimensionless internal quantities.
#[cfg(not(feature = "simd"))]
#[inline]
pub fn mul_add4(a: F64x4, b: F64x4, c: F64x4) -> F64x4 {
    let p = lanes_mul(a, b);
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = p[i] + c.lanes[i];
    }
    F64x4::from_array(out)
}

#[cfg(test)]
mod tests {
    use super::{dot4, mul_add4, F64x4};

    #[test]
    fn f64x4_array_roundtrip_preserves_bits() {
        let a = [1.0, -2.0, 3.5, 4.25];
        let v = F64x4::from_array(a);
        let back = v.to_array();
        for i in 0..4 {
            assert_eq!(a[i].to_bits(), back[i].to_bits());
        }
    }

    #[test]
    fn dot4_matches_fixed_order_reference() {
        let a = [1.0, 2.0, 3.0, 4.0];
        let b = [-1.0, 0.5, 2.0, -0.25];
        let got = dot4(F64x4::from_array(a), F64x4::from_array(b));
        let want = ((a[0] * b[0] + a[1] * b[1]) + a[2] * b[2]) + a[3] * b[3];
        assert_eq!(got.to_bits(), want.to_bits());
    }

    #[test]
    fn dot4_of_zero_vectors_is_zero() {
        let z = F64x4::from_array([0.0; 4]);
        assert_eq!(dot4(z, z).to_bits(), 0.0f64.to_bits());
    }

    #[test]
    fn dot4_of_ones_is_lane_count() {
        let o = F64x4::from_array([1.0; 4]);
        let got = dot4(o, o);
        assert!((got - 4.0).abs() <= 1.0e-12);
    }

    #[test]
    fn mul_add4_matches_elementwise_reference() {
        let a = [1.0, 2.0, 3.0, 4.0];
        let b = [2.0, -1.0, 0.5, 4.0];
        let c = [0.5, 0.25, -1.0, 2.0];
        let got = mul_add4(
            F64x4::from_array(a),
            F64x4::from_array(b),
            F64x4::from_array(c),
        )
        .to_array();
        for i in 0..4 {
            let want = a[i] * b[i] + c[i];
            assert_eq!(got[i].to_bits(), want.to_bits());
        }
    }

    #[test]
    fn mul_add4_with_zero_addend_equals_product() {
        let a = [1.5, -2.5, 3.5, 4.5];
        let b = [2.0, 2.0, 2.0, 2.0];
        let z = F64x4::from_array([0.0; 4]);
        let got = mul_add4(F64x4::from_array(a), F64x4::from_array(b), z).to_array();
        for i in 0..4 {
            assert_eq!(got[i].to_bits(), (a[i] * b[i]).to_bits());
        }
    }

    #[test]
    fn f64x4_default_is_zero() {
        let v = F64x4::default();
        let a = v.to_array();
        for x in a {
            assert_eq!(x.to_bits(), 0.0f64.to_bits());
        }
    }
}
