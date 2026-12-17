// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-branch (уровень 5)
// Файл   : src/chirality.rs
// Назначение: хиральность 3D-конфигурации: определитель преобразования и тетраэдры.
// Purpose   : 3D chirality: transform determinant and tetrahedron signs.
//
// Математика: MATH.md §16 (хиральность 3D), §8 (orient3d), §7 (кватернионы), §20 (EPS_GUARD)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: `Transform3::determinant() -> f64` — единственный аксессор, необходимый
// для хиральности; при хранении единичного кватерниона (D-015) определитель равен +1,
// отражение даёт −1, вырождение — 0.
// Assumption: `Transform3::determinant() -> f64` is the only accessor needed for
// chirality; with unit-quaternion storage (D-015) the determinant is +1, a reflection
// gives −1, degeneracy gives 0.

use ogcs_math::{orient3d_sign, Sign, Transform3, Vec3};

/// Защита от деления на машинный ноль. / Guard against division by machine zero.
/// `MATH.md` §20: `EPS_GUARD = 1e-300`.
const EPS_GUARD: f64 = 1e-300;

/// Хиральность преобразования: знак определителя.
/// Handedness of a transform: the sign of the determinant.
///
/// # Математика / Math
/// `MATH.md` §16: хиральность 3D — знак определителя frame; `MATH.md` §7:
/// единичный кватернион задаёт собственный поворот (`det = +1`).
/// `MATH.md` §16: 3D chirality is the sign of the frame determinant; `MATH.md` §7:
/// a unit quaternion is a proper rotation (`det = +1`).
///
/// # Единицы / Units
/// Определитель безразмерен. / The determinant is dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: неконечный или нулевой определитель даёт `Sign::Zero`.
/// Returns no errors: a non-finite or zero determinant yields `Sign::Zero`.
pub fn handedness(f: &Transform3) -> Sign {
    let d = f.determinant();
    if !d.is_finite() || d.abs() <= EPS_GUARD {
        return Sign::Zero;
    }
    if d > 0.0 {
        Sign::Pos
    } else {
        Sign::Neg
    }
}

/// Знак ориентации тетраэдра `abcd`.
/// Orientation sign of tetrahedron `abcd`.
///
/// # Математика / Math
/// `MATH.md` §8: `orient3d` — адаптивный точный предикат; `MATH.md` §16:
/// знак тетраэдра входит в подпись хиральности.
/// `MATH.md` §8: `orient3d` is an adaptive exact predicate; `MATH.md` §16: the
/// tetrahedron sign is part of the chirality signature.
///
/// # Единицы / Units
/// Безразмерные координаты. / Dimensionless coordinates.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: компланарность даёт `Sign::Zero`.
/// Returns no errors: coplanarity yields `Sign::Zero`.
pub fn tetrahedron_sign(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Sign {
    orient3d_sign(a, b, c, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positive_tetrahedron_is_positive() {
        let s = tetrahedron_sign(
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        );
        assert!(matches!(s, Sign::Pos));
    }

    #[test]
    fn mirrored_tetrahedron_is_negative() {
        let s = tetrahedron_sign(
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        assert!(matches!(s, Sign::Neg));
    }

    #[test]
    fn coplanar_tetrahedron_is_zero() {
        let s = tetrahedron_sign(
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
        );
        assert!(matches!(s, Sign::Zero));
    }

    #[test]
    fn identity_transform_is_right_handed() {
        let f = Transform3::identity();
        assert!(matches!(handedness(&f), Sign::Pos));
    }
}
