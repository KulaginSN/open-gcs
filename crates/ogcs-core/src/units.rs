// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/units.rs
// Назначение: единицы длины и угла; внутри всё безразмерное (мм, рад).
// Purpose   : length and angle units; everything internal is dimensionless (mm, rad).
//
// Математика: MATH.md §1 (конверсия на границе API), §3 (масштабирование к единицам длины)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0.

/// Миллиметров в сантиметре (определение СИ). / Millimetres per centimetre (SI definition).
const MM_PER_CM: f64 = 10.0;
/// Миллиметров в метре (определение СИ). / Millimetres per metre (SI definition).
const MM_PER_M: f64 = 1000.0;
/// Миллиметров в дюйме (точное определение 1959 г.).
/// Millimetres per inch (exact 1959 definition).
const MM_PER_INCH: f64 = 25.4;
/// Миллиметров в футе: 12 дюймов. / Millimetres per foot: 12 inches.
const MM_PER_FOOT: f64 = 12.0 * MM_PER_INCH;
/// Радиан в градусе: π/180. / Radians per degree: π/180.
const RAD_PER_DEG: f64 = core::f64::consts::PI / 180.0;
/// Коэффициент внутренней единицы (мм и рад) — единица.
/// Factor of the internal unit (mm and rad) — one.
const INTERNAL_FACTOR: f64 = 1.0;

/// Единица длины на границе API. / Length unit at the API boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LengthUnit {
    /// Миллиметр — внутренняя единица. / Millimetre — the internal unit.
    Mm,
    /// Сантиметр. / Centimetre.
    Cm,
    /// Метр. / Metre.
    M,
    /// Дюйм. / Inch.
    Inch,
    /// Фут. / Foot.
    Foot,
}

/// Единица угла на границе API. / Angle unit at the API boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AngleUnit {
    /// Радиан — внутренняя единица. / Radian — the internal unit.
    Rad,
    /// Градус. / Degree.
    Deg,
}

/// Длина в единицах пользователя; внутри хранится безразмерной (мм).
/// Length in user units; stored dimensionless internally (mm).
///
/// # Единицы / Units
/// Значение трактуется в тех единицах, что переданы в `to_internal`.
/// The value is interpreted in the units passed to `to_internal`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Length(f64);

/// Угол в единицах пользователя; внутри хранится в радианах.
/// Angle in user units; stored in radians internally.
///
/// # Единицы / Units
/// Значение трактуется в тех единицах, что переданы в `to_internal`.
/// The value is interpreted in the units passed to `to_internal`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Angle(f64);

/// Множитель перевода длины во внутренние единицы (мм).
/// Factor converting a length into internal units (mm).
fn length_factor(u: LengthUnit) -> f64 {
    match u {
        LengthUnit::Mm => INTERNAL_FACTOR,
        LengthUnit::Cm => MM_PER_CM,
        LengthUnit::M => MM_PER_M,
        LengthUnit::Inch => MM_PER_INCH,
        LengthUnit::Foot => MM_PER_FOOT,
    }
}

/// Множитель перевода угла во внутренние единицы (рад).
/// Factor converting an angle into internal units (rad).
fn angle_factor(u: AngleUnit) -> f64 {
    match u {
        AngleUnit::Rad => INTERNAL_FACTOR,
        AngleUnit::Deg => RAD_PER_DEG,
    }
}

impl Length {
    /// Создаёт длину числом в единицах пользователя.
    /// Creates a length from a number in user units.
    #[inline]
    pub const fn new(value: f64) -> Self {
        Self(value)
    }

    /// Сырое число в исходных единицах. / Raw number in the original units.
    #[inline]
    pub const fn value(self) -> f64 {
        self.0
    }

    /// Переводит во внутренние единицы (мм): `v · factor(u)`.
    /// Converts to internal units (mm): `v · factor(u)`.
    ///
    /// # Математика / Math
    /// `MATH.md` §1: конверсия только на границе API.
    /// `MATH.md` §1: conversion happens at the API boundary only.
    #[inline]
    pub fn to_internal(self, u: LengthUnit) -> f64 {
        self.0 * length_factor(u)
    }

    /// Строит длину из внутренних единиц (мм): `v / factor(u)`.
    /// Builds a length from internal units (mm): `v / factor(u)`.
    ///
    /// # Ошибки / Errors
    /// Делитель — ненулевая константа, проверка не требуется; NaN проходит насквозь.
    /// The divisor is a non-zero constant, no check needed; NaN passes through.
    #[inline]
    pub fn from_internal(v: f64, u: LengthUnit) -> Self {
        Self(v / length_factor(u))
    }
}

impl Angle {
    /// Создаёт угол числом в единицах пользователя.
    /// Creates an angle from a number in user units.
    #[inline]
    pub const fn new(value: f64) -> Self {
        Self(value)
    }

    /// Сырое число в исходных единицах. / Raw number in the original units.
    #[inline]
    pub const fn value(self) -> f64 {
        self.0
    }

    /// Переводит во внутренние единицы (рад). / Converts to internal units (rad).
    #[inline]
    pub fn to_internal(self, u: AngleUnit) -> f64 {
        self.0 * angle_factor(u)
    }

    /// Строит угол из внутренних единиц (рад). / Builds an angle from internal units (rad).
    #[inline]
    pub fn from_internal(v: f64, u: AngleUnit) -> Self {
        Self(v / angle_factor(u))
    }
}

#[cfg(test)]
mod tests {
    use super::{Angle, AngleUnit, Length, LengthUnit};
    use core::f64::consts::PI;

    /// Относительный допуск конверсий. / Relative tolerance of conversions.
    const TOL_REL: f64 = 1.0e-12;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= TOL_REL * (1.0 + b.abs())
    }

    #[test]
    fn length_mm_is_internal_identity() {
        let l = Length::new(40.0);
        assert!(close(l.to_internal(LengthUnit::Mm), 40.0));
        assert!(close(l.value(), 40.0));
    }

    #[test]
    fn length_units_convert_to_mm() {
        assert!(close(Length::new(1.0).to_internal(LengthUnit::Cm), 10.0));
        assert!(close(Length::new(1.0).to_internal(LengthUnit::M), 1000.0));
        assert!(close(Length::new(1.0).to_internal(LengthUnit::Inch), 25.4));
        assert!(close(Length::new(1.0).to_internal(LengthUnit::Foot), 304.8));
    }

    #[test]
    fn length_roundtrip_all_units() {
        for u in [
            LengthUnit::Mm,
            LengthUnit::Cm,
            LengthUnit::M,
            LengthUnit::Inch,
            LengthUnit::Foot,
        ] {
            let internal = Length::new(3.25).to_internal(u);
            let back = Length::from_internal(internal, u);
            assert!(close(back.value(), 3.25));
        }
    }

    #[test]
    fn angle_deg_converts_to_radians() {
        assert!(close(Angle::new(180.0).to_internal(AngleUnit::Deg), PI));
        assert!(close(Angle::new(1.0).to_internal(AngleUnit::Rad), 1.0));
    }

    #[test]
    fn angle_roundtrip_all_units() {
        for u in [AngleUnit::Rad, AngleUnit::Deg] {
            let internal = Angle::new(37.5).to_internal(u);
            let back = Angle::from_internal(internal, u);
            assert!(close(back.value(), 37.5));
        }
    }

    #[test]
    fn units_pass_nan_through_without_panic() {
        let l = Length::new(f64::NAN).to_internal(LengthUnit::Mm);
        assert!(l.is_nan());
        let a = Angle::from_internal(f64::NAN, AngleUnit::Deg).value();
        assert!(a.is_nan());
    }
}
