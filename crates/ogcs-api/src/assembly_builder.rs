// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/assembly_builder.rs
// Назначение: построение 3D-сборок — тела, привязки и сопряжения.
// Purpose   : 3D assembly construction — bodies, attachments and mates.
//
// Математика: MATH.md §2 (Body — ссылка на frame, 6 DOF), §5 (сопряжения и снимаемые DOF),
//             §7 (повороты через кватернион)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение 1: варианты ConstraintKind::{Insert, Revolute, Slider, Lock, Gear} соответствуют
//              каталогу MATH.md §5; сопряжения создаются через Model::add_mate по BodyId.
// Assumption 1: the listed ConstraintKind variants match the §5 catalog; mates are created
//              through Model::add_mate keyed by BodyId.
// Допущение 2: Transform3 имеет Default (единичное преобразование) — используется в тестах.
// Assumption 2: Transform3 implements Default (the identity transform) — used in tests.
// Допущение 3: AssemblyHandle хранит первое (корневое) тело сборки.
// Assumption 3: AssemblyHandle stores the first (root) body of the assembly.

use ogcs_constraints::ConstraintKind;
use ogcs_core::{BodyId, Error, Result};
use ogcs_math::Transform3;
use ogcs_model::Model;

use crate::handles::{BodyHandle, ConstraintHandle, EntityHandle};
use crate::session::check_finite;
use crate::transaction::{record, record_err};

/// Дескриптор сборки (корневое тело). / An assembly handle (its root body).
///
/// # Математика / Math
/// `MATH.md` §2: тело ссылается на frame и не имеет собственных параметров.
/// `MATH.md` §2: a body references a frame and has no own parameters.
///
/// # Единицы / Units
/// Безразмерный идентификатор. / A dimensionless identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct AssemblyHandle(pub(crate) BodyId);

/// Построитель 3D-сборки. / A 3D assembly builder.
///
/// # Математика / Math
/// `MATH.md` §5: `Insert`/`Revolute` снимают 5 DOF, `Slider` — 5, `Lock` — 6,
/// `Gear` — 1 (`wrap(θ_a−θ_a⁰) − k·wrap(θ_b−θ_b⁰)`).
/// `MATH.md` §5: `Insert`/`Revolute` remove 5 DOF, `Slider` — 5, `Lock` — 6,
/// `Gear` — 1 (`wrap(θ_a−θ_a⁰) − k·wrap(θ_b−θ_b⁰)`).
///
/// # Единицы / Units
/// Преобразования — внутренние безразмерные; передаточное отношение безразмерно.
/// Transforms are internal dimensionless; the gear ratio is dimensionless.
///
/// # Ошибки / Errors
/// Ошибки создания накапливаются и возвращаются из `TransactionHandle::commit`;
/// `attach` возвращает ошибку сразу.
/// Creation errors are recorded and returned from `TransactionHandle::commit`;
/// `attach` returns errors immediately.
pub struct AssemblyBuilder<'a> {
    /// Модель транзакции. / The transaction model.
    model: &'a mut Model,
    /// Слот первой ошибки транзакции. / The transaction's first-error slot.
    error: &'a mut Option<Error>,
    /// Корневое тело сборки. / The root body of the assembly.
    root: Option<BodyId>,
}

impl<'a> AssemblyBuilder<'a> {
    /// Создание построителя (внутренний конструктор транзакции).
    /// Creating the builder (the internal transaction constructor).
    pub(crate) fn new(model: &'a mut Model, error: &'a mut Option<Error>) -> Self {
        Self {
            model,
            error,
            root: None,
        }
    }

    /// Тело с заданным размещением. / A body with the given placement.
    ///
    /// # Математика / Math
    /// `MATH.md` §2, §7: frame — перенос 3 + кватернион, 6 DOF.
    /// `MATH.md` §2, §7: a frame — translation 3 plus a quaternion, 6 DOF.
    pub fn body(&mut self, frame: Transform3) -> BodyHandle {
        let r = self.model.add_body(frame);
        let id = record(self.error, r);
        if self.root.is_none() {
            self.root = Some(id);
        }
        BodyHandle(id)
    }

    /// Привязка сущности к телу. / Attaching an entity to a body.
    ///
    /// # Ошибки / Errors
    /// `DanglingRef`/`InvalidModel` — неизвестное тело или сущность.
    /// `DanglingRef`/`InvalidModel` — an unknown body or entity.
    pub fn attach(&mut self, b: BodyHandle, e: EntityHandle) -> Result<()> {
        self.model.attach(b.0, e.0)
    }

    /// Сопряжение «вставка» (совпадение точек и осей).
    /// The insert mate (coincident points and axes).
    ///
    /// # Математика / Math
    /// `MATH.md` §5: 3 + 2 невязки, снимает 5 DOF. / 3 + 2 residuals, removes 5 DOF.
    pub fn insert(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle {
        self.mate(ConstraintKind::Insert, a, b, &[])
    }

    /// Шарнир (вращательное сопряжение). / The revolute (hinge) mate.
    ///
    /// # Математика / Math
    /// `MATH.md` §5: 5 невязок, остаётся вращение вокруг оси.
    /// `MATH.md` §5: 5 residuals, rotation about the axis remains.
    pub fn revolute(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle {
        self.mate(ConstraintKind::Revolute, a, b, &[])
    }

    /// Призматическое сопряжение (ползун). / The prismatic (slider) mate.
    ///
    /// # Математика / Math
    /// `MATH.md` §5: 5 невязок, остаётся сдвиг вдоль оси.
    /// `MATH.md` §5: 5 residuals, translation along the axis remains.
    pub fn slider(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle {
        self.mate(ConstraintKind::Slider, a, b, &[])
    }

    /// Жёсткая фиксация относительного положения. / Rigid locking of the relative placement.
    ///
    /// # Математика / Math
    /// `MATH.md` §5: `Lock` — относительное преобразование постоянно, 6 невязок.
    /// `MATH.md` §5: `Lock` — the relative transform is constant, 6 residuals.
    pub fn lock(&mut self, a: BodyHandle, b: BodyHandle) -> ConstraintHandle {
        self.mate(ConstraintKind::Lock, a, b, &[])
    }

    /// Зубчатая связь с передаточным отношением. / A gear relation with a transmission ratio.
    ///
    /// # Математика / Math
    /// `MATH.md` §5: `wrap(θ_a−θ_a⁰) − k·wrap(θ_b−θ_b⁰)`, 1 невязка, 1 DOF.
    /// `MATH.md` §5: `wrap(θ_a−θ_a⁰) − k·wrap(θ_b−θ_b⁰)`, 1 residual, 1 DOF.
    ///
    /// # Единицы / Units
    /// `ratio` безразмерно и не равно нулю; знак задаёт направление.
    /// `ratio` is dimensionless and non-zero; its sign sets the direction.
    pub fn gear(&mut self, a: BodyHandle, b: BodyHandle, ratio: f64) -> ConstraintHandle {
        let mut k = ratio;
        if check_finite(ratio, "api: non-finite gear ratio").is_err() || ratio == 0.0 {
            record_err(
                self.error,
                Err(Error::InvalidModel(
                    "api: gear ratio must be finite and non-zero",
                )),
            );
            k = 1.0;
        }
        self.mate(ConstraintKind::Gear, a, b, &[k])
    }

    /// Завершение сборки: возврат корневого тела.
    /// Finishing the assembly: returning the root body.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет; накопленные ошибки вернёт `commit`.
    /// No errors; the recorded errors are returned by `commit`.
    pub fn finish(self) -> AssemblyHandle {
        AssemblyHandle(self.root.unwrap_or_default())
    }

    /// Создание сопряжения с накоплением ошибки. / Creating a mate while recording errors.
    fn mate(
        &mut self,
        kind: ConstraintKind,
        a: BodyHandle,
        b: BodyHandle,
        values: &[f64],
    ) -> ConstraintHandle {
        let r = self.model.add_mate(kind, &[a.0, b.0], values);
        ConstraintHandle(record(self.error, r))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::handles::PlaneRef;
    use crate::session::Session;
    use ogcs_solver::Settings;

    #[test]
    fn bodies_and_mates_are_created_and_committed() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut ab = tx.assembly();
        let b1 = ab.body(Transform3::default());
        let b2 = ab.body(Transform3::default());
        let _m1 = ab.revolute(b1, b2);
        let _m2 = ab.lock(b1, b2);
        let root = ab.finish();
        assert_eq!(root.0, b1.0);
        assert!(tx.commit().is_ok());
    }

    #[test]
    fn zero_gear_ratio_is_rejected_on_commit() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut ab = tx.assembly();
        let b1 = ab.body(Transform3::default());
        let b2 = ab.body(Transform3::default());
        let _g = ab.gear(b1, b2, 0.0);
        let _h = ab.finish();
        assert!(tx.commit().is_err());
    }

    #[test]
    fn negative_gear_ratio_is_allowed() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut ab = tx.assembly();
        let b1 = ab.body(Transform3::default());
        let b2 = ab.body(Transform3::default());
        let _g = ab.gear(b1, b2, -2.5);
        let _h = ab.finish();
        assert!(tx.commit().is_ok());
    }

    #[test]
    fn attach_of_unknown_entity_is_rejected() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let mut ab = tx.assembly();
        let b1 = ab.body(Transform3::default());
        let r = ab.attach(b1, EntityHandle(Default::default()));
        assert!(r.is_err());
        let _h = ab.finish();
        tx.rollback();
    }

    #[test]
    fn empty_assembly_finish_returns_placeholder_root() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        let ab = tx.assembly();
        let h = ab.finish();
        assert_eq!(h.0, BodyId::default());
        assert!(tx.commit().is_ok());
    }

    #[test]
    fn assembly_and_sketch_share_one_transaction() {
        let mut s = Session::new(Settings::default());
        let mut tx = s.begin();
        {
            let mut sk = tx.sketch_on_plane(PlaneRef::XY);
            let _p = sk.point(0.0, 0.0);
            let _h = sk.finish();
        }
        let mut ab = tx.assembly();
        let _b = ab.body(Transform3::default());
        let _h = ab.finish();
        assert!(tx.commit().is_ok());
    }
}
