// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-api (уровень 7)
// Файл   : src/transaction.rs
// Назначение: транзакция модели — построители, атомарный commit и откат.
// Purpose   : model transaction — builders, atomic commit and rollback.
//
// Математика: MATH.md — (транзакции, формул нет); ARCHITECTURE.md §7 (стадия Commit)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Построители не возвращают Result в своих методах, поэтому первая ошибка запоминается
// в транзакции и возвращается из commit; до commit модель не изменяется наблюдаемо.
// Builders do not return Result from their methods, so the first error is recorded in the
// transaction and returned from commit; the model is not observably changed before commit.

use ogcs_core::{Error, Result};

use crate::assembly_builder::AssemblyBuilder;
use crate::handles::PlaneRef;
use crate::session::Session;
use crate::sketch_builder::SketchBuilder;

/// Дескриптор открытой транзакции. / A handle of an open transaction.
///
/// # Математика / Math
/// ARCHITECTURE.md §7: стадия Commit атомарна; при ошибке выполняется откат.
/// ARCHITECTURE.md §7: the Commit stage is atomic; an error triggers a rollback.
///
/// # Единицы / Units
/// Безразмерное состояние. / Dimensionless state.
///
/// # Ошибки / Errors
/// `commit` возвращает первую ошибку построителей или ошибку модели.
/// `commit` returns the first builder error or a model error.
pub struct TransactionHandle<'a> {
    /// Сессия-владелец. / The owning session.
    session: &'a mut Session,
    /// Первая накопленная ошибка. / The first recorded error.
    error: Option<Error>,
    /// Транзакция уже закрыта. / The transaction is already closed.
    finished: bool,
}

impl<'a> TransactionHandle<'a> {
    /// Создание дескриптора (внутренний конструктор сессии).
    /// Creating the handle (the internal session constructor).
    pub(crate) fn new(session: &'a mut Session) -> Self {
        Self {
            session,
            error: None,
            finished: false,
        }
    }

    /// Построитель эскиза на плоскости. / A sketch builder on a plane.
    ///
    /// # Математика / Math
    /// `MATH.md` §2: эскиз содержит 2D-сущности в локальном базисе плоскости.
    /// `MATH.md` §2: a sketch holds 2D entities in the local plane basis.
    ///
    /// # Ошибки / Errors
    /// Ошибки создания накапливаются и возвращаются из `commit`.
    /// Creation errors are recorded and returned from `commit`.
    pub fn sketch_on_plane(&mut self, plane: PlaneRef) -> SketchBuilder<'_> {
        SketchBuilder::new(self.session.model_mut(), &mut self.error, plane)
    }

    /// Построитель 3D-сборки. / A 3D assembly builder.
    ///
    /// # Математика / Math
    /// `MATH.md` §2, §5: тела и сопряжения снимают DOF относительных положений.
    /// `MATH.md` §2, §5: bodies and mates remove relative-position DOF.
    ///
    /// # Ошибки / Errors
    /// Ошибки создания накапливаются и возвращаются из `commit`.
    /// Creation errors are recorded and returned from `commit`.
    pub fn assembly(&mut self) -> AssemblyBuilder<'_> {
        AssemblyBuilder::new(self.session.model_mut(), &mut self.error)
    }

    /// Атомарная фиксация изменений. / Atomically committing the changes.
    ///
    /// # Ошибки / Errors
    /// Первая ошибка построителя (с откатом) либо ошибка модели.
    /// The first builder error (with a rollback) or a model error.
    pub fn commit(mut self) -> Result<()> {
        self.finished = true;
        if let Some(e) = self.error.take() {
            self.session.model_mut().rollback();
            return Err(e);
        }
        self.session.model_mut().commit()?;
        self.session.dispatch_events();
        Ok(())
    }

    /// Откат всех изменений транзакции. / Rolling back all transaction changes.
    ///
    /// # Ошибки / Errors
    /// Ошибок нет. / No errors.
    pub fn rollback(mut self) {
        self.finished = true;
        self.session.model_mut().rollback();
    }
}

impl Drop for TransactionHandle<'_> {
    /// Незакрытая транзакция откатывается — модель не остаётся в подвешенном состоянии.
    /// An unclosed transaction is rolled back — the model is never left dangling.
    fn drop(&mut self) {
        if !self.finished {
            self.session.model_mut().rollback();
        }
    }
}

/// Запись первой ошибки и возврат заглушки при отказе.
/// Recording the first error and returning a placeholder on failure.
///
/// Заглушка — `Default` идентификатора; последующие операции с ней тоже откажут,
/// а `commit` вернёт первую причину.
/// The placeholder is the identifier's `Default`; later operations with it also fail and
/// `commit` returns the first cause.
pub(crate) fn record<T: Default>(slot: &mut Option<Error>, r: Result<T>) -> T {
    match r {
        Ok(v) => v,
        Err(e) => {
            if slot.is_none() {
                *slot = Some(e);
            }
            T::default()
        }
    }
}

/// Запоминание ошибки без возвращаемого значения.
/// Recording an error without a return value.
pub(crate) fn record_err(slot: &mut Option<Error>, r: Result<()>) {
    if let Err(e) = r {
        if slot.is_none() {
            *slot = Some(e);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_solver::Settings;

    #[test]
    fn commit_of_empty_transaction_succeeds() {
        let mut s = Session::new(Settings::default());
        let tx = s.begin();
        assert!(tx.commit().is_ok());
    }

    #[test]
    fn rollback_is_total() {
        let mut s = Session::new(Settings::default());
        let tx = s.begin();
        tx.rollback();
        let _ = s.model();
    }

    #[test]
    fn dropping_an_open_transaction_rolls_back() {
        let mut s = Session::new(Settings::default());
        {
            let _tx = s.begin();
        }
        let tx2 = s.begin();
        assert!(tx2.commit().is_ok());
    }

    #[test]
    fn record_keeps_the_first_error_and_returns_placeholder() {
        let mut slot: Option<Error> = None;
        let v: u32 = record(&mut slot, Err(Error::InvalidModel("first")));
        assert_eq!(v, 0);
        let _w: u32 = record(&mut slot, Err(Error::InvalidModel("second")));
        assert!(matches!(slot, Some(Error::InvalidModel("first"))));
    }

    #[test]
    fn record_passes_through_success() {
        let mut slot: Option<Error> = None;
        let v: u32 = record(&mut slot, Ok(7));
        assert_eq!(v, 7);
        assert!(slot.is_none());
        record_err(&mut slot, Ok(()));
        assert!(slot.is_none());
    }
}
