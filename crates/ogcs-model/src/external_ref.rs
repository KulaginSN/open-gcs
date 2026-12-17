// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/external_ref.rs
// Назначение: проецированная внешняя ссылка — замороженное преобразование источника.
// Purpose   : a projected external reference — the source's frozen transform.
//
// Математика: MATH.md §7 (жёсткое преобразование), §2 (проекции эскизов)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core, ogcs-math.

use ogcs_core::EntityId;
use ogcs_math::Transform3;

/// Внешняя ссылка на сущность другой детали: источник и его неподвижное
/// («замороженное») преобразование на момент проекции.
/// An external reference to another part's entity: the source and its immobile
/// ("frozen") transform at projection time.
///
/// # Единицы / Units
/// `frozen.trans` — внутренние единицы длины (мм); поворот безразмерный.
/// `frozen.trans` in internal length units (mm); the rotation is dimensionless.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExternalRef {
    /// Сущность-источник ссылки. / The referenced source entity.
    pub source: EntityId,
    /// Замороженное преобразование источника. / The source's frozen transform.
    pub frozen: Transform3,
}

#[cfg(test)]
mod tests {
    use super::ExternalRef;
    use ogcs_core::{Arena, EntityTag};
    use ogcs_math::Transform3;

    #[test]
    fn external_ref_holds_source_and_transform() {
        let mut a: Arena<EntityTag> = Arena::new();
        let src = a.insert(EntityTag);
        let r = ExternalRef {
            source: src,
            frozen: Transform3::default(),
        };
        assert_eq!(r.source, src);
        assert_eq!(r.frozen, Transform3::default());
        assert_eq!(r.clone(), r);
    }

    #[test]
    fn external_ref_is_copy() {
        let mut a: Arena<EntityTag> = Arena::new();
        let src = a.insert(EntityTag);
        let r = ExternalRef {
            source: src,
            frozen: Transform3::default(),
        };
        let copy = r;
        assert_eq!(r, copy);
    }
}
