// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-model (уровень 3)
// Файл   : src/assembly.rs
// Назначение: сборка — корневое тело, список тел и сопряжения.
// Purpose   : an assembly — root body, body list and mates.
//
// Математика: MATH.md §5 (сопряжения сборок), §7 (жёсткие тела)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::{BodyId, ConstraintId};

/// Сборка: корневое тело, все тела и ограничения-сопряжения между ними.
/// An assembly: the root body, all bodies and mate constraints between them.
///
/// # Детерминизм / Determinism
/// Списки хранятся в порядке добавления. / Lists are kept in insertion order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Assembly {
    /// Корневое (базовое) тело сборки. / The assembly's root (base) body.
    pub root: BodyId,
    /// Все тела сборки, включая корневое. / All assembly bodies, including the root.
    pub bodies: Vec<BodyId>,
    /// Сопряжения (mates) между телами. / Mates between bodies.
    pub mates: Vec<ConstraintId>,
    /// Разрешённая инцидентность сопряжений: пара тел и ограничение.
    /// The resolved mate incidence: the body pair and the constraint.
    ///
    /// Список `mates` хранит только идентификаторы ограничений; чтобы построить
    /// граф тел, вызывающему нужна пара тел каждого сопряжения. Пара хранится здесь,
    /// упорядоченной по возрастанию индекса тела.
    /// The `mates` list holds constraint identifiers only; building the body graph
    /// needs each mate's body pair. The pair lives here, ordered by ascending body index.
    pub mate_pairs: Vec<(BodyId, BodyId, ConstraintId)>,
}

impl Assembly {
    /// Тела сборки в порядке предъявления. / The assembly bodies in presentation order.
    ///
    /// # Детерминизм / Determinism
    /// Порядок совпадает с порядком списка `bodies` (без переупорядочивания).
    /// The order matches the `bodies` list order (no reordering).
    ///
    /// # Сложность / Complexity
    /// O(B), ленивый обход. / O(B), a lazy walk.
    pub fn body_ids(&self) -> impl Iterator<Item = BodyId> + '_ {
        self.bodies.iter().copied()
    }

    /// Сопряжения как тройки `(тело A, тело B, ограничение)`.
    /// The mates as `(body A, body B, constraint)` triples.
    ///
    /// # Детерминизм / Determinism
    /// Порядок совпадает с порядком `mate_pairs`. / The order matches `mate_pairs`.
    ///
    /// # Вырождения / Degeneracies
    /// Без разрешённых пар итератор пуст, даже если `mates` непуст.
    /// Without resolved pairs the iterator is empty even when `mates` is not.
    ///
    /// # Сложность / Complexity
    /// O(M), ленивый обход. / O(M), a lazy walk.
    pub fn mates(&self) -> impl Iterator<Item = (BodyId, BodyId, ConstraintId)> + '_ {
        self.mate_pairs.iter().copied()
    }
}

#[cfg(test)]
mod tests {
    use super::Assembly;
    use ogcs_core::{Arena, BodyTag, ConstraintTag};

    #[test]
    fn assembly_default_is_empty() {
        let a = Assembly::default();
        assert!(a.bodies.is_empty());
        assert!(a.mates.is_empty());
    }

    #[test]
    fn assembly_holds_root_bodies_mates() {
        let mut ba: Arena<BodyTag> = Arena::new();
        let mut ca: Arena<ConstraintTag> = Arena::new();
        let root = ba.insert(BodyTag);
        let part = ba.insert(BodyTag);
        let mate = ca.insert(ConstraintTag);
        let a = Assembly {
            root,
            bodies: vec![root, part],
            mates: vec![mate],
            mate_pairs: vec![(root, part, mate)],
        };
        assert_eq!(a.root, root);
        assert_eq!(a.bodies.len(), 2);
        assert_eq!(a.mates, vec![mate]);
        assert_eq!(a.clone(), a);
    }

    #[test]
    fn assembly_body_ids_follow_declaration_order() {
        let mut ba: Arena<BodyTag> = Arena::new();
        let root = ba.insert(BodyTag);
        let part = ba.insert(BodyTag);
        let a = Assembly {
            root,
            bodies: vec![part, root],
            ..Assembly::default()
        };
        assert_eq!(a.body_ids().collect::<Vec<_>>(), vec![part, root]);
    }

    #[test]
    fn assembly_mates_yield_resolved_pairs_only() {
        let mut ba: Arena<BodyTag> = Arena::new();
        let mut ca: Arena<ConstraintTag> = Arena::new();
        let a_body = ba.insert(BodyTag);
        let b_body = ba.insert(BodyTag);
        let mate = ca.insert(ConstraintTag);
        let empty = Assembly {
            root: a_body,
            bodies: vec![a_body, b_body],
            mates: vec![mate],
            ..Assembly::default()
        };
        assert_eq!(empty.mates().count(), 0);
        let resolved = Assembly {
            root: a_body,
            bodies: vec![a_body, b_body],
            mates: vec![mate],
            mate_pairs: vec![(a_body, b_body, mate)],
        };
        assert_eq!(
            resolved.mates().collect::<Vec<_>>(),
            vec![(a_body, b_body, mate)]
        );
    }
}
