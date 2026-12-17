// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-branch (уровень 5)
// Файл   : src/flip_detection.rs
// Назначение: обнаружение переворота конфигурации и решение о реакции.
// Purpose   : detection of a configuration flip and the reaction decision.
//
// Математика: MATH.md §16 (переворот: подпись до ≠ после → Retry либо Rollback)
// Зависимости: только нижележащие уровни плюс `ogcs-numeric` по контракту модуля
//              (см. Cargo.toml, ARCHITECTURE.md §3)
//
// Допущения:
// 1) `RestartPolicy: Default` — состав вариантов не прислан; политика по умолчанию
//    задаётся владельцем типа (`ogcs-numeric`).
// 2) Идентификаторы сущностей в подпись не входят, поэтому `Flip::entities` пуст и
//    заполняется вызывающим (`ogcs-solver`) по своим данным.
// 3) Класс переворота выводится из ranges подписи: полное инвертирование всех
//    семантических битов — `Mirror`; только 3D-биты — `Chirality`; иначе
//    `Orientation`. `TangentSide` возникает у вызывающего: сторона касания в
//    `compute_signature` не передаётся (нет данных об ограничениях).
// Assumptions:
// 1) `RestartPolicy: Default` — the variant list was not provided; the default policy
//    is defined by the type owner (`ogcs-numeric`).
// 2) Entity identifiers are not part of the signature, so `Flip::entities` is empty
//    and is filled by the caller (`ogcs-solver`) from its own data.
// 3) The flip class is derived from the signature ranges: inversion of all semantic
//    bits is `Mirror`; only 3D bits is `Chirality`; otherwise `Orientation`.
//    `TangentSide` is produced by the caller: tangent sides are not passed to
//    `compute_signature` (no constraint data there).

use ogcs_core::Ids;
use ogcs_numeric::RestartPolicy;

use crate::signature::{bit_at, read_header, signatures_differ, BranchSignature, HEADER_BITS};

/// Вид переворота. / Flip kind.
///
/// # Математика / Math
/// `MATH.md` §16: смена знака ориентации, стороны касания, хиральности либо
/// полное зеркаление конфигурации.
/// `MATH.md` §16: a change of orientation sign, tangent side, chirality, or a full
/// mirror of the configuration.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FlipKind {
    /// Смена знака orient2d. / Change of an orient2d sign.
    Orientation,
    /// Смена стороны касания. / Change of a tangent side.
    TangentSide,
    /// Смена хиральности 3D. / Change of 3D chirality.
    Chirality,
    /// Полное зеркаление. / Full mirroring.
    Mirror,
}

/// Обнаруженный переворот. / Detected flip.
///
/// # Единицы / Units
/// Безразмерные идентификаторы. / Dimensionless identifiers.
#[derive(Clone, Debug)]
pub struct Flip {
    /// Затронутые сущности (заполняет вызывающий). / Affected entities (filled by the caller).
    pub entities: Ids,
    /// Вид переворота. / Flip kind.
    pub kind: FlipKind,
}

/// Реакция на переворот. / Reaction to a flip.
///
/// # Математика / Math
/// `MATH.md` §16: `Retry(RestartPolicy)` либо `Rollback`; при отключённой проверке
/// ветвей переворот принимается.
/// `MATH.md` §16: `Retry(RestartPolicy)` or `Rollback`; with branch verification
/// disabled the flip is accepted.
#[derive(Clone, Debug)]
pub enum FlipAction {
    /// Принять результат. / Accept the result.
    Accept,
    /// Повторить блок с политикой перезапуска. / Retry the block with a restart policy.
    Retry(RestartPolicy),
    /// Откатить блок к прежнему состоянию. / Roll the block back to the previous state.
    Rollback,
}

/// Обнаружить переворот по двум подписям.
/// Detect a flip from two signatures.
///
/// # Математика / Math
/// `MATH.md` §16: «подпись до ≠ после → Flip». Изменение только заголовка означает
/// смену структуры набора сущностей, а не переворот конфигурации.
/// `MATH.md` §16: "signature before ≠ after → Flip". A header-only change means a
/// structural change of the entity set, not a configuration flip.
///
/// # Единицы / Units
/// Безразмерные биты. / Dimensionless bits.
///
/// # Ошибки / Errors
/// Ошибок не возвращает: совпадающие подписи дают `None`.
/// Returns no errors: equal signatures yield `None`.
///
/// # Сложность / Complexity
/// O(len(bits)), без рекурсии. / O(len(bits)), no recursion.
pub fn detect_flip(before: &BranchSignature, after: &BranchSignature) -> Option<Flip> {
    let diff = signatures_differ(before, after);
    if diff.is_empty() {
        return None;
    }
    let mut semantic = false;
    for &i in diff.iter() {
        if i >= HEADER_BITS {
            semantic = true;
            break;
        }
    }
    if !semantic {
        return None;
    }

    let n2b = read_header(&before.bits) as usize;
    let n2a = read_header(&after.bits) as usize;
    let end_b = before.bits.len();
    let end_a = after.bits.len();
    let same_layout = n2b == n2a && end_b == end_a;

    let mut orient_changed = false;
    let mut chir_changed = false;
    let mut orient_all = true;
    let mut chir_all = true;
    let mut n_orient = 0usize;
    let mut n_chir = 0usize;

    if same_layout {
        let split = HEADER_BITS.saturating_add(n2b);
        for i in HEADER_BITS..split {
            n_orient = n_orient.saturating_add(1);
            let x = bit_at(&before.bits, i);
            let y = bit_at(&after.bits, i);
            if x != y {
                orient_changed = true;
            } else {
                orient_all = false;
            }
        }
        for i in split..end_b {
            n_chir = n_chir.saturating_add(1);
            let x = bit_at(&before.bits, i);
            let y = bit_at(&after.bits, i);
            if x != y {
                chir_changed = true;
            } else {
                chir_all = false;
            }
        }
    } else {
        orient_changed = true;
        orient_all = false;
    }

    let kind = if same_layout && n_orient.saturating_add(n_chir) > 0 && orient_all && chir_all {
        FlipKind::Mirror
    } else if same_layout && chir_changed && !orient_changed {
        FlipKind::Chirality
    } else {
        FlipKind::Orientation
    };

    Some(Flip {
        entities: Ids::new(),
        kind,
    })
}

/// Решить, что делать с переворотом.
/// Decide what to do with a flip.
///
/// # Математика / Math
/// `MATH.md` §16: переворот → `Retry(RestartPolicy)` либо `Rollback`. Зеркаление
/// необратимо перезапуском того же блока — откат; остальные виды — перезапуск.
/// `MATH.md` §16: a flip → `Retry(RestartPolicy)` or `Rollback`. Mirroring cannot be
/// undone by retrying the same block — roll back; other kinds retry.
///
/// # Единицы / Units
/// Безразмерные. / Dimensionless.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
pub fn decide(f: &Flip, verify_branches: bool) -> FlipAction {
    if !verify_branches {
        return FlipAction::Accept;
    }
    match f.kind {
        FlipKind::Mirror => FlipAction::Rollback,
        FlipKind::Orientation | FlipKind::TangentSide | FlipKind::Chirality => {
            FlipAction::Retry(RestartPolicy::default())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::signature::{hash_bits, write_header};
    use ogcs_core::BitSet;

    fn signature(n2: u32, values: &[bool]) -> BranchSignature {
        let total = HEADER_BITS.saturating_add(values.len());
        let mut bits = BitSet::with_len(total);
        write_header(&mut bits, n2);
        for (i, &v) in values.iter().enumerate() {
            if v {
                bits.set(HEADER_BITS.saturating_add(i));
            }
        }
        let degenerate = BitSet::with_len(total);
        let hash = hash_bits(&bits);
        BranchSignature {
            bits,
            degenerate,
            hash,
        }
    }

    #[test]
    fn equal_signatures_give_no_flip() {
        let a = signature(2, &[true, false, true]);
        let b = signature(2, &[true, false, true]);
        assert!(detect_flip(&a, &b).is_none());
    }

    #[test]
    fn full_inversion_is_mirror() {
        let a = signature(2, &[true, false, true]);
        let b = signature(2, &[false, true, false]);
        let f = detect_flip(&a, &b).unwrap();
        assert_eq!(f.kind, FlipKind::Mirror);
        assert!(f.entities.is_empty());
    }

    #[test]
    fn partial_orientation_change_is_orientation() {
        let a = signature(2, &[true, false, true]);
        let b = signature(2, &[false, false, true]);
        let f = detect_flip(&a, &b).unwrap();
        assert_eq!(f.kind, FlipKind::Orientation);
    }

    #[test]
    fn only_chirality_change_is_chirality() {
        let a = signature(1, &[true, true]);
        let b = signature(1, &[true, false]);
        let f = detect_flip(&a, &b).unwrap();
        assert_eq!(f.kind, FlipKind::Chirality);
    }

    #[test]
    fn structural_change_is_not_a_flip() {
        let a = signature(1, &[true]);
        let b = signature(2, &[true]);
        assert!(detect_flip(&a, &b).is_none());
    }

    #[test]
    fn mirror_rolls_back_and_orientation_retries() {
        let mirror = Flip {
            entities: Ids::new(),
            kind: FlipKind::Mirror,
        };
        let orient = Flip {
            entities: Ids::new(),
            kind: FlipKind::Orientation,
        };
        assert!(matches!(decide(&mirror, true), FlipAction::Rollback));
        assert!(matches!(decide(&orient, true), FlipAction::Retry(_)));
        assert!(matches!(decide(&mirror, false), FlipAction::Accept));
    }
}
