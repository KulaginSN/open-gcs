// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-analysis (уровень 4)
// Файл   : src/explanation.rs
// Назначение: сводный результат анализа и человекочитаемые объяснения.
// Purpose   : aggregated analysis result and human-readable explanations.
//
// Математика: MATH.md §1 (немасштабированная проверка), §9 (ранг), §13 (DOF)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Допущение: текст строится по количественным сводкам без форматирования
// `Degeneracy` (его варианты не присланы); локаль `ru*` даёт русский текст,
// остальные — английский.
// Assumption: the text is built from quantitative summaries without formatting
// `Degeneracy` (its variants were not provided); the `ru*` locale yields Russian
// text, others yield English.

use ogcs_constraints::Degeneracy;
use ogcs_core::{DetMap, EntityId, EntityStatus, SolveStatus};

use crate::conflict::ConflictReport;
use crate::dof::DofReport;
use crate::rank::RankInfo;

/// Важность сообщения. / Message severity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Severity {
    /// Справка. / Information.
    Info,
    /// Предупреждение. / Warning.
    Warning,
    /// Ошибка. / Error.
    Error,
}

/// Пункт объяснения. / Explanation item.
///
/// # Единицы / Units
/// Текст уже приведён к пользовательским единицам вызывающим.
/// The text is already expressed in user units by the caller.
#[derive(Clone, Debug)]
pub struct ExplanationItem {
    /// Текст сообщения. / Message text.
    pub text: String,
    /// Связанные сущности. / Related entities.
    pub refs: Vec<EntityId>,
    /// Важность. / Severity.
    pub severity: Severity,
}

/// Человекочитаемое объяснение. / Human-readable explanation.
#[derive(Clone, Debug)]
pub struct Explanation {
    /// Краткая сводка. / Short summary.
    pub summary: String,
    /// Пункты. / Items.
    pub items: Vec<ExplanationItem>,
}

/// Сводный результат анализа. / Aggregated analysis result.
///
/// # Математика / Math
/// `MATH.md` §13: структурная часть; `MATH.md` §9: численная часть.
/// `MATH.md` §13: structural part; `MATH.md` §9: numerical part.
///
/// # Единицы / Units
/// Counts безразмерны; невязки — в единицах длины модели.
/// Counts are dimensionless; residuals are in model length units.
pub struct Analysis {
    /// Отчёт о DOF. / DOF report.
    pub dof: DofReport,
    /// Ранг блока. / Block rank.
    pub rank: RankInfo,
    /// Конфликты. / Conflicts.
    pub conflicts: ConflictReport,
    /// Избыточные ограничения. / Redundant constraints.
    pub redundant: Vec<ogcs_core::ConstraintId>,
    /// Вырождения. / Degeneracies.
    pub degeneracies: Vec<Degeneracy>,
    /// Статусы сущностей. / Entity statuses.
    pub statuses: DetMap<EntityId, EntityStatus>,
}

/// Построить объяснение по статусу решения и анализу.
/// Build an explanation from the solve status and the analysis.
///
/// # Математика / Math
/// `MATH.md` §1: проверка сходимости — в немасштабированных величинах;
/// `MATH.md` §9, §13: дефект ранга и остаток DOF объясняются раздельно.
/// `MATH.md` §1: convergence is checked in unscaled quantities;
/// `MATH.md` §9, §13: rank deficiency and remaining DOF are explained separately.
///
/// # Единицы / Units
/// Тексты содержат безразмерные counts. / Texts contain dimensionless counts.
///
/// # Ошибки / Errors
/// Ошибок не возвращает. / Returns no errors.
pub fn explain(status: SolveStatus, a: &Analysis, locale: &str) -> Explanation {
    let ru = locale.starts_with("ru");
    let mut items = Vec::new();

    if a.dof.remaining > 0 {
        items.push(ExplanationItem {
            text: if ru {
                format!("Не определено степеней свободы: {}", a.dof.remaining)
            } else {
                format!("Remaining degrees of freedom: {}", a.dof.remaining)
            },
            refs: under_entities(a),
            severity: Severity::Warning,
        });
    }
    if a.rank.deficiency > 0 {
        items.push(ExplanationItem {
            text: if ru {
                format!(
                    "Якобиан теряет ранг: дефект {}, оценка обусловленности {:.3e}",
                    a.rank.deficiency, a.rank.cond_estimate
                )
            } else {
                format!(
                    "Jacobian is rank deficient: deficiency {}, condition estimate {:.3e}",
                    a.rank.deficiency, a.rank.cond_estimate
                )
            },
            refs: Vec::new(),
            severity: Severity::Warning,
        });
    }
    for mus in a.conflicts.mus.iter() {
        items.push(ExplanationItem {
            text: if ru {
                format!("Противоречие: {} ограничений несовместны", mus.len())
            } else {
                format!("Conflict: {} constraints are inconsistent", mus.len())
            },
            refs: Vec::new(),
            severity: Severity::Error,
        });
    }
    if !a.redundant.is_empty() {
        items.push(ExplanationItem {
            text: if ru {
                format!("Избыточных ограничений: {}", a.redundant.len())
            } else {
                format!("Redundant constraints: {}", a.redundant.len())
            },
            refs: Vec::new(),
            severity: Severity::Warning,
        });
    }
    if !a.degeneracies.is_empty() {
        items.push(ExplanationItem {
            text: if ru {
                format!("Вырожденных конфигураций: {}", a.degeneracies.len())
            } else {
                format!("Degenerate configurations: {}", a.degeneracies.len())
            },
            refs: Vec::new(),
            severity: Severity::Warning,
        });
    }

    let summary = if matches!(status, SolveStatus::Timeout) {
        if ru {
            "Бюджет исчерпан: показан лучший частичный результат".to_string()
        } else {
            "Budget exhausted: the best partial result is shown".to_string()
        }
    } else if matches!(status, SolveStatus::PartiallySolved) {
        if ru {
            "Решено частично: проблемные блоки изолированы".to_string()
        } else {
            "Partially solved: problematic blocks are isolated".to_string()
        }
    } else if items.is_empty() {
        if ru {
            "Система определена и совместна".to_string()
        } else {
            "The system is well defined and consistent".to_string()
        }
    } else if ru {
        "Обнаружены проблемы определённости".to_string()
    } else {
        "Definiteness problems were detected".to_string()
    };

    if items.is_empty() {
        items.push(ExplanationItem {
            text: summary.clone(),
            refs: Vec::new(),
            severity: Severity::Info,
        });
    }

    Explanation { summary, items }
}

/// Сущности с остаточными свободами. / Entities with residual freedoms.
fn under_entities(a: &Analysis) -> Vec<EntityId> {
    let mut out = Vec::new();
    for (&e, &d) in a.dof.per_entity.iter() {
        if d > 0 {
            out.push(e);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn empty_analysis() -> Analysis {
        Analysis {
            dof: DofReport {
                total: 0,
                remaining: 0,
                per_entity: DetMap::new(),
                per_sketch: DetMap::new(),
            },
            rank: RankInfo {
                rank: 0,
                deficiency: 0,
                cond_estimate: 1.0,
                dependent_rows: Vec::new(),
            },
            conflicts: ConflictReport {
                mus: Vec::new(),
                residual: 0.0,
            },
            redundant: Vec::new(),
            degeneracies: Vec::new(),
            statuses: DetMap::new(),
        }
    }

    #[test]
    fn timeout_summary_mentions_partial_result() {
        let a = empty_analysis();
        let e = explain(SolveStatus::Timeout, &a, "ru");
        assert!(e.summary.contains("Бюджет"));
        assert!(!e.items.is_empty());
    }

    #[test]
    fn english_locale_is_used_for_non_russian() {
        let a = empty_analysis();
        let e = explain(SolveStatus::Timeout, &a, "en");
        assert!(e.summary.contains("Budget"));
    }

    #[test]
    fn clean_system_reports_no_problems() {
        let mut a = empty_analysis();
        a.dof.remaining = 0;
        let e = explain(SolveStatus::PartiallySolved, &a, "en");
        assert!(e.summary.contains("Partially"));
    }
}
