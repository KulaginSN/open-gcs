// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-core (уровень 0)
// Файл   : src/config.rs
// Назначение: глобальные флаги конфигурации: потоки, уровень проверок, отладка.
// Purpose   : global configuration flags: threads, check level, debug.
//
// Математика: MATH.md §18 (debug-checks), §19 (бюджеты) — контекст
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3); уровень 0.

/// Уровень дополнительных проверок целостности и численных инвариантов.
/// Level of extra integrity and numerical-invariant checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CheckLevel {
    /// Проверки выключены (релизный путь). / Checks disabled (release path).
    None,
    /// Быстрые проверки: границы, NaN, поколения ID.
    /// Fast checks: bounds, NaN, ID generations.
    Fast,
    /// Полные проверки: FD-сверка якобианов, интервальная верификация.
    /// Full checks: Jacobian FD cross-check, interval verification.
    Full,
}

/// Конфигурация запуска решателя.
/// Solver run configuration.
///
/// # Единицы / Units
/// `threads` — число потоков; 0 трактуется потребителем как 1 (детерминизм).
/// `threads` — thread count; consumers treat 0 as 1 (determinism).
///
/// # Ошибки / Errors
/// Не проверяется здесь; валидация — на уровне api.
/// Not validated here; validation belongs to the api layer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Config {
    /// Число рабочих потоков. / Number of worker threads.
    pub threads: usize,
    /// Уровень проверок. / Check level.
    pub checks: CheckLevel,
    /// Отладочный режим (подробные дампы). / Debug mode (verbose dumps).
    pub debug: bool,
}

impl Default for Config {
    /// Детерминированный однопоточный профиль без проверок.
    /// Deterministic single-threaded profile without checks.
    fn default() -> Self {
        Self {
            threads: 1,
            checks: CheckLevel::None,
            debug: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{CheckLevel, Config};

    #[test]
    fn config_default_is_single_threaded() {
        let c = Config::default();
        assert_eq!(c.threads, 1);
        assert_eq!(c.checks, CheckLevel::None);
        assert!(!c.debug);
    }

    #[test]
    fn config_fields_are_assignable() {
        let c = Config {
            threads: 4,
            checks: CheckLevel::Full,
            debug: true,
        };
        assert_eq!(c.threads, 4);
        assert_eq!(c.checks, CheckLevel::Full);
        assert!(c.debug);
    }

    #[test]
    fn check_levels_are_distinct() {
        let all = [CheckLevel::None, CheckLevel::Fast, CheckLevel::Full];
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate() {
                assert_eq!(a == b, i == j);
            }
        }
    }

    #[test]
    fn config_is_copy() {
        let a = Config::default();
        let b = a;
        assert_eq!(a, b);
    }

    #[test]
    fn config_zero_threads_is_preserved_for_consumer_normalization() {
        let config = Config {
            threads: 0,
            ..Config::default()
        };

        assert_eq!(config.threads, 0);
    }
}
