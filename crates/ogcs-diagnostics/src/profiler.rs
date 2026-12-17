// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-diagnostics (сквозной, базовый уровень 0)
// Файл   : src/profiler.rs
// Назначение: профилирование стадий через Clock и детерминированный текстовый flamegraph.
// Purpose   : stage profiling via Clock and a deterministic textual flamegraph.
//
// Математика: MATH.md §19 (бюджеты/сложность) — контекст профилирования
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3) — ogcs-core.

use ogcs_core::{Clock, DetMap};
use std::boxed::Box;
use std::string::{String, ToString};

/// Кадр стека профилирования. / A profiling stack frame.
#[derive(Clone, Copy, Debug)]
struct Frame {
    /// Имя стадии. / Stage name.
    name: &'static str,
    /// Время начала, мкс. / Start time, µs.
    start: u64,
}

/// Профиль стадий: стек активных кадров и агрегированные длительности.
/// Stage profiler: a stack of active frames and aggregated durations.
///
/// Состав полей контрактом не задан; время берётся только из `ogcs_core::Clock`.
/// The field layout is not fixed by the contract; time is taken only from `ogcs_core::Clock`.
///
/// # Математика / Math
/// `MATH.md` §19: профилирование стадий и бюджетов; формул невязок нет.
/// `MATH.md` §19: profiling of stages and budgets; no residual formulas.
///
/// # Единицы / Units
/// Длительности — микросекунды того же `Clock`, что передан в `new`.
/// Durations are microseconds of the same `Clock` passed to `new`.
///
/// # Ошибки / Errors
/// Паник нет; `stop` неизвестного имени — no-op.
/// No panics; `stop` of an unknown name is a no-op.
pub struct Profiler {
    /// Источник времени. / Time source.
    clock: Box<dyn Clock>,
    /// Активные кадры. / Active frames.
    stack: Vec<Frame>,
    /// Агрегированные длительности по имени. / Aggregated durations by name.
    samples: DetMap<&'static str, u64>,
}

impl Profiler {
    /// Создаёт профайлер с заданным источником времени.
    /// Creates a profiler with the given time source.
    ///
    /// Конструктор добавлен минимально: непрозрачный тип иначе неконструируем.
    /// The constructor is added minimally: the opaque type is otherwise unconstructible.
    pub fn new(clock: Box<dyn Clock>) -> Self {
        Self {
            clock,
            stack: Vec::new(),
            samples: DetMap::new(),
        }
    }

    /// Открывает кадр стадии. / Opens a stage frame.
    ///
    /// # Сложность / Complexity
    /// O(1) амортизированно. / Amortised O(1).
    pub fn start(&mut self, name: &'static str) {
        self.stack.push(Frame {
            name,
            start: self.clock.now_micros(),
        });
    }

    /// Закрывает последнее вхождение имени и накапливает длительность.
    /// Closes the last occurrence of the name and accumulates the duration.
    ///
    /// Вложенные незакрытые кадры выше найденного отбрасываются.
    /// Nested unclosed frames above the found one are discarded.
    ///
    /// # Сложность / Complexity
    /// O(глубины стека). / O(stack depth).
    pub fn stop(&mut self, name: &'static str) {
        let Some(pos) = self.stack.iter().rposition(|f| f.name == name) else {
            return;
        };
        let Some(frame) = self.stack.get(pos).copied() else {
            return;
        };
        let now = self.clock.now_micros();
        let elapsed = now.saturating_sub(frame.start);
        let entry = self.samples.entry(frame.name).or_insert(0);
        *entry = entry.saturating_add(elapsed);
        self.stack.truncate(pos);
    }

    /// Возвращает детерминированный текстовый flamegraph: `name micros` по строкам.
    /// Returns a deterministic textual flamegraph: `name micros` per line.
    ///
    /// Строки отсортированы по имени (`DetMap`); незакрытые кадры не включаются.
    /// Lines are sorted by name (`DetMap`); unclosed frames are not included.
    ///
    /// # Сложность / Complexity
    /// O(числа имён). / O(number of names).
    pub fn flamegraph(&self) -> String {
        let mut out = String::new();
        for (&name, &micros) in &self.samples {
            out.push_str(name);
            out.push(' ');
            out.push_str(&micros.to_string());
            out.push('\n');
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::Profiler;
    use ogcs_core::Clock;
    use std::cell::Cell;
    use std::rc::Rc;

    struct TestClock(Rc<Cell<u64>>);

    impl Clock for TestClock {
        fn now_micros(&self) -> u64 {
            self.0.get()
        }
    }

    fn profiler() -> (Profiler, Rc<Cell<u64>>) {
        let now = Rc::new(Cell::new(0));
        (Profiler::new(Box::new(TestClock(now.clone()))), now)
    }

    #[test]
    fn profiler_start_stop_records_duration() {
        let (mut p, now) = profiler();
        p.start("solve");
        now.set(10);
        p.stop("solve");
        assert_eq!(p.flamegraph(), "solve 10\n");
    }

    #[test]
    fn profiler_stop_unknown_is_noop() {
        let (mut p, _) = profiler();
        p.stop("missing");
        assert!(p.flamegraph().is_empty());
    }

    #[test]
    fn profiler_nested_frames_record_independently() {
        let (mut p, now) = profiler();
        p.start("outer");
        now.set(5);
        p.start("inner");
        now.set(10);
        p.stop("inner");
        now.set(20);
        p.stop("outer");
        let text = p.flamegraph();
        assert!(text.contains("inner 5\n"));
        assert!(text.contains("outer 20\n"));
    }

    #[test]
    fn profiler_flamegraph_is_sorted_by_name() {
        let (mut p, now) = profiler();
        p.start("z");
        now.set(1);
        p.stop("z");
        p.start("a");
        now.set(3);
        p.stop("a");
        assert_eq!(p.flamegraph(), "a 2\nz 1\n");
    }

    #[test]
    fn profiler_unclosed_frames_are_not_reported() {
        let (mut p, _) = profiler();
        p.start("open");
        assert!(p.flamegraph().is_empty());
    }
}
