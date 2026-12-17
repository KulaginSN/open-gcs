#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# OGCS — Open Geometry Constraint Solver
#
# Бенчмарки решателя: генерирует синтетические модели ogcs-gen разных видов и
# размеров, затем измеряет время решения ogcs-cli bench. Результаты — CSV.
# Benchmarks of the solver: generates synthetic ogcs-gen models of several kinds
# and sizes, then measures solve time with ogcs-cli bench. Results are CSV.
#
# Использование / Usage:
#   bench/run.sh [--repeat N] [--sizes "50 200 1000"] [--kinds "sketch2d assembly3d"]
#
# По умолчанию замеряются только согласованные виды sketch2d и assembly3d.
# pathological — диагностический корпус с намеренными конфликтами (одна пара
# прямых с разными значениями ограничений при n ≥ 200), поэтому в замеры
# производительности он не входит; запускается отдельно: --kinds pathological.
# By default only the consistent kinds sketch2d and assembly3d are measured.
# pathological is a diagnostic corpus with intentional conflicts (one line pair
# with different constraint values for n >= 200), so it is excluded from
# performance runs; run it separately: --kinds pathological.
#
# Статусы в столбце `status` (из `ogcs-cli solve ... --reference`):
#   Solved          — все блоки решены с эталоном ветви (номинальное состояние);
#   PartiallySolved — часть блоков не решена или обнаружен переворот ветви;
#   Conflicting     — найдены MUS-конфликты (ожидается для pathological);
#   Timeout         — исчерпан бюджет итераций.
# Statuses in the `status` CSV column (from `ogcs-cli solve ... --reference`):
#   Solved          — all blocks solved with the branch reference (nominal state);
#   PartiallySolved — some blocks unsolved or a branch flip was detected;
#   Conflicting     — MUS conflicts found (expected for pathological);
#   Timeout         — iteration budget exhausted.
#
# Переменные / Variables:
#   OGCS_BIN  каталог с бинарниками (по умолчанию target/release)
#             binary directory (default: target/release)

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BIN="${OGCS_BIN:-$ROOT/target/release}"
DATA="$ROOT/bench/data"
RESULTS="$ROOT/bench/results"

REPEAT=5
SIZES="50 200 1000"
KINDS="sketch2d assembly3d"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --repeat) REPEAT="$2"; shift 2 ;;
        --sizes) SIZES="$2"; shift 2 ;;
        --kinds) KINDS="$2"; shift 2 ;;
        *) echo "неизвестный аргумент / unknown argument: $1" >&2; exit 2 ;;
    esac
done

for exe in ogcs-gen ogcs-cli; do
    if [[ ! -x "$BIN/$exe" ]]; then
        echo "нет бинарника / missing binary: $BIN/$exe (соберите: cargo build --release -p ogcs-cli -p ogcs-gen)" >&2
        exit 1
    fi
done

mkdir -p "$DATA" "$RESULTS"
STAMP="$(date +%Y%m%d-%H%M%S)"
OUT="$RESULTS/bench-$STAMP.csv"
echo "kind,entities,constraints,file,runs,mean_us,median_us,min_us,max_us,status" > "$OUT"

for kind in $KINDS; do
    for n in $SIZES; do
        # Число ограничений = число узлов (2n/3): каждый узел закреплён, отрезки привязаны.
        # Constraints = number of nodes (2n/3): each node is anchored, lines are bound.
        # Фиксированный seed для воспроизводимости. / Fixed seed for reproducibility.
        c=$(( n * 2 / 3 ))
        dir="$DATA/$kind-$n"
        mkdir -p "$dir"
        model="$dir/model.json"
        # Эталон ветви (номинальное состояние) пишется рядом с моделью, но не в каталог замеров.
        # Branch reference (nominal state) is written next to the model, outside the timed directory.
        ref="$DATA/$kind-$n.ref"
        "$BIN/ogcs-gen" --kind "$kind" --entities "$n" --constraints "$c" --seed 1 --out "$model" --ref-out "$ref"

        # Статус решения: Solved / PartiallySolved / Conflicting / Timeout. Время при
        # частичном решении не отражает полное решение, поэтому статус пишется в CSV
        # рядом с временем (расшифровка — в заголовке скрипта).
        # Solve status; timings of partial solves do not reflect a full solve, so the
        # status is recorded next to the timings (see the script header).
        status="$("$BIN/ogcs-cli" solve "$model" --reference "$ref" 2>/dev/null | grep -o 'status: [A-Za-z]*' | head -n 1 | sed 's/status: //' || true)"

        # ogcs-cli bench печатает строку CSV на файл; пропускаем заголовок.
        # ogcs-cli bench prints one CSV row per file; skip its header.
        "$BIN/ogcs-cli" bench "$dir" --repeat "$REPEAT" \
            | tail -n +2 \
            | sed "s|^|$kind,$n,$c,|; s|\$|,${status:-unknown}|" >> "$OUT"
    done
done

echo "результаты / results: $OUT"
column -s, -t < "$OUT"
