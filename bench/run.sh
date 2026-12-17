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
#   bench/run.sh [--repeat N] [--sizes "50 200 1000"] [--kinds "sketch2d assembly3d pathological"]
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
KINDS="sketch2d assembly3d pathological"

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
echo "kind,entities,constraints,file,runs,mean_us,median_us,min_us,max_us" > "$OUT"

for kind in $KINDS; do
    for n in $SIZES; do
        # Число ограничений ~ 4/3 от числа сущностей; фиксированный seed для воспроизводимости.
        # Constraints ≈ 4/3 of entities; fixed seed for reproducibility.
        c=$(( n * 4 / 3 ))
        dir="$DATA/$kind-$n"
        mkdir -p "$dir"
        model="$dir/model.json"
        "$BIN/ogcs-gen" --kind "$kind" --entities "$n" --constraints "$c" --seed 1 --out "$model"

        # ogcs-cli bench печатает строку CSV на файл; пропускаем заголовок.
        # ogcs-cli bench prints one CSV row per file; skip its header.
        "$BIN/ogcs-cli" bench "$dir" --repeat "$REPEAT" \
            | tail -n +2 \
            | sed "s|^|$kind,$n,$c,|" >> "$OUT"
    done
done

echo "результаты / results: $OUT"
column -s, -t < "$OUT"
