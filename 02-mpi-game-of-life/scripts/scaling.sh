#!/usr/bin/env bash
# scaling.sh — measure strong scaling of the rebuilt Game of Life on this
# machine (or cluster). Runs the default problem (256x256, 1000
# generations) on 1, 2, 4 and 8 ranks and appends the timings to
# results/scaling.csv. These are timings of THIS machine, measured now —
# they are not the HexHPC coursework results quoted in README.md.
#
# Usage: ./scripts/scaling.sh [ranks...]
#   ./scripts/scaling.sh        # 1 2 4 8
#   ./scripts/scaling.sh 1 2    # only 1 and 2 ranks

set -euo pipefail
cd "$(dirname "$0")/.."

BIN="${BIN:-./build/game_of_life}"
if [ ! -x "$BIN" ]; then
    echo "Build first: cmake -S . -B build && cmake --build build" >&2
    exit 1
fi

RANKS="${*:-1 2 4 8}"
OUT="results/scaling.csv"
mkdir -p results
if [ ! -f "$OUT" ]; then
    echo "ranks,seconds,live_cells,host,date" > "$OUT"
fi

for n in $RANKS; do
    echo "--- $n rank(s) ---"
    line=$(mpirun -np "$n" --oversubscribe "$BIN" | tail -n 1)
    echo "$line"
    secs=$(echo "$line" | sed -E 's/.* ([0-9]+\.[0-9]+) seconds/\1/')
    live=$(echo "$line" | sed -E 's/.* ([0-9]+) live cells.*/\1/')
    echo "$n,$secs,$live,$(hostname),$(date -Iseconds)" >> "$OUT"
done

echo "Results appended to $OUT"
