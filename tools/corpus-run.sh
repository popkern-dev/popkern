#!/usr/bin/env bash
# Replay a file of generated-corpus scenes (one JSON descriptor a line).
#
#   tools/corpus-run.sh <replay binary> <scenes.jsonl> <out dir> [jobs] [cpu seconds]
#
# The binary is the built `generated_corpus_replay` test. Each scene runs
# on one thread under a limit of processor time, so its verdict does not
# depend on what else the machine is doing. Writes `<out>/verdicts`
# ("<line> PASS|FAIL|TIMEOUT|CRASH <wall ms>"), and per scene its log,
# decisions and step costs. The operands are built once and kept in the
# out directory, which belongs to this binary. A run started again skips scenes it has.
set -uo pipefail
[ $# -ge 3 ] || { sed -n '2,14p' "$0"; exit 2; }
export BIN=$1 SCENES=$2 OUT=$3 CPU=${5:-60}
JOBS=${4:-12}
export CORPUS_OPERANDS="$OUT/operands"
mkdir -p "$OUT/scenes" "$CORPUS_OPERANDS"
touch "$OUT/verdicts"

one() {
    local n=$1 d="$OUT/scenes/$1" s rc v
    rm -f "$d.dec" "$d.cost"
    s=$(date +%s%N)
    (
        ulimit -t "$CPU"
        RAYON_NUM_THREADS=1 CORPUS_DECISIONS="$d.dec" CORPUS_COST="$d.cost" \
            CORPUS_SCENE="$(sed -n "${n}{p;q}" "$SCENES")" \
            exec "$BIN" --exact replay --nocapture
    ) >"$d.log" 2>&1
    rc=$?
    case $rc in
        0) v=PASS ;;
        101) v=FAIL ;;
        137 | 152) v=TIMEOUT ;;
        *) v=CRASH ;;
    esac
    echo "$n $v $((($(date +%s%N) - s) / 1000000))" >>"$OUT/verdicts"
}
export -f one

# Shuffled by a fixed seed, so a part of a run is a fair sample of it.
python3 -I - "$SCENES" "$OUT/verdicts" <<'PY' |
import random, sys
lines = list(range(1, sum(1 for _ in open(sys.argv[1])) + 1))
random.Random(1).shuffle(lines)
done = {int(l.split()[0]) for l in open(sys.argv[2])}
print(*(n for n in lines if n not in done), sep="\n")
PY
    nice -n 19 xargs -P "$JOBS" -I{} bash -c 'one {}' 2>/dev/null
awk '{ c[$2]++ } END { for (v in c) print c[v], v }' "$OUT/verdicts" | sort -rn
