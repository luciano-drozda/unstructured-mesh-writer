#!/bin/bash
# run_parts.sh: run the parts that tools/split_suite.jl wrote, several at a time.
#
# Usage: tools/run_parts.sh PARTSDIR [JOBS] [PROJECT]
#
# PARTSDIR: the folder with part_NN.jl (default JOBS: number of cores).
# PROJECT: the Julia project folder (default: the folder of the package).
# The text "none" starts Julia without the flag --project. Then the variable JULIA_LOAD_PATH decides.
# Each part writes PARTSDIR/part_NN.log. The script prints one line for each part
# with its counts and its time, and then the total in the same form as test_writer.jl:
# "passed: N   failed: M". The script returns 1 when a part fails or does not finish.
# The variable WRITER_REF_DIR is passed on to the parts. The part with the
# regression prints the line "N outputs compared".
dir="${1:?usage: run_parts.sh PARTSDIR [JOBS] [PROJECT]}"
jobs="${2:-$(nproc)}"
project="${3:-$(cd "$(dirname "$0")/.." && pwd)}"
export JULIA_PROJECT_DIR="$project"
if [ "$project" = "none" ]; then
    [ -z "$WRITER_REPO" ] && { echo "set WRITER_REPO when PROJECT is none"; exit 2; }
else
    export WRITER_REPO="${WRITER_REPO:-$project}"
fi
run_one() {
    f="$1"
    t0=$(date +%s)
    if [ "$JULIA_PROJECT_DIR" = "none" ]; then
        julia "$f" > "${f%.jl}.log" 2>&1
    else
        julia --project="$JULIA_PROJECT_DIR" "$f" > "${f%.jl}.log" 2>&1
    fi
    echo "$(basename "$f") exit $? $(( $(date +%s) - t0 )) s" > "${f%.jl}.done"
}
export -f run_one
# The longest parts first. The times of the last run are in PARTSDIR/times.txt.
# Without that file, the order is the order of the sizes of the files.
if [ -f "$dir/times.txt" ]; then
    order=$(sort -k2 -n -r "$dir/times.txt" | awk -v d="$dir" '{print d "/" $1}' | while read -r f; do [ -f "$f" ] && echo "$f"; done)
    rest=$(ls "$dir"/part_*.jl | grep -vxF "$order")
    printf '%s\n%s\n' "$order" "$rest" | grep -v '^$' | xargs -P "$jobs" -I{} bash -c 'run_one {}'
else
    ls -S "$dir"/part_*.jl | xargs -P "$jobs" -I{} bash -c 'run_one {}'
fi
rm -f "$dir/times.txt.new"
for f in "$dir"/part_*.done; do
    awk '{print $1, $4}' "$f" >> "$dir/times.txt.new"
done
mv "$dir/times.txt.new" "$dir/times.txt"
pass=0; fail=0; bad=0
for f in "$dir"/part_*.jl; do
    log="${f%.jl}.log"
    line=$(grep -a "^PART passed:" "$log" | tail -1)
    p=$(echo "$line" | sed -n 's/.*passed: \([0-9]*\).*/\1/p')
    q=$(echo "$line" | sed -n 's/.*failed: \([0-9]*\).*/\1/p')
    if [ -z "$p" ]; then
        echo "$(basename "$f"): NO RESULT ($(cat "${f%.jl}.done"))"; bad=$((bad + 1))
    else
        echo "$(basename "$f"): passed $p failed $q ($(cat "${f%.jl}.done"))"
        pass=$((pass + p)); fail=$((fail + q))
    fi
done
cmp=$(grep -ah "outputs compared" "$dir"/part_*.log | awk '{s+=$1} END {print s+0}')
[ "$cmp" -gt 0 ] && echo "$cmp outputs compared"
echo "passed: $pass   failed: $fail"
[ "$fail" -eq 0 ] && [ "$bad" -eq 0 ]
