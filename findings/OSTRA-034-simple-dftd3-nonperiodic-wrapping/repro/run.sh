#!/bin/sh
# Usage: sh run.sh SOURCE_WITH_LOCAL_SUBPROJECTS NEW_OUTPUT
# All builds, source edits, CLI working files and raw logs stay in NEW_OUTPUT.
set -eu
test "$#" = 2
report=$(cd "$(dirname "$0")" && pwd)
source_dir=$(cd "$1" && pwd)
mkdir "$2"
out=$(cd "$2" && pwd)
case "$out/" in "$source_dir/"*) echo "Choose an output outside the source tree." >&2; exit 2;; esac
src=$out/src
q=$out/build
ev=$out/evidence
mkdir "$src" "$ev"
# Copy just the source tree without VCS metadata or links to other checkouts.
"${PYTHON:-python3}" -B - "$source_dir" "$src" <<'PY'
import shutil, sys
shutil.copytree(sys.argv[1], sys.argv[2], dirs_exist_ok=True,
                ignore=shutil.ignore_patterns('.git', '.wraplock', '__pycache__'))
PY
cd "$out"
export OMP_NUM_THREADS=1
meson setup --wrap-mode=nodownload -Ddefault_library=static -Dbuildtype=release \
  -Dapi=true -Dopenmp=false -Dpython=false "$q" "$src" > setup.log
meson compile -C "$q" -j 4 > compile.log
meson test -C "$q" > before.log
cp "$q/app/s-dftd3" cli-stock
cc -std=c11 -O2 -I"$src/include" -c "$report/translation_repro.c" -o pair.o
cc -std=c11 -O2 -I"$src/include" -c "$report/probe.c" -o probe.o
run_probes() {
    for job in pair probe; do
        gfortran "$job.o" "$q/libs-dftd3.a" "$q/subprojects/toml-f/libtoml-f.a" \
          "$q/subprojects/mctc-lib/libmctc-lib.a" -o "$job-$1"
    done
    rc=0
    "./pair-$1" > "$ev/pair-$1.txt" || rc=$?
    test "$rc" = "$2"
}
run_probes stock 1
patch -d "$src" -p1 < "$report/../report/regression.patch"
meson compile -C "$q" -j 4 > regression.log
rc=0
"$q/test/api/api-tester" > testbefore.log 2>&1 || rc=$?
test "$rc" = 1
grep 'Nonperiodic translation failed' testbefore.log
patch -d "$src" -p1 < "$report/../report/wrap.patch"
meson compile -C "$q" -j 4 > rebuild.log
"$q/test/api/api-tester" > testafter.log
meson test -C "$q" > after.log
run_probes wrap 0
"${PYTHON:-python3}" -B "$report/impact.py" "$ev" ./cli-stock ./probe-stock "$q/app/s-dftd3" ./probe-wrap
for log in before after; do
    grep -E '^(Ok:|Expected Fail:|Fail:)' "$log.log" | sed 's/[[:blank:]]*$//' > "$ev/$log.txt"
done
grep 'Nonperiodic translation failed' testbefore.log > "$ev/regression-before.txt"
cat "$ev/after.txt"
