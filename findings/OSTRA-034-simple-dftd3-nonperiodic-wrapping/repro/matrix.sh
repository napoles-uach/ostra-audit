#!/bin/sh
# sh matrix.sh SOURCE MESON_BUILD FRESH_OUTPUT
set -eu
here=$(cd "$(dirname "$0")" && pwd)
mkdir "$3"
out=$(cd "$3" && pwd)
m=$2/subprojects/mctc-lib/libmctc-lib.a
f=$1/src/dftd3/utils.f90
test "$(grep -Fc 'vec(:) = shift_back_abc(vec)' "$f")" = 1
cc -std=c11 -O2 -I"$1/include" -c "$here/pair.c" -o "$out/pair.o"
sed 's/vec(:) = shift_back_abc(vec)/where (periodic) vec(:) = shift_back_abc(vec)/' "$f" > "$out/wrap.f90"
for tag in stock rebuilt wrap; do
    setobj=
    if [ "$tag" != stock ]; then
        src=$f
        if [ "$tag" = wrap ]; then src=$out/wrap.f90; fi
        gfortran -O2 -J"$out" -I"$m.p" -c "$src" -o "$out/$tag.o"
        setobj=$out/$tag.o
    fi
    gfortran "$out/pair.o" ${setobj:+"$setobj"} "$2/libs-dftd3.a" \
        "$2/subprojects/toml-f/libtoml-f.a" "$m" -o "$out/$tag"
    "$out/$tag" > "$out/$tag.csv"
done
"${PYTHON:-python3}" -B "$here/verify.py" "$out"
cc -std=c11 -O2 -I"$1/include" -c "$here/replay.c" -o "$out/replay.o"
for tag in stock wrap; do
    setobj=
    if [ "$tag" = wrap ]; then setobj=$out/wrap.o; fi
    gfortran "$out/replay.o" ${setobj:+"$setobj"} "$2/libs-dftd3.a" \
        "$2/subprojects/toml-f/libtoml-f.a" "$m" -o "$out/replay-$tag"
done
"${PYTHON:-python3}" -B "$here/replay.py" "$out"
