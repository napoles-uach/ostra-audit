# Reproduce OSTRA-034

Start in this directory. Use the unmodified [versions and local
subprojects](../environment.txt). Run Python with assertions enabled.

## Quick comparison

With the installed 1.7.0 CLI, run each calculation in a fresh directory
to keep the gradient files separate. The extended XYZ inputs use Å.

```sh
here=$PWD
out=$(mktemp -d)
for name in centered crossing nowrap; do mkdir "$out/$name"; done
(cd "$out/centered" && s-dftd3 "$here/pair-centered.xyz" --bj pbe0 --grad)
(cd "$out/crossing" && s-dftd3 "$here/pair-crossing.xyz" --bj pbe0 --grad)
(cd "$out/nowrap" && s-dftd3 "$here/pair-crossing.xyz" --bj pbe0 --grad --nowrap)
```

Expect −0.0006043464642, 0 and −0.0006043464642 Eh on stock. The
corrected default agrees with the centered result in both placements.
The [standalone C test](translation_repro.c) uses bohr and a different
bond length. Use headers and a shared library on the compiler and loader paths.

```sh
cc -std=c11 translation_repro.c -ls-dftd3 -lm -o "$out/pair"
"$out/pair"
```

Exit 1 reproduces the discrepancy, 0 indicates agreement and 2 indicates
an API error or nonfinite result.

## Full build, regression and bilayer

Set D3_SOURCE to a clean source tree with all four subprojects unpacked
under subprojects/. Use a C compiler, gfortran, Meson, Ninja, patch and
Python with NumPy. The driver copies the sources to a fresh directory
outside the input tree and disables Meson downloads. It expects the
new C regression to fail on stock, then pass with the one-line edit.
It runs the original suite on stock and the expanded suite after the edit.

```sh
export PYTHON=$(command -v python3)
work=$(mktemp -d)
sh run.sh "$D3_SOURCE" "$work/full"
diff -qr ../evidence/impact "$work/full/evidence"
```

The comparison is bytewise. Floating-point formatting and test counts
can vary by build. The assertions in [impact.py](impact.py) compare the
CLI, bilayer, monolayers and gap derivative numerically. Inspect the logs
under the output directory if any step fails.

## Pair matrices and high-precision reference

Use an unpatched Meson build matching D3_SOURCE with static archives for
simple-dftd3, mctc-lib and toml-f. The full driver's final build contains
the fix and must not be used as the stock input. To create a separate
baseline from the clean tree, run the following commands in the same shell.

```sh
meson setup --wrap-mode=nodownload -Ddefault_library=static -Dbuildtype=release \
  -Dapi=true -Dopenmp=false -Dpython=false "$work/base" "$D3_SOURCE"
meson compile -C "$work/base" -j 4
sh matrix.sh "$D3_SOURCE" "$work/base" "$work/matrix"
python3 -B verify.py ../evidence/pairs
python3 -B reference.py
```

The matrix script tests the stock library, the same utility recompiled
without changes, and a separately compiled masked utility. It then
replays the independent Linux cases. Expect 27, 27 and 0 energy changes
out of 72 translations and 22 of 120 replay discrepancies corrected.
The last two commands also work without a build. The optional reference
uses mpmath at 50 digits and the archived carbon tables.
