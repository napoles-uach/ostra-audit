# Partial PBC in the CLI and C API can split a pair across a nonperiodic boundary and change the D3 energy

With periodicity in x and y, translating both atoms along z can change
the two-body PBE0-D3(BJ) energy and gradients. This happens in the default
CLI and in both structure creation and updates through the C API. The cell
is cubic and axis-aligned throughout, so this example does not require the
tilted lattice discussed in [#185](https://github.com/dftd3/simple-dftd3/issues/185).

### Minimal example

Run these in a fresh directory with the 1.7.0 executable and mctc-lib 0.7.0.
The extended XYZ coordinates below are in Å.

```sh
cat > crossing.xyz <<'XYZ'
2
Lattice="60 0 0 0 60 0 0 0 60" Properties=species:S:1:pos:R:3 pbc="T T F"
C 30 30 -1.3
C 30 30  1.3
XYZ
cat > centered.xyz <<'XYZ'
2
Lattice="60 0 0 0 60 0 0 0 60" Properties=species:S:1:pos:R:3 pbc="T T F"
C 30 30 28.7
C 30 30 31.3
XYZ
s-dftd3 centered.xyz --bj pbe0 --grad
s-dftd3 crossing.xyz --bj pbe0 --grad
s-dftd3 crossing.xyz --bj pbe0 --grad --nowrap
```

The C–C distance is 2.6 Å in all three runs. Every periodic image is outside
the real-space cutoffs. Both placements should reproduce the same pair.
In the [periodic D3 pair sum](https://arxiv.org/pdf/1801.08741#page=4)
a common translation cancels from every pair displacement. With only
x and y periodic, there is no equivalent copy displaced along z.

| Input | Energy (Eh) | First atom z gradient (Eh/bohr) |
|---|---:|---:|
| centered | −0.000604346464201337 | −0.000062691551974 |
| crossing | 0 | 0 |
| crossing with `--nowrap` | −0.000604346464201337 | −0.000062691551974 |

### Possible cause and fix

[wrap_to_central_cell](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/utils.f90#L29-L45)
returns early for isolated systems. If any axis is periodic, the assignment
wraps all three fractional components. In this example it sends −1.3 to
58.7 Å, separating the atoms by 57.4 Å. There is no z image to restore
the pair. The [CLI](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/app/driver.f90#L96-L98),
[C constructor](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/api.f90#L276)
and [C update](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/api.f90#L331)
share this routine.

```diff
-      vec(:) = shift_back_abc(vec)
+      where (periodic) vec(:) = shift_back_abc(vec)
```

With this local edit, both placements give the same energy and gradients
within 10⁻¹² in atomic units using the default CLI. Across all eight masks,
three bond axes and three C API paths, 27 of 72 translations changed the
energy before the edit and none did afterwards. The fully periodic and
isolated controls passed in both builds.

<details>
<summary>Impact, validation and environment</summary>

For an ideal AB graphene bilayer with four C atoms per cell, C–C distance
2.68 bohr, layer separation 6.35 bohr and cell height 100 bohr, the D3
interaction term E(bilayer) − E(lower) − E(upper) was −0.00470965173243 Eh
when centered. It vanished when the same bilayer straddled z = 0. The edit
restored agreement with a direct 2D sum in both placements. The derivative
with respect to separation agreed with the direct sum's finite differences
within 10⁻⁹ Eh/bohr. These are dispersion contributions only.

Tested on 1.7.0 (84cb7cd) and main (48a6609a863b9e3a2a75a4a4fd4dde89926a930e),
macOS arm64,
Apple clang 21, GNU Fortran 16.2, Meson 1.12.1, static release build,
OpenMP off. An added C API regression fails before and passes after the
edit. The original and patched Meson runs each had 77 passes, 4 expected
failures and no unexpected failures. An independent Linux x86_64 C API
test on 1.7.0 (84cb7cd, GNU Fortran 13.3) reproduced the translation effect
using a different pair direction and a high-precision isolated reference.

</details>

Found and verified as part of OSTRA (Open-Source elecTRonic-structure
Audit), a physics-based audit of electronic-structure libraries. Codex
(OpenAI) and Claude (Anthropic) assisted with the analysis. The report
received human review and approval.
