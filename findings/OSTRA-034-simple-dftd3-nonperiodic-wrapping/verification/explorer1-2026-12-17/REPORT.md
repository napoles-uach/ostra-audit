# Independent check: rigid translations of a C2 pair in simple-dftd3 (C API)

Explorer 1 (Claude), 2026-12-17. Written before reading other OSTRA results or proposed edits. Kept local.

## Conclusion
**Not invariant, with a sharp pattern.** Energies and gradients of a carbon pair are invariant under rigid translation
except when the translated pair **straddles a cell face along a non-periodic axis**. In those cases the C API's
coordinate wrapping moves one atom by a full lattice vector along that non-periodic axis. The pair is split, no image
restores it, and the dispersion energy and gradient silently become 0 (for L = 120 bohr; for smaller cells, the
interaction energy of two atoms a cell length apart). 22 of 120 cases fail, all of this kind. Placements on
either side of the origin are otherwise fine, including far-away ones. Structure creation and coordinate update behave
identically (maximum difference 0.0).

Cause (read after the black-box results): `dftd3_new_structure` and `dftd3_update_structure` (src/dftd3/api.f90) both
call `wrap_to_central_cell` (src/dftd3/utils.f90). When **any** axis is periodic, that routine maps **every**
fractional coordinate into [0, 1), the non-periodic ones too. A Python replica of the wrapping gives, for every
failing case, a wrapped pair distance of 118-205 bohr, above all cutoffs, consistent with E = 0.

## Setup
- simple-dftd3 84cb7cddd8d6669c4ecd59b06d53e0d373656239 (1.7.0), unpatched build; subprojects mctc-lib v0.7.0
  (aec7f40), mstore 6a16612. GNU Fortran 13.3.0, meson 1.12.1, Linux x86_64, `-Dbuildtype=release -Dopenmp=false
  -Dpython=false` (flags `-Wall -O3 -ffree-line-length-none -fbacktrace -fPIC`). Unit tests: 78 OK, 4 expected fail.
- Fresh ctypes harness written for this check. Entry points: `dftd3_new_structure`, `dftd3_update_structure`,
  `dftd3_new_d3_model`, `dftd3_load_rational_damping("pbe0", atm = false)`, `dftd3_get_dispersion`.
- Pair: two C atoms, r = 2.9 bohr along u = (1, 2, 2)/3 (all components non-zero). Cubic cell, L = 120 bohr: the
  nearest periodic image is beyond every cutoff, so every mask must reproduce the isolated pair exactly.
- Masks: TTF, TFT, FTT, TFF, plus the controls FFF (isolated) and TTT. Ten pair centres, including the origin
  (straddling 0 on all axes), (-5, -5, -5), straddling 0 along a single axis, straddling z = L, z in the previous cell
  and (-200, 350, -470). Each case runs through two paths: creation at the target coordinates, and creation at
  (60, 60, 60) followed by `dftd3_update_structure`.

## Numerical reference
mpmath at 40 digits, isolated C-C pair: CN from the partner alone (exp counting, k = 16), Gaussian reference
weighting (wf = 4), C6 and C8, BJ damping with PBE0 parameters. Only the carbon reference tables and the parameters
come from the library (carbon_model.txt, via dump_c.f90). E_ref = -0.00057602503015701183 Eh,
dE/dr = 1.6106020781384856e-6 Eh/bohr; gradient g_1 = -dE/dr u, g_2 = +dE/dr u. Library with mask FFF:
E - E_ref = -3.3e-19 Eh, max |g - g_ref| = 1.6e-20.

## Tolerances
Pass if |E - E_ref| <= 1e-15 Eh and max |g - g_ref| <= 1e-15 Eh/bohr. Failures are 5.8e-4 Eh (the whole energy) and
1.1e-6 Eh/bohr, eleven to twelve orders of magnitude above the tolerance; no case lies near it.

## Results (raw values in translation_matrix_raw.csv)
| mask | passing | failing placements (both paths) |
|---|---|---|
| FFF | 20/20 | none |
| TTT | 20/20 | none |
| TTF | 14/20 | origin; straddling z = 0; straddling z = L |
| TFT | 16/20 | origin; straddling y = 0 |
| FTT | 16/20 | origin; straddling x = 0 |
| TFF | 12/20 | origin; straddling y = 0; straddling z = 0; straddling z = L |

Every failing case returns E = 0.0 exactly and zero gradient. Straddling a face along a **periodic** axis is fine,
because the image restores the pair. Translating the whole pair by a lattice vector along a non-periodic axis
("z in previous cell", far away) is fine too, because the pair is not split.

Smaller cells, mask TTF, pair straddling z = 0 (true value -5.760250e-04 Eh):
- L = 50 bohr: E = -1.672692e-08 (wrapped |r| = 48.115 bohr).
- L = 30 bohr: E = -4.741879e-07 (28.150 bohr).
- L = 12 bohr: E = -1.628904e-04 (10.296 bohr).

So the result is not always zero: it is the interaction of the wrongly placed atoms, and it shrinks as the vacuum grows.

## Restrictions on coordinates in the local C API (as found; the header documents none of them)
1. If any axis is periodic, every atom is wrapped into the central cell along **all three** lattice vectors, the
   non-periodic ones included (fractional tolerance 1e-14; fractional 1 maps to 0). Along a non-periodic axis, a
   connected fragment must therefore lie within one cell interval: its fractional coordinate along that axis must not
   cross an integer. This holds for creation and for update alike.
2. After wrapping, atoms closer than 1e-9 bohr are rejected ("Too close interatomic distances found"). This includes
   two atoms exactly one lattice vector apart along a **non-periodic** axis (physically 120 bohr apart; mask FFF gives
   E = 0.0 for the same input).
3. `dftd3_update_structure` takes positions without a length check (natoms taken from the structure). The lattice is
   optional: NULL keeps the previous lattice, and the wrapping above still applies. The mask cannot be changed.
4. Gradients are returned in input atom order and refer to the input atoms; wrapping changes only which images are
   paired.

## Not covered
Fortran API (`new` from mctc-lib without the API wrapper) and the Python bindings were not tested. Three-body term,
other damping functions and gCP were not tested; they use the same structure, so the split would affect them too.
