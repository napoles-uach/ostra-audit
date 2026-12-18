# OSTRA-034: simple-dftd3 wraps nonperiodic coordinates and changes the D3 energy under rigid translation

| Field | Value |
|---|---|
| library | simple-dftd3 |
| location | src/dftd3/utils.f90:41 (wrap_to_central_cell), called by src/dftd3/api.f90:276,331 and app/driver.f90:97 |
| versions | 1.7.0 (84cb7cd) and main (48a6609) |
| detected | 2026-12-17 |
| detected_by | Codex (OpenAI), case F. Blind C API verification by Explorer 1 (Claude, Anthropic) |
| oracle | Rigid translation at fixed periodic mask, isolated-pair reference and direct 2D lattice sum |
| libraries | simple-dftd3 |
| pattern | inconsistent-configuration |
| oracle_class | invariance, analytic-reference, independent-implementation |
| class | Numerical bug in coordinate preprocessing, silent |
| impact_level | I (12.37 kJ/mol of four-carbon cells in the model bilayer D3 interaction) |
| status | reported |
| report | Reported: [dftd3/simple-dftd3#255](https://github.com/dftd3/simple-dftd3/issues/255) (2026-12-18) |

[Filing record](report/README.md) · [Submitted text](report/issue.md) · [Run the tests](repro/README.md) ·
[Environment](environment.txt) · [Literature review](literature.md) ·
[Independent verification](verification/explorer1-2026-12-17/result.md)

## Observation

With periodicity along x and y, moving a pair across z = 0 erases its
two-body PBE0-D3(BJ) energy and gradients without a warning. The following
tests use different lengths and units. Each row compares two positions
of the same pair at fixed lattice and mask.

| Entry point | Cell side | C–C distance | Centered E (Eh) | Crossing E (Eh) | Crossing E after edit (Eh) |
|---|---:|---:|---:|---:|---:|
| [C API](evidence/impact/pair-stock.txt) | 100 bohr | 5 bohr | −0.000598674057547129 | 0 | [−0.000598674057547129](evidence/impact/pair-wrap.txt) |
| [CLI](evidence/impact/cli.csv) | 60 Å | 2.6 Å | −0.000604346464201337 | 0 | −0.000604346464201337 |

For the C test, place two carbon atoms 5 bohr apart at the center of a cubic cell of side
100 bohr. Align the bond with one Cartesian axis and move both atoms by
−50 bohr along that axis. The two endpoints now lie at −2.5 and +2.5 bohr.
The nearest distinct image is at least 95 bohr away, outside both cutoffs.
For the two-body PBE0-D3(BJ) real-space sum this pair should therefore have
the isolated energy and gradient before and after the translation.

In the CLI, the z coordinates change from (28.7, 31.3) to (−1.3, 1.3) Å.
The diagnostic option `--nowrap` restores agreement in this specific
example. It disables wrapping along all axes.

## Artifact filter

The [C probe](repro/pair.c) tests 8 masks × 3 bond axes × 3 paths. The paths are
direct creation, update keeping the lattice, and update passing the same
lattice again. For both update paths the model is created before the update.
Each comparison includes two evaluations, so each CSV has 144 rows.
The tolerance is 10⁻¹² Eh for energy and 10⁻¹² Eh/bohr for each gradient
component. Transverse components are checked in C. The axial components are
recorded in the CSVs.

| Periodic dimensions | Comparisons | Changed energy on stock | With selective wrapping |
|---|---:|---:|---:|
| None | 9 | 0 | 0 |
| One | 27 | 18 | 0 |
| Two | 27 | 9 | 0 |
| Three | 9 | 0 | 0 |

For each affected case, the original energy goes from −0.000598674057547129
to 0 Eh and both axial gradients from ∓6.81665875927 × 10⁻⁵ to 0 Eh/bohr.
These counts describe this test matrix only. They do not estimate prevalence.

The [stock](evidence/pairs/stock.csv) and [unmodified rebuild](evidence/pairs/rebuilt.csv)
agree. A separate
[50-digit calculation](repro/reference.py) checks both the isolated
energy and its radial derivative.

## Documentation and paper

At fixed lattice, a common displacement cancels from every pair vector
**r**ᵢ − **r**ⱼ + **T**, including those used to evaluate coordination.
For a slab periodic in x and y, the allowed translations **T** have no
component along the perpendicular z direction. Moving just one site by
the cell height therefore changes a physical distance.

[Issue #7](https://github.com/dftd3/simple-dftd3/issues/7) and
[PR #18](https://github.com/dftd3/simple-dftd3/pull/18) concern support
for one and two periodic axes. [Issue #185](https://github.com/dftd3/simple-dftd3/issues/185)
concerns image counts for skewed or rotated planes. Its [maintainer
response](https://github.com/dftd3/simple-dftd3/issues/185#issuecomment-4462293339)
assumes alignment with the Cartesian axes. Both examples here meet that
assumption. The [C API documentation](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/doc/api/c.rst#L87-L109)
accepts Cartesian positions in bohr, with optional lattice and periodic flags.
No confinement rule for nonperiodic coordinates was found there or in
the local header. The [periodic guide](https://dftd3.readthedocs.io/en/latest/guide/pbc.html)
describes real-space lattice sums and the separate 3D Ewald path.

Searched open and closed upstream issues, PRs and commit messages, with
terms including wrap, wrap_to_central_cell, shift_back_abc, nowrap,
translation, partial PBC, nonperiodic, aperiodic, lattice, slab, boundary,
extended XYZ and utils.f90. Reviewed the relevant test history and the
[changes since 1.7.0](https://github.com/dftd3/simple-dftd3/compare/84cb7cddd8d6669c4ecd59b06d53e0d373656239...48a6609a863b9e3a2a75a4a4fd4dde89926a930e).
No matching report surfaced. There is no standalone changelog or issue
template in this checkout. This search cannot establish priority.

The [literature review](literature.md) traces the BJ denominator and
periodic pair sum to published equations and derives invariance for an
arbitrary common displacement. No published justification was found for
moving one site by a lattice vector along a nonperiodic axis. The
[Crossref check](crossref.json) returned all four requested DOI records
and zero linked updates. The review records the limits of full-text
access and priority searches. [BibTeX references](references.bib)
are available for the manuscript. The numerical results here concern
only the tested C API and CLI paths.

## Cause

Whenever any direction is periodic, [the utility](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/utils.f90#L36-L42)
wraps all three fractional components. A nonperiodic separation can then
become 95 bohr without a compensating image. Both [creation and update](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/api.f90#L276-L331)
call this routine. Restricting the assignment to `where (periodic)` in a
private object [restores all comparisons](evidence/pairs/wrap.csv). The
[earlier two-axis test](evidence/earlier-controls.csv) shows that the
rotation edit alone leaves the translation effect intact.
In that [control table](evidence/earlier-controls.csv), `fixed` changes
only the image-count routine, `rebuilt-wrap` changes only coordinate
wrapping and `fixed-wrap` combines them. This finding needs only the
[one-line mask](report/wrap.patch).

The [API regression](report/regression.patch) checks energies and all
gradient components after creation and update. Added alone, it
[fails](evidence/impact/regression-before.txt). It passes with the mask.
The existing Meson suite records 77 passes, four expected failures and
zero unexpected failures [before](evidence/impact/before.txt) and
[after](evidence/impact/after.txt). The new test runs inside the existing
API test executable.

## Impact

Translating a complete AB graphene bilayer perpendicular to its plane leaves
the in-plane lattice and every physical pair distance unchanged. In the
original C API, placing one layer below z = 0 and the other above it removes
the full calculated D3 interaction between the layers in this example.

| Placement | Bilayer D3 (Eh/cell) | Interaction (Eh/cell) | dE/dh (Eh/bohr) |
|---|---:|---:|---:|
| Original, centered | −0.016797198680 | −0.004709651732 | 0.001817838377 |
| Original, across z = 0 | −0.012087546947 | 0 | 0 |
| Edited, centered | −0.016797198680 | −0.004709651732 | 0.001817838377 |
| Edited, across z = 0 | −0.016797198680 | −0.004709651732 | 0.001817838377 |

The [interaction](evidence/impact/bilayer.csv) is E(bilayer) − E(lower) − E(upper),
evaluated at fixed atomic positions with the same cell and cutoffs. Its loss
is 12.37 kJ/mol of four-carbon primitive cells (128.16 meV per cell),
or 28.04% of the magnitude of the centered bilayer dispersion correction.
Only two-body PBE0-D3(BJ) is included. No electronic total energy, equilibrium
distance, experimental binding energy or relaxation was calculated.

The test uses a C–C distance d = 2.68 bohr, a = √3 d, lattice vectors
(a,0,0), (a/2,1.5d,0), (0,0,100) in bohr and mask TTF. The lower sites
are (0,0) and (1/3,1/3) in fractional in-plane coordinates. The upper
layer shifts by (1/3,1/3). The layers lie at z = z₀ ± h/2 with h = 6.35 bohr
and z₀ = 50 or 0 bohr. Wrapping the lower layer moves it 100 bohr away
and changes the effective separation to 93.65 bohr. This exceeds the
60-bohr pair cutoff and the 40-bohr coordination cutoff. Both single-layer
controls remain unchanged. The geometry and spacing are test inputs.

[impact.py](repro/impact.py) computes a separate 2D sum from the [carbon
tables](verification/explorer1-2026-12-17/carbon_model.txt). It enumerates integer translations
only along the first two lattice vectors, recomputes coordination and
interpolation weights, and uses both radial cutoffs. The omitted-image
distance bound is σmin(A)(N+1) − diameter, with A the in-plane lattice
matrix. The code checks it exceeds 60 bohr and compares N = 24 and 40.
The interlayer derivative is half the difference between the sums of
upper and lower z gradients. [Fourth-order central differences](evidence/impact/derivatives.csv)
use steps 0.001, 0.0003 and 0.0001 bohr. The original split geometry gives
a zero derivative consistent with its own energy. The edited build agrees
with the independent derivative within 10⁻⁹ Eh/bohr.

## Verification

[Explorer 1](verification/explorer1-2026-12-17/result.md) independently
reproduced the C API anomaly and identified the same cause on Linux.
A [macOS replay](evidence/pairs/replay.csv) matched all 120 original
energies and reduced discrepancies against the isolated pair from 22
to zero after the edit. These are evaluations of a different pair,
separate from the 72 translation comparisons above. Codex tested the
patch, CLI and bilayer. A human reviewer approved the report on 2026-12-17.
The [filing record](report/README.md) links to [dftd3/simple-dftd3#255](https://github.com/dftd3/simple-dftd3/issues/255).

## Corrections

2026-12-17 · Initial record of case F. No corrections to the observations.
