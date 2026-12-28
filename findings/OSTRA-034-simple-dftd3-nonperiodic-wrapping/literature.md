# OSTRA-034 · Does D3(BJ) allow wrapping along a nonperiodic axis?

**Review dated 17 December 2026.** The two-body dispersion energy and
atomic gradients must survive a common translation at fixed lattice and
periodic mask. For an xy-periodic slab, replacing a *single* atom by its
image along z can change the physical structure. We found no scientific
prescription or documented input restriction that justifies doing so in
the tested C API and CLI. The evidence supports reporting a coordinate
handling defect in simple-dftd3. Priority and maintainer intent remain open.

[Report](finding.md) · [Submitted text](report/issue.md) · [BibTeX](references.bib) ·
[Crossref queries and responses](crossref.json)

## Scientific basis

The following locations identify which equations were checked. The
page numbers for the two manuscripts refer to the linked arXiv versions.

| Source | Material reviewed | Bearing on OSTRA-034 |
|---|---|---|
| Grimme, Antony, Ehrlich & Krieg (2010), [original D3 paper](https://pubmed.ncbi.nlm.nih.gov/20423165/), JCP 132, 154104 | Abstract and publication metadata | Atomic coordination numbers control interpolation of the dispersion coefficients. A translation test must preserve the environment as well as the pair distances. |
| Grimme, Ehrlich & Goerigk (2011), [damping comparison](https://onlinelibrary.wiley.com/doi/10.1002/jcc.21759), JCC 32, 1456–1465 | Publisher abstract and metadata | The BJ variant changes short-range damping and retains D3 coefficient construction. |
| Grimme group, Bonn (2016), [DFT-D3 manual, version 3.2 rev. 0](https://www.chemie.uni-bonn.de/grimme/de/software/dft-d3/man.pdf/@@download/file/man.pdf) | §1.2, p. 2, Eqs. (4)–(6) and §1.4, p. 4, Eq. (12) | The first group supplies the BJ denominator. The second supplies the periodic image sum, self exclusion and separate cutoffs. Eq. (12) alone omits the damping factors. |
| Reckien, Janetzko, Peintinger & Bredow (2012), [periodic D3](https://juser.fz-juelich.de/record/22903), JCC 33, 2023–2031 | Institutional abstract and metadata | Reference-cell and neighbouring-cell pairs contribute. The paper addresses convergence of coordination numbers when extending the molecular model to periodic systems. |
| Van Troeye, Torrent & Gonze (2016), [periodic forces](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.93.144304), PRB 93, 144304 | [Manuscript](https://arxiv.org/pdf/1801.08741#page=4), §II, pp. 4–5, Eqs. (1)–(7) | The cell sum depends on relative positions and coordination-dependent weights. The discussion after Eq. (7) uses cell equivalence. The arbitrary common shift below follows separately by cancellation. |
| Weymuth, Proppe & Reiher (2018), [statistical analysis of dispersion corrections](https://doi.org/10.1021/acs.jctc.8b00078), JCTC 14, 2480–2494 | [Manuscript](https://arxiv.org/pdf/1801.08580#page=4), §2, p. 4, Eqs. (1), (3), (4) | The radial pair energy and BJ damping reproduce the same denominator as the Bonn manual. |
| Ehlert (2024), [Simple DFT-D3](https://joss.theoj.org/papers/10.21105/joss.07169.pdf), JOSS 9, 7169 | Software paper, especially p. 1 | Identifies the reimplementation and interfaces. It gives no rule requiring all Cartesian positions to lie inside a fictitious nonperiodic interval. |

### Derivation for the tested domain

For mask TTF the lattice of allowed translations is
$\Lambda=\{m\mathbf a+n\mathbf b\mid m,n\in\mathbb Z\}$. Write
$r_{ijT}=\lVert\mathbf x_i-\mathbf x_j-\mathbf T\rVert$.
Combining the periodic pair enumeration with the BJ kernel gives the
following form for the tested sharp-cutoff two-body calculation.

$$
E_2=-\frac12\sum_{ij}\sum_{\mathbf T\in\Lambda}'\!
\mathbf 1_{r_{ijT}\le R_2}
\sum_{k\in\{6,8\}}
\frac{s_k C_{k,ij}}{r_{ijT}^{k}+D_{ij}^{k}},
\qquad
D_{ij}=a_1\sqrt{C_{8,ij}/C_{6,ij}}+a_2.
$$

The prime excludes the zero-displacement self term. The coefficient
ratio and interpolation weights are evaluated for the same physical
environment. For any vector $\mathbf t$, even perpendicular to the slab,

$$
(\mathbf x_i+\mathbf t)-(\mathbf x_j+\mathbf t)-\mathbf T
=\mathbf x_i-\mathbf x_j-\mathbf T.
$$

Each distance, neighbour selection, coordination weight and energy term
is unchanged. Differentiating this identity with respect to each atomic
position preserves each gradient wherever the energy is differentiable.
The counterexample is far from both radial cutoffs. Finite differences
of an incorrectly preprocessed geometry can still agree with the
reported gradient, as the [bilayer results](evidence/impact/derivatives.csv) illustrate.

A different operation replaces each site by $\mathbf x_i+\mathbf L_i$.
When every $\mathbf L_i$ belongs to $\Lambda$, changing the image index
by $\mathbf L_i-\mathbf L_j$ merely reorders the physical pair set.
This argument assumes complete enumeration inside the cutoff. It fails
if the *difference* of the two shifts has a component along the excluded
axis. Both atoms can move by the same amount along z without a problem.
This explains why negative coordinates alone do not predict a failure.

### Which numerical choices matter?

The historical Bonn manual uses 95 bohr for the dispersion cutoff. The
tested [simple-dftd3 version](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/cutoff.f90#L25-L49)
uses 60 bohr for pairs and 40 bohr for coordination. Van Troeye et al.
include extra damping of the coordination sum in Eqs. (6)–(7). The
[local implementation](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/ncoord.f90#L118-L135)
uses a finite cutoff and exponential counting. All these prescriptions
depend on distances. None introduces a preferred origin.

In the [C example](repro/translation_repro.c), a real 5-bohr separation becomes
95 bohr in a 100-bohr box. The [CLI example](repro/pair-crossing.xyz) instead
changes 2.6 Å to 57.4 Å in a 60 Å box. Both artificial distances exceed
the actual cutoffs. The missing image has no compensating z translation.
The [measured 12.37 kJ/mol](evidence/impact/bilayer.csv) is specific to OSTRA's
four-carbon model and dispersion settings. It is not a literature value
for graphite cohesion.

## Input conventions and implementation

- The [C API](https://dftd3.readthedocs.io/en/latest/api/c.html) and
  [pinned reference](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/doc/api/c.rst#L87-L109)
  specify Cartesian positions in bohr and optional lattice data. Creation
  accepts three flags. No requirement to recenter nonperiodic coordinates
  was found. The [periodic guide](https://dftd3.readthedocs.io/en/latest/guide/pbc.html)
  distinguishes the real-space sum from the three-dimensional Ewald route.
- The [extended XYZ reader](https://github.com/grimme-lab/mctc-lib/blob/aec7f40ccf1b0dceb9156ae6dc6667fd61206916/src/mctc/io/read/xyz.f90#L213-L230)
  parses the per-axis flags. As a separate convention check,
  [ASE's wrap_positions](https://docs.ase-lib.org/_modules/ase/geometry/geometry.html#wrap_positions)
  shows an explicit example retaining negative z for mask TTF. This is
  context for the expected representation, not an ASE execution test.
- The [wrapping routine](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/utils.f90#L29-L45)
  acts before the [coordination and energy calls](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/disp.f90#L121-L164).
  The [BJ calculation](https://github.com/dftd3/simple-dftd3/blob/48a6609a863b9e3a2a75a4a4fd4dde89926a930e/src/dftd3/damping/rational.f90#L450-L490)
  then sees the changed distances. The [one-line edit](report/wrap.patch) restricts
  wrapping to periodic components and leaves the model parameters intact.
- The [maintainer response to #185](https://github.com/dftd3/simple-dftd3/issues/185#issuecomment-4462293339)
  addresses Cartesian alignment of the periodic plane. OSTRA-034 reproduces in a
  cubic box with two periodic vectors in xy, an orthogonal z vector and
  no rotation. The earlier mask-axis edit [leaves the translation effect unchanged](evidence/earlier-controls.csv).

## Search record and limits

On 17 December 2026 we searched publisher records, PubMed, arXiv,
the Bonn manual, the project documentation and GitHub. We combined
the original titles and DOIs with erratum, correction and corrigendum.
Symptom searches combined simple-dftd3 or DFT-D3 with partial PBC,
nonperiodic, slab, wrapping, translation invariance and coordinates.

The [archived Crossref responses](crossref.json) contain the exact URLs
and returned DOI lists. The control found all four targeted works
(2010, 2011, 2012 and 2016). The identical DOI filter with
[has-update:true](https://www.crossref.org/documentation/retrieve-metadata/rest-api/rest-api-filters/)
returned zero. This checks updates deposited as linked DOIs for those four
works only. It cannot rule out unlinked corrections, in-place changes or
errata outside the indexed records. The 2018 and 2024 papers were used
as supporting sources outside that four-DOI check.

On GitHub we repeated searches of open and closed issues and PRs, including
titles, bodies and comments. The exact terms were `wrap_to_central_cell`,
`nonperiodic`, `non-periodic`, `translation`, `partial PBC` and `nowrap`.
[205](https://github.com/dftd3/simple-dftd3/issues/205) and
[206](https://github.com/dftd3/simple-dftd3/issues/206) are lint reports,
[73](https://github.com/dftd3/simple-dftd3/issues/73) concerns PySCF and
[185](https://github.com/dftd3/simple-dftd3/issues/185) concerns skewed
cells. No matching report was located. The default branch still resolved
to 48a6609a863b9e3a2a75a4a4fd4dde89926a930e at this check.

**Conclusion for reporting.** Describe the reproducible C API and CLI
behaviour, the fixed geometry and the tested edit. No source reviewed
identifies selective displacement along a nonperiodic direction as part
of D3(BJ). We did not obtain complete journal texts for the 2010, 2011
or 2012 papers. The equation-level argument uses the accessible manual
and manuscripts cited above. The evidence supports the reported symptom
without establishing novelty or the maintainers' intended policy.
