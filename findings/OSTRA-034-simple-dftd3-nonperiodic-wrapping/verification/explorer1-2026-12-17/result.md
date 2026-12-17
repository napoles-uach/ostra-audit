# OSTRA-034 · Independent C API test

**Confirmed, cause identified.** Explorer 1 (Claude, Anthropic) tested
unmodified 1.7.0 on Linux using a separate ctypes implementation.
The [request](request.md) specified the physical invariant and entry
points. It gave no reference energies, exact geometry or proposed edit.
The [original report](REPORT.md) records the blind result and subsequent
source inspection. Codex tested the correction separately.

The [inputs](inputs.json) define a 2.9-bohr pair along (1,2,2)/3 in a
120-bohr cube. Ten centers, six masks and two C API paths give 120
evaluations. Both paths agreed. The [raw results](translation_matrix_raw.csv)
show 22 failures, all when the pair straddled a face normal to a
nonperiodic direction in a partially periodic cell.

| Mask | Linux original | macOS original | macOS with selective wrapping |
|---|---:|---:|---:|
| FFF | 0/20 | 0/20 | 0/20 |
| TTT | 0/20 | 0/20 | 0/20 |
| TTF | 6/20 | 6/20 | 0/20 |
| TFT | 4/20 | 4/20 | 0/20 |
| FTT | 4/20 | 4/20 | 0/20 |
| TFF | 8/20 | 8/20 | 0/20 |

The original ctypes script was unavailable in the supplied material.
The [C replay](../../repro/replay.c) and [comparison](../../repro/replay.py)
use the recorded geometry and CSV. All 120 original energies agree
exactly as float64 on macOS for both revisions. In the [main replay](../../evidence/pairs/replay.csv)
the largest absolute errors after the edit are below 6 × 10⁻¹⁹ Eh for
energy and 5 × 10⁻¹⁹ Eh/bohr for any gradient component.
The [table extractor](dump_c.f90) and [carbon data](carbon_model.txt)
support the [isolated reference](../../repro/reference.py). The replay
excludes the extra small-cell observations in the original report.

**Limitation of the supplied report.** Its isolated-pair value cannot
serve as a reference for the additional 12, 30 and 50 bohr cells. In-plane
replicas then lie inside the 60 bohr pair cutoff. Those rows are excluded
from the counts, impact estimate and proposed issue. The separate bilayer
calculation explicitly includes the in-plane lattice sum.
