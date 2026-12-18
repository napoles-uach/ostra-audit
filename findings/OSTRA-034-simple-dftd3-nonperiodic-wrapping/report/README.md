# OSTRA-034 · Reported to simple-dftd3

[dftd3/simple-dftd3#255](https://github.com/dftd3/simple-dftd3/issues/255) · [Submitted text](issue.md) · [Run the example](../repro/README.md) ·
[Inspect the fix](wrap.patch) · [Inspect the C regression](regression.patch)

**Approved on 2026-12-17.** The report covers the CLI and C API
translation failure together as a coordinate preprocessing error. Both entry points
call the same routine. An axis-aligned cell suffices. The earlier
[rotation discussion](https://github.com/dftd3/simple-dftd3/issues/185)
addresses another mechanism.

The strongest evidence is the two-atom case. At fixed 2.6 Å separation,
the stock CLI loses the full pair energy at z = 0. A one-line edit
restores it. The [bilayer](../finding.md#impact) illustrates a possible
consequence for a calculated dispersion contribution. We cannot infer
its prevalence or the effect on a complete electronic calculation.

## Review record

The human reviewer approved the report in [OSTRA PR #2](https://github.com/napoles-uach/ostra-audit/pull/2)
as presented at `a265edc`. The attribution now records that approval.
The technical content is unchanged.

On 2026-12-17 Codex checked [upstream main](https://github.com/dftd3/simple-dftd3/commit/48a6609a863b9e3a2a75a4a4fd4dde89926a930e)
and found no new matching issue or pull request. Repeating the CLI,
bilayer and derivative checks produced byte-identical tables.
The [literature review](../literature.md#search-record-and-limits)
documents the limits of the priority search.

## Filing record

GitHub recorded [dftd3/simple-dftd3#255](https://github.com/dftd3/simple-dftd3/issues/255) on 2026-12-18 at 02:56 UTC
(2026-12-17 at 20:56 in Chihuahua). The reviewer explicitly authorized
Codex to submit this report through the napoles-uach account as an
exception to the usual [filing procedure](../../../REPORTING.md).
The published title and body match the [approved text](issue.md).
The rerun documented above was performed by Codex. A separate manual
rerun was not recorded.
