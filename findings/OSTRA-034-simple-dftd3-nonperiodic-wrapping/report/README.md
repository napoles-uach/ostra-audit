# OSTRA-034 · Approved report, pending submission

[Read the proposed issue](issue.md) · [Run the example](../repro/README.md) ·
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

## Filing checklist

- [ ] Confirm the human rerun of the [two XYZ inputs](../repro/README.md#quick-comparison)
      against the [CLI table](../evidence/impact/cli.csv). The automated
      rerun above is recorded separately.
- [ ] If time has elapsed, check for changes or duplicate reports again.
- [ ] From a human account, preview the [approved text](issue.md) in
      [simple-dftd3](https://github.com/dftd3/simple-dftd3/issues/new).
      Use its first heading as the title and the remaining Markdown as the body.
- [ ] After filing, add the public URL and date to the [finding](../finding.md)
      and regenerate both indexes per [REPORTING.md](../../../REPORTING.md).
