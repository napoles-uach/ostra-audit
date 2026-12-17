# OSTRA-034 · Human review before filing

[Read the proposed issue](issue.md) · [Run the example](../repro/README.md) ·
[Inspect the fix](wrap.patch) · [Inspect the C regression](regression.patch)

**Decision requested.** Should the CLI and C API translation failure be
reported together as a coordinate preprocessing error? Both entry points
call the same routine. An axis-aligned cell suffices. The earlier
[rotation discussion](https://github.com/dftd3/simple-dftd3/issues/185)
addresses another mechanism.

The strongest evidence is the two-atom case. At fixed 2.6 Å separation,
the stock CLI loses the full pair energy at z = 0. A one-line edit
restores it. The [bilayer](../finding.md#impact) illustrates a possible
consequence for a calculated dispersion contribution. We cannot infer
its prevalence or the effect on a complete electronic calculation.

- [ ] Read the draft and rerun the two XYZ inputs. Compare the energies
      and gradients with [the table](../evidence/impact/cli.csv).
- [ ] Review the [blind test](../verification/explorer1-2026-12-17/result.md),
      [source attribution](../finding.md#cause) and [literature limits](../literature.md#search-record-and-limits).
      The three early papers were available only in part.
- [ ] Check the latest default branch and related open and closed issues
      and pull requests again. If the same cause has been reported,
      consider adding the new evidence to that discussion.
- [ ] Decide whether to file. Only after completing review, replace the
      draft's attribution with the human-reviewed signature in
      [REPORTING.md](../../../REPORTING.md), preview and file from a human
      account. Record any public link in the finding and regenerate the index.

No human sign-off or upstream submission is recorded here.
