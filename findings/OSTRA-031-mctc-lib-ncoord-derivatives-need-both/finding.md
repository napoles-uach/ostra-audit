# OSTRA-031: mctc-lib: get_coordination_number leaves dcndr unset unless dcndL is also requested; with cut > 0 it rescales the unset memory

| Field | Value |
|---|---|
| library | mctc-lib |
| location | src/mctc/ncoord/type.f90:216-230 (present(dcndr) .and. present(dcndL)); cut_coordination_number |
| versions | mctc-lib 71a21af (main) |
| detected | 2026-11-26 |
| detected_by | Explorer 2 (Gemini 4 Neon, Antigravity), guided search round 1 (pattern implicit-api-contract); verified by explorer 1 (Claude) |
| oracle | API contract: every combination of optional outputs vs the full call, sentinel-initialized outputs |
| libraries | mctc-lib |
| pattern | implicit-api-contract |
| oracle_class | api-contract |
| class | Unenforced design contract (derivative outputs come as a pair; misuse fails silently) |
| impact_level | III (Fortran API of mctc-lib and its users in dftd4/simple-dftd3/tblite/multicharge; silent) |
| status | Reclassified as an unenforced design contract. Closed as not planned on 2026-11-28 |
| report | Reported [mctc-lib#166](https://github.com/grimme-lab/mctc-lib/issues/166) (2026-11-27). [Maintainer response](https://github.com/grimme-lab/mctc-lib/issues/166#issuecomment-7237515054) on 2026-11-28 |

Verifier (explorer 1, own Fortran program against mctc-lib 71a21af): H2O, erf counting function. dcndr requested
alone: left at the sentinel 999 (error 1e3); with cut = 1.5 the unset values are rescaled to 444-654 by
cut_coordination_number. Explorer 2: same for dcndL and dcndrlist; patch `patches/mctc-lib-ncoord.patch`
(38/38 tests, FD 7.5e-12).

Explorer's record: `agents/explorer2/exploracion5-contratos-snapshot-2026-11-26/reporte_contratos.md`; inventory of the 56 routines checked (positives and negatives):
`agents/explorer2/exploracion5-contratos-snapshot-2026-11-26/rutinas_revisadas.csv`.

## Maintainer response (2026-11-28)
mctc-lib#166 closed as "not planned" by the API designer (awvwgk), about 10 h after filing. Rationale, paraphrased:
pairing the gradient with the virial (dcndr with dcndL) is a deliberate design decision shared by D3, D4 and tblite,
since one component alone is not a complete derivative; erroring out on inconsistent arguments would probably be
better than local buffers. Consequences for OSTRA:
- The `present(a) .and. present(b)` convention is an intentional ecosystem-wide contract, not a propagated slip.
  What remains a defect is that the contract is neither documented nor enforced: misuse returns normally with an
  unwritten intent(out) array (and, with cut > 0, rescaled garbage).
- "Defect confirmed" was too strong for this finding; maintainer adjudication is the final oracle for contract
  findings. Re-evaluate 025, 026, 029, 030, 032, 033 under this reading before filing.
- Possible follow-up (pending human decision): offer a small PR that documents the pairing and returns an error from
  get_cn when only one derivative is passed, as the maintainer suggested.
