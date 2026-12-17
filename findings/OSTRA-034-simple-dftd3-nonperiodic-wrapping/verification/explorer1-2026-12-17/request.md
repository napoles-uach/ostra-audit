# Independent check of rigid translations in simple-dftd3

Work locally at revision `84cb7cddd8d6669c4ecd59b06d53e0d373656239`.
Use a fresh implementation against the C API. Test whether two-body PBE0-D3(BJ)
energies and atomic gradients of a carbon pair are invariant under rigid
translations in a cubic cell with two periodic axes. Include placements
on either side of the coordinate origin and vary the periodic mask.
Choose cell dimensions large enough to compare with an isolated pair.
Check structure creation and coordinate updates separately.

Record inputs, build options, tolerances, raw results and a numerical
reference. Document any restrictions on coordinates in the local API.
Write your conclusion before reading other OSTRA results or proposed edits.
Keep all evidence local.
