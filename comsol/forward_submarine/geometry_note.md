# COMSOL forward-model geometry status

## Current local model: simplified proxy only

`src/exp1_baseline_ees/build_submarine_reduced_field.m` builds and solves a
reduced-field magnetostatic model in COMSOL. Its hull is an ellipsoid with
semiaxes `(16, 2.5, 2.5) m`, centered at the origin. A rectangular sail
approximation has size `(4, 1.6, 2) m` and lower corner `(-2, -0.8, 2.2) m`.
The hull and sail are united, and the magnetic-shielding boundary condition
uses thickness `0.05 m` and relative permeability `700`.

The surrounding air box is `120 x 100 x 100 m`, with lower corner
`(-60, -50, -50) m`. The model uses `MagnetostaticsNoCurrents` in reduced-field
mode, the three project background-field cases, and exports
`mu0_const*mfnc.redH{ x,y,z }` on the five standard sampling planes.

These dimensions describe the script's simplified proxy, **not** the official
COMSOL BeTSSi submarine geometry. The proxy exports are stored only under
`proxy_exports/`; they are not project truth data and must not be copied to
`data/sub_case*.csv` or used as official model-comparison ground truth.

## Blocking items for the official handoff

- The local COMSOL Application Library search did not return
  `magnetic_signature_submarine`; the expected geometry-sequence asset was not
  found in the checked COMSOL and user-document locations.
- Exact BeTSSi geometry measurements, four-level mesh-convergence results, and
  hollow-ellipsoid analytical verification are still outstanding.
- The official 15 truth CSVs, cleaned lightweight official `.mph`, publication
  figures, and paper section have not been produced.

Do not treat this proxy note or its outputs as completion of those items.
