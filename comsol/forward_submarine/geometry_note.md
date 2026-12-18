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
`submarine_forward_review_light.mph` is a lightweight saved copy of the proxy
model with geometry and physics retained but mesh and solution removed; it
must be remeshed and solved before use.

## Proxy-only diagnostics

`run_proxy_mesh_convergence.m` ran case1 at COMSOL automatic mesh settings
8, 6, 4, and 2. The resulting degrees of freedom were 1,704, 7,672, 48,037,
and 465,606. Successive feature-field magnitude changes at `(0,0,-15 m)` were
27.17%, 9.44%, and 6.47%; this proxy study therefore does **not** demonstrate
mesh independence. The results are in `proxy_mesh_convergence.csv`.

`verify_ellipsoid_shell.m` compares the proxy exports to a thin-shell dipole
estimate using ellipsoid demagnetizing factors. Its relative errors at
`z=-30 m` and `z=+15 m` are about 96.1% and 97.4%. This diagnostic fails as a
validation and is not the exact hollow-ellipsoid solution from the cited
reference.

`plot_proxy_forward_results.m` produces explicitly labeled proxy plots. The
3-D field lines are interpolated between sampled planes; the scalar-potential
slice is path-integrated from the plane data. Neither is an official-model
surface-field or COMSOL scalar-potential export.

## Blocking items for the official handoff

- The local COMSOL Application Library search did not return
  `magnetic_signature_submarine`; the expected geometry-sequence asset was not
  found in the checked COMSOL and user-document locations.
- The official COMSOL web endpoint could not be reached from this machine;
  third-party copies were not used because their provenance and redistribution
  rights are unclear.
- Exact BeTSSi geometry measurements, official-geometry mesh convergence, and
  hollow-ellipsoid analytical verification are still outstanding.
- The official 15 truth CSVs, cleaned lightweight official `.mph`, publication
  figures, and paper section have not been produced. The local lightweight
  `.mph` is only the simplified proxy model.

Do not treat this proxy note or its outputs as completion of those items.
