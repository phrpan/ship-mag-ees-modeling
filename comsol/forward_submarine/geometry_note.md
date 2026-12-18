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

## Proxy mesh and field checks

`run_proxy_mesh_convergence.m` ran case1 at COMSOL automatic mesh settings
8, 6, 4, 2, and 1. The degrees of freedom were 1,704, 7,672, 48,037, 465,600,
and 2,243,885. At the finest transition (setting 2 to 1), the three-component
vector field changed by 2.46% at `(0,0,-15 m)` and by 1.71% in relative L2
norm over the full `z=-15 m` plane. The runner requires both measures to be
below 3%; this establishes numerical mesh stability for this proxy geometry
at the sampled plane, not accuracy of the assumed geometry. Results are in
`proxy_mesh_convergence.csv`.

The standard 15 files are generated into `data/` by
`generate_simulated_dataset.m`, using setting 1. Their full COMSOL model
generation metrics and local divergence estimates are in
`data/generation_metrics.csv`. The six-column, 1681-point grid and magnitude
checks are run by `validate_simulated_dataset.m`. At four off-body points,
the normalized local central-difference divergence RMS values were 4.60%,
5.82%, and 6.41% for cases 1–3, respectively.

`verify_spherical_shell_reference.m` independently checks the reduced-field
and magnetic-shielding implementation against the exact concentric spherical
shell solution (`R_outer=2 m`, `d=0.05 m`, `mur=700`). At six axis/equator
points from 5 to 12 m, the maximum relative field error was 3.52%. This is a
solver/physics verification case, **not an exact analytical solution for the
ellipsoidal proxy hull**; its results are in
`spherical_shell_analytic_check.csv`.

`verify_ellipsoid_shell.m` compares the proxy exports to a thin-shell dipole
estimate using ellipsoid demagnetizing factors. Its relative errors at
`z=-30 m` and `z=+15 m` are about 96.1% and 97.4%. This diagnostic fails as a
validation and is not the exact hollow-ellipsoid solution from the cited
reference.

`plot_proxy_forward_results.m` produces explicitly labeled proxy plots. The
3-D field lines are interpolated between sampled planes; the scalar-potential
slice is path-integrated from the plane data. Neither is an official-model
scalar-potential export. The case1 surface tangential-field plot is sampled on
the ellipsoidal hull approximation and does not include a resolved sail
surface.

## Handoff boundary

- The local COMSOL Application Library search did not return
  `magnetic_signature_submarine`; the expected geometry-sequence asset was not
  found in the checked COMSOL and user-document locations.
- The official COMSOL web endpoint could not be reached from this machine;
  third-party copies were not used because their provenance and redistribution
  rights are unclear.
- Exact BeTSSi geometry measurements, official-geometry mesh convergence, and
  hollow-ellipsoid analytical verification are still outstanding.
- `data/sub_case*_z*.csv` now contains 15 reproducible **simulated proxy**
  files for team development. They are not official BeTSSi truth data.
- `submarine_forward_review_light.mph` is only the simplified proxy model;
  its mesh and solution were removed, so it must be remeshed and solved.
- Generated figures and the paper section are proxy-stage outputs and must be
  replaced or clearly labeled if official geometry becomes available.

Do not treat proxy mesh convergence or spherical-shell verification as proof
that the official BeTSSi model has been reproduced.
