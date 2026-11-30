# Q550 v18.55h — Scientific decision rules

## The object of study

Do two directions selected by the same authenticated phase-source generator transport differently, and do their rates relate to overlap event geometry? Can a descriptive relative phase survive window/detrending changes? No material genesis, field independence or constitutive claim is assumed.

## Kinematic identities

Let `u` and `v` be orthonormal and `P=uuT+vvT`. Define `spin=v dot u'`, `n_u=(I-P)u'`, `n_v=(I-P)v'`. Then, in the smooth limit, `u'=spin*v+n_u`, `v'=-spin*u+n_v` and `||P'||_F/sqrt(2)=sqrt(||n_u||^2+||n_v||^2)`. For transverse response vector `b=B*v`, `b'=B'*v-B*spin*u+B*n_v`.

These are **identities**, not new physical laws. The source already enforces an algebraic wedge/rank-two structure.

## Required controls

1. Verify SHA-256 of all distributed sources; verify previous output manifests and original thirty v18.55g source hashes. Do not list `__pycache__` or `.pyc` files.
2. On synthetic input, verify derivative identities, one common global SO(5) covariance, local SO(2) spin shift with unchanged plane speed, and rejection of phase for nonoscillatory signals.
3. Reconstruct u/v from authenticated physical-source trajectories on three sampling grids, no new IVPs or refit. Check finite-difference errors across resolution; note the inherited nonuniform first interval.
4. Original and autonomous branches are genealogically related; never count them as independent replications.
5. Hilbert phase is conditional: 3 or more zero-crossing cycles in both residuals, non-negligible variance and at least 70% reliable interior analytic envelope. Ineligible relative phases must be null. Report smoothing and detrending dependence.
6. Events from v18.55e and reconstructed vectors are related observables; their association is not independent evidence or causation.
7. Never infer viscosity, entropy production, material memory, dynamical transport connection, independent coupled-field evolution or energetic dissipation from this geometry-only audit.

## Report classification

`DIFFERENTIAL_TRANSPORT_RELATIVE_PHASE_GEOMETRIC_RECONSTITUTION_NUMERICAL_DIAGNOSTIC_ONLY`.
