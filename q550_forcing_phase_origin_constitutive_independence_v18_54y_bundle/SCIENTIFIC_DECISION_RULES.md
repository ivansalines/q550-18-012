# Scientific decision rules — v18.54y

* A source function taking `phase` as explicit input is phase-driven by prescription; small reconstruction errors cannot establish autonomous phase generation.
* Fixed-state phase perturbations identify sensitivity and attribution, not independent causal experimental identification.
* If the authenticated source reconstructed at phase has large mismatch, FAIL and investigate clock normalization or source conventions.
* Do not infer a dynamical phase ODE from `CubicSpline` or an affine fit to phase-inverted source nodes.
* The force's phase-periodic symmetry may prevent global unique inversion; audit local basis rank and report limitations.
