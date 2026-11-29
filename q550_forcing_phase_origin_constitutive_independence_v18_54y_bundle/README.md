# Q550 — v18.54y Forcing-Phase Origin & Constitutive Independence Audit

Tests source-level phase genealogy from the authenticated historical material RHS, beyond pre-spline phase affinity.

1. SHA/CRC and output-manifest authenticate v18.54x sendback and entire embedded v18.54i Fix1 ancestry.
2. Identify literal external phase dependence in `torque.material_rhs(Y,phase,kappa,p)` and `force_components`.
3. Reconstruct the authenticated 10D source at recovered phase, then vary phase **at fixed 11D state** (no future fitting).
4. Plot counterfactual source mismatch vs phase perturbation and deviation from nodal affine law.
5. Explicitly distinguish prescribed external phase from an autonomous phase variable.

Requires Python 3.13, numpy, scipy, matplotlib. Physical audit is run on the user's server; no independent model phase ODE is presumed.

```bash
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --preflight
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --require-parent
```

All script comments and scientific reports in English. Source archive preserves exact ancestry with matched folder hierarchy.
