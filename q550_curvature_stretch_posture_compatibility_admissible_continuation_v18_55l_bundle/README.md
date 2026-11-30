# Q550 — v18.55l: Curvature–Stretch–Posture Compatibility & Admissible Continuation Audit

**Classification:** `GEOMETRIC_RANK2_PROJECTOR_AND_PROJECTED_CURVE_COMPATIBILITY_DIAGNOSTIC_ONLY`

## The question and the distinction

The v18.55k near-circle turnback suggested a sharper geometric question: which continuations can simultaneously obey the curvature, arclength evolution, moving posture, and constraints implicit in the **same** model-derived rank-2 plane in R5? This v18.55l constructs **necessary** geometric compatibility tests before attributing elastic stresses, forces or a moving variational minimum.

The words *curvature* and *stretch* have an explicitly restricted meaning in this experiment:

- The actual authenticated model object is an evolving 2-plane P(xi) in R5, with rank(P)=2 and P^2=P.
- For an orthonormal 5x2 observer basis E(theta), the displayed 2x2 Gram matrix is G(theta,xi)=E(theta)^T P(xi) E(theta).
- Projected **arclength stretch** means ds_G/dxi=||dG/dxi||_F: arclength rate of the *Gram-matrix curve*, not the strain of a material strip.
- Projected **curvature** is its Euclidean curvature in Sym(2), the three-dimensional state space of symmetric 2x2 matrices, not the spatial curvature of an elastic filament. Curvature is ill-conditioned at near-zero speed.
- *Posture transport* references the true model-derived rank-2 5D plane speed in the authenticated h Fix1 source. b-magnitude and spin rates are secondary model-frame signals. None is a material stress.

## Two stronger geometric constraints

**1. A single four-view family, not four independent silhouettes.** The observer family in the original i audit is E(theta)=cos(theta)E + sin(theta)C, with E,C an orthogonal pair of 5x2 orthonormal bases. Therefore

    G(theta) = cos(theta)^2 G(0) + sin(theta)^2 G(90)
             + sin(theta)cos(theta) M.

The symmetric M is recovered from the authentic 15-degree view. The 30-degree view is then predicted **without fitting it**. This is an algebraic consistency test, not a new empirical law.

**2. Rank-two PSD matrix completion.** Let K=E^TPC, so M=K+K^T. Given M, its missing antisymmetric component is a single scalar `a`:

    K = 0.5*M + a*[[0,1],[-1,0]].

The 4x4 compression B=[[G(0),K],[K^T,G(90)]] must be a positive semidefinite contraction of rank at most 2. Since any 2-plane in R5 intersects any 4-plane in at least a line, B must have an eigenvalue 1. The numerical audit finds a scalar a that makes its spectrum approximately `[0,0,lambda,1]` while respecting 0<=lambda<=1. This restricts geometry, **not** physical dynamical accessibility.

## What is measured

- Four-view prediction residual on 129, 257 and 513 nested nodes in both authentic model-frame cases.
- A numerical 4D rank-two PSD completion defect per node and the missing skew scalar.
- Best projected circularity over **all viewing tilts 0–180 degrees**, not just the earlier 0–90 range. This is a chosen one-parameter family, not all 2D observer planes in R5.
- 0-degree Gram-state arclength rate, tangential and normal acceleration, conditioned state-space curvature, director-free traceless spectral-gap dynamics.
- Necessary differential contraction bound `||Gprime||_F <= sqrt(2) * model_plane_speed`, where a finite-difference/smoothing discrepancy is diagnostic, not a separate physical law.
- Necessary finite-interval reachability distance from a 2x2 Gram matrix to its nearest isotropic matrix versus its observed future model-plane path-speed budget over 0.25 xi. Passing that bound is **not sufficient** for any actual circular-state continuation.
- K's near-circle local turning events linked to compatible geometric variables.

## Provenance and reproducibility

- **K parent:** `inputs/v18_55k_authenticated_local_diagnostic_sendback.zip`, authenticated parent diagnostics from genuine i/h model data, not an independent physical integration.
- **I parent:** `inputs/v18_55i_authenticated_server_sendback.zip`, genuine server-derived model plane Gram matrices.
- **H parent:** `inputs/v18_55h_fix1_authenticated_server_sendback.zip`, genuine server-derived differential model-frame rates.
- All 73 original K-source artifacts are preserved in original bytes or relabeled top-level documents under `genealogy/v18_55k_*`, with K's original `SOURCE_MANIFEST.json`. K inherits the J/I/H/G and older physical-source genealogy.
- K/I/H parent sendback ZIPs are SHA256 checked as archives, then their internal output manifest entries individually SHA256 checked. Nested grids are **not independent replications**.
- All new v18.55l source scripts, minimum inputs, documentation, manifests, and figure-generation code are included.

## Server instructions

```bash
cd /root/elab1/hysteresis
B=q550_curvature_stretch_posture_compatibility_admissible_continuation_v18_55l_bundle
unzip -q "$B.zip"
set -o pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55l.sh" --preflight 2>&1 | tee v18_55l_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55l.sh" --require-parent 2>&1 | tee v18_55l_server.log
```

The full local dry run made 13 figures, 4 CSV files, `results/report.json`, `results/SCIENTIFIC_REPORT_SERVER.md`, 1,798 node rows, and 2 near-circle event rows from *inherited* genuine model data. The command automatically writes a complete `*_server_sendback.zip` to the parent working directory. The `results/` folder is created before figures.

## What this audit deliberately does not claim

A projected almost-circle is **not** a physical sphere, an oloid, a material surface, a forbidden transition, or a repulsive barrier. Geometric rank/PSD completion is a necessary algebraic condition, not a dynamical selection rule. No model-defined material strain/stress tensor, elastic constitutive law, constrained physical energy minimum or moving variational minimum is identified. A separate dynamical/variational study would be required.
