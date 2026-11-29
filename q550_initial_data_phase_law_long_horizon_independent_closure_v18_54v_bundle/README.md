# Q550 v18.54v — Initial-Data Phase Law & Long-Horizon Independent Closure Audit

## Scientific scope
Extended physical-clock (raw material RHS) integrations on horizons Δξ = 0.25, 0.5, 1, 2, 4, 8, using two step ceilings and two existing physical cases. No server integration is run during packaging.

**Four phase sources:** (1) `oracle_future_phase` = authenticated phase function queried into the future as a positive control; (2) `past_tangent` = past-only three-point derivative; (3) `past_quadratic` = past-only four-point second derivative; (4) `fixed_initial` = negative control. The latter three never query the future phase inside the IVP. All IVPs independently integrate the raw material RHS and generate their own clock rate.

**Important:** These are extrapolation controls from prior phase data, not a model-derived autonomous phase ODE. Nothing here certifies an initial-state-only phase law.

## Execute
```bash
cd /root/elab1/hysteresis
B=q550_initial_data_phase_law_long_horizon_independent_closure_v18_54v_bundle
unzip -q "$B.zip"
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --preflight | tee v18_54v_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --require-parent 2>&1 | tee v18_54v_server.log
```
The sendback is written to the outer `/root/elab1/hysteresis` directory as `q550_initial_data_phase_law_long_horizon_independent_closure_v18_54v_bundle_server_sendback.zip`.

## Outputs
`long_horizon_phase_trajectories.csv`, `endpoint_phase_law_comparison.csv`, `report.json`, `SCIENTIFIC_REPORT_SERVER.md`, and 6 original numerical PNG plots. Output manifest SHA-256; all scripts and necessary authenticated inputs included.
