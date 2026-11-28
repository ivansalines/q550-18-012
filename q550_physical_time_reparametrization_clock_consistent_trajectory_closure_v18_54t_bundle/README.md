# Q550 v18.54t — Physical-Time Reparametrization & Clock-Consistent Trajectory Closure Audit

Purpose: test whether a **single scalar time conversion** accounts simultaneously for the discrepancy in physical coordinates, velocities, and the clock seen in v18.54s. Do not interpret a trace-derived clock history as an independent physical clock law.

## Audit comparisons
- `alpha_clock = (d z_auth_clock / d xi) / (rhs_11_clock / rhs_11_clock)` from the authenticated spline.
- `alpha_physical`: least-squares scalar fitting the ten non-clock components of the authenticated state derivative to the normalized authentic RHS (diagnostic, not used for clock-driven integration).
- `alpha_full`: scalar fit over 11D (diagnostic only).
- Compare unscaled vector defect, clock-scaled defect and optimally scaled defect; retain orthogonal residuals.
- Integrate the authentic 11D vector field with no future trace-state corrections, first in its default parameter and then with **externally prescribed trace-derived clock rate** (requires future clock samples and therefore is not an independent predictive reconstruction).
- Compare against the authenticated trace and inspect step-size refinement on three horizons.
- Produce four scientific PNG plots and CSV/JSON outputs.

No free clock-fitting parameters, no trained functions, no material memory or autonomous clock law claimed.

Run from `/root/elab1/hysteresis` after unzip:

```bash
B=q550_physical_time_reparametrization_clock_consistent_trajectory_closure_v18_54t_bundle
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --preflight | tee v18_54t_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --require-parent 2>&1 | tee v18_54t_server.log
```

The full parent i Fix1 (including ancestor genealogy) is included. CSVs, figures, report and output hash manifest are emitted in results and in the sendback ZIP. Parent s is independently CRC/hash checked during preflight.
