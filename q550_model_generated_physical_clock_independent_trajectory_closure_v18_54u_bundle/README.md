# Q550 v18.54u — Model-Generated Physical Clock & Independent Trajectory Closure Audit

This is an **adversarial autonomy test**, not a certificate of independent physical-time generation.

The v18.54t trace-clock oracle reconciled derivatives but used future trajectory data. Here the forward model integrates the **unnormalized material RHS**, deriving its clock rate from the evolving state. Four clock policies are compared using the same inherited phase: normalized unit clock, unnormalized model clock, frozen initial model rate, and future-trace oracle (positive control).

Crucially, the phase reconstruction inherited from the parent is itself a possible **future-data oracle**. Two additional stress tests use an initial-tangent phase extrapolation and a frozen initial phase; these are NOT guaranteed to satisfy the true phase equation. Therefore good clock closure in the inherited phase class does not by itself establish a fully autonomous reduced model.

Each of two cases is integrated across 3 horizons and 3 max steps for six combinations = **108 IVPs**. No fit, no user server input discovery, no trajectory corrections. Initial state comes from authenticated trace. Future trace is used only for validation, except for the explicitly tagged oracle controls and inherited-phase condition.

All scripts and comments are in English. Parent archives are embedded, hash checked, and the generated sendback includes CSV, PNG, report, manifest and executable scripts.

## Server

```bash
cd /root/elab1/hysteresis
B=q550_model_generated_physical_clock_independent_trajectory_closure_v18_54u_bundle
unzip -q "$B.zip"
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --preflight 2>&1 | tee v18_54u_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --require-parent 2>&1 | tee v18_54u_server.log
```

Outputs: `results/model_clock_local_rate_comparison.csv`, `results/independent_clock_trajectory_reconstruction.csv`, four figures, report JSON and Markdown. Sendback ZIP lives in parent server workspace.
