# Q550 v18.54s — Canonical Velocity Integrability & Authenticated Trajectory Discrepancy Audit

Purpose: scrutinize the v18.54r assumption that the model-provided `physical_velocity_jacobian` is an integrable state Jacobian for a canonical velocity observable. Test numerical path-dependence, Simpson refinement, curl symmetry, canonical velocity `Jq RHS / clock_rate`, and the mismatch between an independently forward-integrated 11D RHS and an authenticated interpolated trace. Two physical parameter cases and three maximum IVP steps.

**Never interpret agreement of two integrations of the same RHS as reproduction of an authenticated trajectory.** No re-fitting and no use of future trace samples as state correction in the IVPs. Dynamic tests run on user's server only.

`bash scripts/run_on_server.sh --preflight` then `bash scripts/run_on_server.sh --require-parent` with `PYTHON_BIN=python3.13` and `OPENBLAS_NUM_THREADS=1`.

Source provenance: complete functional parent from v18.54r (same ancestral authenticated i-fix1 archive), plus exact v18.54r sendback with independently verified result-output hashes. All comments and supporting scientific files in English. A source manifest and output hash manifest are included. No `__pycache__` files.
