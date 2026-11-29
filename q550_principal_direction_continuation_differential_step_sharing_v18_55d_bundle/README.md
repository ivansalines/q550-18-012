# Q550 — v18.55d: Principal-Direction Continuation & Differential Step-Sharing Audit

The v18.55c demonstrated non-equal two principal angles between nearby 2-planes. This audit follows **instantaneous SVD principal vectors** at shared sections, with signs and permutations chosen by maximum common-node overlap. It explicitly measures singular-value gaps and potential identity swaps. This is *not* an identification of two material directions.

It also measures normal (off-plane) motion of the two physical frame vectors `u=q/||q||` and `v=b/||b||`. These rates are intrinsic in the common authenticated Cartesian embedding, but **not** a unique or causal decomposition of the principal-angle motion. Four grid densities control convergence: 65,129,257,513. Both branches, original__shared and autonomous__autonomous, are included.

Parent: authenticated v18.55c full sendback and its original v18.55b, v18.55a, v18.54z Fix1, v18.54i Fix1 dependencies. Includes functional source code, Python 3.13 scripts, manifests, checks and five figures per case.

## Server

```bash
cd /root/elab1/hysteresis
B=q550_principal_direction_continuation_differential_step_sharing_v18_55d_bundle
unzip -q "$B.zip"
set -o pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --preflight 2>&1 | tee v18_55d_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --require-parent 2>&1 | tee v18_55d_server.log
```

The server creates `<bundle>_server_sendback.zip` with all outputs (not large embedded parents). No future trajectory fitting or trajectory IVP. Read `SCIENTIFIC_DECISION_RULES.md` before claiming physical channel identity.
