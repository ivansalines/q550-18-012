# Q550 v18.55a — Oriented Phase-Source Transport & Moving-Frame Directional Audit

**Goal.** Track orientation, amplitude and reference-frame dependence of the authenticated phase derivative `d g10 / d phase` along the Q550 orbit, without re-integrating any orbit or refitting the phase.

Parent v18.54z Fix1 is checked by ZIP SHA256, CRC and authenticated output manifest; v18.54i Fix1 and its ancestry are separately authenticated.

The canonical 10D bivector components are measured in the fixed physical 5D Cartesian chart. An independent comparison transports each vector through the exterior-square action of the smallest SO(5) rotation mapping normalized q at consecutive authenticated states. This is a **chosen q-based comparison gauge**, not a unique material connection or a memory certificate.

Output: two CSV profiles, per-case summaries, JSON scientific report, markdown scientific report, and eight original PNG plots. Near-zero sensitivity directions are explicitly excluded.

## Server

```bash
cd /root/elab1/hysteresis
B=q550_oriented_phase_source_transport_moving_frame_directional_memory_v18_55a_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --preflight 2>&1 | tee v18_55a_preflight.log
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --require-parent 2>&1 | tee v18_55a_server.log
```
