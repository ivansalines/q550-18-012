# Q550 v18.55g — Local Phase Drift & Amplitude–Spacing Coupling Audit

An original, **descriptive** audit built on authenticated v18.55e Fix1 profiles/events and v18.55f report, embedded with full previous executable ancestry. Does **not** claim a physical viscosity, cross-field dissipation, constitutive coupling, dynamical phase, or material memory.

## Questions
1. Are adjacent event spacings consistent with a fixed stride, or is the drift resolution-robust?
2. Does the amplitude of a peak associate with the *next* or *previous* spacing? Distinguish these two directions; there are only four intervals at N=513 and just three common across all grids.
3. Are the associations preserved between `original__shared` and `autonomous__autonomous`?
4. Do continuous proxy phases based on fixed-xi smoothed overlap profiles exhibit window/edge sensitivity?
5. Does a locally measured overlap rate covary with the small principal-channel rate, and is this simply shared dependence on xi?

## Run
```bash
cd /root/elab1/hysteresis
B=q550_local_phase_drift_amplitude_spacing_coupling_v18_55g_bundle
unzip -q "$B.zip"
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server_v18_55g.sh" --preflight
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server_v18_55g.sh" --require-parent 2>&1 | tee v18_55g_server.log
```
Requires Python 3.13, NumPy, Pandas, SciPy, Matplotlib. Creates `_server_sendback.zip` next to root. All prose, comments and figures in English.
