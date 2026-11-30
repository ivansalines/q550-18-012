# Q550 — v18.55m
## Observer-Branch Unwrapping & Visual-Capture Posture Continuation Audit

**Scope.** Analyze the three visually selected movements in the circularity-optimizing observer angle (near xi 16.2, 20.14, and 22), separating discontinuous changes in the *argmax observer* from the periodic seam of the unoriented observer family, and comparing them with the continuous model-derived 5D transport indicators.

**Source lineage.** `inputs/v18_55l_authenticated_source_bundle.zip` contains the executable historical parent lineage and all inherited authenticated input archives (including i/h Fix1). `inputs/v18_55l_authenticated_server_sendback.zip` is the independently supplied server result set of parent l. This audit cryptographically verifies the full source SHA and its internal `SOURCE_MANIFEST.json`, the server ZIP SHA and its internal `OUTPUT_MANIFEST.json`, and the nested v18.55i data ZIP and output manifest. `PARENT_PROVENANCE.md` records SHA-256. Earlier server data are not silently replaced with locally recomputed proxies.

**Crucial distinction.** The observer angle is the maximum of a **projection-dependent objective** (minor/major axis ratio). A discontinuous change of its global optimizer is not a discontinuity of the physical model plane. The angle is 180°-periodic: 0° and 180° represent the same *unoriented viewing plane*. The unwrapping is a shortest-step **representation correction**, not a proof that a chosen global optimizer has an everywhere continuous physical branch. When global maxima swap, angular derivatives across that exchange are masked.

**Method.** Reconstruct the projected 2×2 matrices `G(theta)` from the authenticated original v18.55i four-view Gram data: `G(theta)=cos²(theta)G0 + sin²(theta)G90 + sin(theta)cos(theta)M`, where `M` is reconstructed using the 15° view. Verify the independent 30° prediction and reproduce the parent's global circularity. Recompute the periodic circularity function over 0–180°, optimize every periodic local maximum, and record the highest and second-highest peaks. Separate branch exchanges (large shortest-angle changes with competing maxima) from 0/180° seams (large raw jumps but small director changes). Interrogate the events using the original and autonomous source branches on grids 129/257/513; compare with inherited model-derived plane speed, internal frame spin and amplitude rate.

**Key limitations.** The resolutions reuse nodes from the same trajectory; this is not independent solver convergence. The optimizer can swap even for a smooth 5D plane. The observer-family angles cannot identify a material stress law, elastic repulsion, a geometrical energy minimum, or a physical sphere/oloid. The test only uses the inherited observer family; it is not an optimization over every conceivable observation frame.

## Outputs

The `results/` folder is created before plotting and contains:
- `observer_branch_unwrapped_profile.csv`: all 1,798 nodes, both cases, all grids, primary/runner-up angles, margins, tilt rates with branch jumps masked, model-derived posture rates.
- `observer_branch_switch_and_seam_events.csv`: sampled interval brackets for branch changes and coordinate seams.
- `visual_capture_event_classification.csv`: A/B/C classification across grids and cases.
- `observer_seam_and_competing_maxima_ambiguity.csv`: optimizer competition and objective curvature.
- Nine named PNG figures per case, one paired-case PNG, `report.json`, `SCIENTIFIC_REPORT_SERVER.md`, `OUTPUT_MANIFEST.json`.

All figure/code comments and scientific documentation are in English.

## Reproducible execution — Python 3.13, on /root/elab1/hysteresis

```bash
cd /root/elab1/hysteresis
B=q550_observer_branch_unwrapping_visual_capture_posture_continuation_v18_55m_bundle
unzip -q "$B.zip"
set -o pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55m.sh" --preflight 2>&1 | tee v18_55m_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55m.sh" --require-parent 2>&1 | tee v18_55m_server.log
```

Generated `q550_observer_branch_unwrapping_visual_capture_posture_continuation_v18_55m_bundle_server_sendback.zip` is in the workspace next to the bundle folder; it is compact because the original archive chain stays in the user-side source bundle. A `SOURCE_MANIFEST.json` SHA failure is fatal. Results use SHA-256 in `OUTPUT_MANIFEST.json`, created after the audit, and are checked before a successful server exit.

Dependencies: Python >=3.10; NumPy, pandas, SciPy, Matplotlib (`requirements.txt`). No network access required; no re-integration of physical trajectories.
