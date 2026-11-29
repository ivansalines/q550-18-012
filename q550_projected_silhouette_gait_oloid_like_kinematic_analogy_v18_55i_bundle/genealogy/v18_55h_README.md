# Q550 — v18.55h: Differential Transport, Relative Phase & Geometric Regeneration Audit

**Status:** executable geometry/phase diagnostic, **not** a viscosity, entropy, damping, constitutive, independent-field or physical-regeneration certificate.

## Scientific question

v18.55g measured scalar continuation-overlap event spacing and a conditional Hilbert-phase proxy. v18.55h returns to the **authenticated physical phase-source reconstruction** of v18.55c/d and compares two *model-selected* directions in the common 5D Cartesian configuration embedding:

- `u = q / ||q||`, where `q` is the source's configuration vector;
- `v = b / ||b||`, where `b` is the transverse response recovered from the rank-two oriented source `a = partial_phi(g10)`.

The two vectors belong to ONE model-dependent bivector source. They are **not separately evolving material fields**.

The new test (129, 257 and 513 nodes):

1. Decomposes ordered-frame derivatives `u'`, `v'` into within-plane spin and plane-normal components.
2. Checks that `||P'||_F/sqrt(2) = sqrt(||n_u||^2 + ||n_v||^2)` for `P=uuT+vvT`; the internal spin cancels from the plane projector derivative.
3. Separates transverse-response amplitude variation, in-plane reorientation and plane-normal reorientation in `d(b)/dxi` and verifies the differential identity.
4. Measures **conditional, descriptive** Hilbert relative-phase proxies between the transverse amplitude-rate signal and geometrical rates; scans smoothing/detrend settings with explicit rejection gates.
5. Compares geometric profiles against authenticated v18.55e overlap event locations, while reporting non-independence of the sources.
6. Tests common global SO(5) invariance and local SO(2) frame-redefinition sensitivity. The model determines the ordered frame; an arbitrary local frame change is only a stress test, not the physical model.

## Server execution

```bash
cd /root/elab1/hysteresis
B=q550_differential_transport_relative_phase_geometric_regeneration_v18_55h_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server_v18_55h.sh" --preflight 2>&1 | tee v18_55h_preflight.log
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server_v18_55h.sh" --require-parent 2>&1 | tee v18_55h_server.log
```

Requires Python 3.13 with NumPy, SciPy, Matplotlib and the legacy dependency stack (including pandas). No new trajectory integration or phase-source refit; the authentic model traces are reevaluated to construct ordered directions. This full physical-source evaluation is reserved for the server.

## Outputs

Six CSVs: `model_frame_geometry_nodes`, `geometric_identity_and_case_summary`, `differential_transport_grid_convergence`, `relative_phase_window_sensitivity`, `overlap_events_vs_model_frame`; report JSON and Markdown; **16 plots**, eight per case. The output packager produces `OUTPUT_MANIFEST.json` and a script-inclusive `_server_sendback.zip` next to the bundle root. All prose, source comments and figures in English.

## Fix1 — missing output directory and display silhouette

- The original v18.55h passed preflight but failed on the first `savefig` because the packaged archive contained no `results/` directory and the runtime did not create it. Both the runner and `run()` now ensure it exists before any plots are saved.
- The original 14 scientific diagnostic plots, numerical definitions, physical inputs and inherited ancestry remain unchanged. Two **additional** `*_projected_model_plane_silhouette.png` figures show a parametrically swept unit circle in the model-selected 5D plane at each xi, projected onto a common data-derived fixed 2D display basis. The figures are **NOT physical cones**, material volumes, trajectories in ordinary 3D space or evidence of regeneration.
- `projected_plane_silhouette_display_basis.csv` records the exact axes used to allow the display projection to be reconstructed. Both branches use the basis determined by the first branch to avoid arbitrary changes of display reference.
- This Fix1 also keeps all previous output manifest and sendback checks and source hashing; bytecode and results remain excluded from source manifest.
