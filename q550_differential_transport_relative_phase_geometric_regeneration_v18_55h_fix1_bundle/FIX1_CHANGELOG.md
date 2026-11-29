# Q550 v18.55h Fix1 — output directory + projected-plane silhouette

Original server traceback: `FileNotFoundError` on `results/original__shared_ordered_frame_differential_rates.png` after all original__shared 129/257/513 frames were reconstructed. Cause: no mkdir for `results/`.

## Changes
1. Create `results/` in the full-audit runner and in `run()`.
2. Add two **display-only** projected-plane silhouettes built from the actual authenticated model frame vectors; a common 5D->2D SVD basis is recorded numerically in a new CSV. Do not interpret the display envelope as a physical cone.
3. Update README, SHA-256 source manifest and versioned root folder. No changes to core geometry, phase criteria, ancestry, physical sources, or existing scientific outputs.

For users who only need the original scientific plots from the old ZIP, the hotfix is simply `mkdir -p "$B/results"` and rerun `--require-parent`.
