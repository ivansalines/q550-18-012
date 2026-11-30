# Q550 — v18.55j: Apparent Spherical Envelope, Pitching Gait & Internal Anisotropy Audit

**Classification:** `PROJECTED_CIRCULARITY_PITCHING_AND_ANISOTROPY_NUMERICAL_DIAGNOSTIC_ONLY`.

## Research question

The authentic v18.55i silhouette of a 2-plane transported in a 5-dimensional model configuration space suggested an apparent oscillation between sphere-like and oloid-like visual postures. This v18.55j diagnoses **shape circularity, projected axis pitching, anisotropy, viewpoint sensitivity, and grid convergence** in that same model-derived trajectory. We do not assume physical sphere/oloid alternation.

An additional question emerged: *does the physical configuration move relative to a fixed geometric minimum, or do the admissible constraints move the minimum?* The present Gram observations **cannot answer this**. Identifying an admissible geometric minimizer requires an explicit functional, constraints and a minimizer continuation construction; a nearly circular shadow is not such a minimizer. This audit records the obstruction rather than inventing it.

## Measurement

- At each xi and view E (an orthonormal 5×2 display frame), `G=Eᵀ P E`, with P the rank-2 projector onto the reconstructed model-selected plane.
- Its eigenvalue square roots give the projected unit-circle ellipse semiaxes `a>=b>=0`. The ratio `b/a` is **2D circularity**. It is not physical 3D sphericity, surface tension, nor a material radius.
- Director `theta=.5*atan2(2g12, g11-g22)` is defined **modulo pi** and only differentiated across segments with relative eigenvalue gap above threshold. Near-circles carry nearly undefined projected orientation, so apparent pitch jumps there must be masked.
- In-plane SO(2) changes to the source frame do not change P/G. Rotating only the 2D display axes preserves circularity but shifts angle. Tilting the viewing 2-plane through ambient 5D can drastically change circularity.
- Each view is the same system under a different observational projection, **not a separate replication**.
- The output compares nested 129/257/513-node sampling and **interpolation loss between common nodes** (not independent re-integration convergence), smoothed circularity extrema and view robustness, with direct comparison to v18.55i's intrinsic 5D return-angle table.

## Run on server

```bash
cd /root/elab1/hysteresis
B=q550_apparent_spherical_envelope_pitching_gait_internal_anisotropy_v18_55j_bundle
unzip -q "$B.zip"
set -o pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55j.sh" --preflight 2>&1 | tee v18_55j_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55j.sh" --require-parent 2>&1 | tee v18_55j_server.log
```

The source genealogy and authenticated parent input archives are included. The server creates result tables, 15+ figures, report, output SHA256 manifest and a compact sendback with complete generator scripts. No physical heavy integration is re-run in j: parent i did that already. 
