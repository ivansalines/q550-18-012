# Q550 — v18.55i: Projected Silhouette Gait & Oloid-Like Kinematic Analogy Audit

**Classification:** `PROJECTED_SILHOUETTE_GAIT_OLOID_LIKE_KINEMATIC_ANALOGY_NUMERICAL_DIAGNOSTIC_ONLY`.

## Question

The authentic v18.55h Fix1 produced projected 2D silhouettes of moving model-selected two-planes in a *five-dimensional configuration space*. Some silhouettes visually resemble an oloid's staggered roll. This audit tests **which features of that visual gait survive change of display view and refinement**, and whether near-identical shadows represent close or distant *intrinsic 5D plane postures*. It **does not test physical oloid rolling**, contact, or reconstituted material shapes.

## Measurement definitions

Let U(xi) be the 5×2 orthonormal frame `[u,v]` recovered from the authenticated v18.55h phase source, and P=U Uᵀ. For a fixed 5×2 orthonormal display view E, the unit circle in U's 5D plane has 2D projected Gram matrix `G_E=Eᵀ P E`. The singular semiaxes of its ellipse are `sqrt(eigenvalues(G_E))`. Their ratio, anisotropy, and orientation are **display geometry**; the Gram matrix, not the selected basis `(u,v)`, is insensitive to a local in-plane SO(2) frame change. A global SO(5) rotation applied to both frame and display view leaves the result unchanged.

The inherited h PCA-based 2D view (73.6% of the two-axis reference frame energy) is compared with deterministic orthogonal tilts of 15°, 30°, and 90° in ambient 5D. Fixed physical Gaussian smoothing scales `.10`, `.18`, `.30` in xi and grids of 129, 257, 513 nodes support event sensitivity and convergence checks. Events are anisotropy maxima and minor-semi-axis minima, not material contact switches.

Intrinsic 5D comparisons use *two principal Grassmann angles* between U(xi) and U(xi+lag). Apparent shape return can occur even if those angles are appreciable; a synthetic control demonstrates the failure of projected-silhouette-only identity. Control lags include 0.4, 0.8, 1.6875, 3.375 xi.

The oloid itself is a 3D convex hull of two congruent circles in perpendicular planes, each circle containing the other's center. We include **only a static construction reference**, NOT a non-slip rolling trajectory, as the Q550 model has no corresponding rigid body, contact manifold or support plane. For the proper construction and rolling results, see:

- Dirnböck and Stachel, *The Development of the Oloid*, Journal for Geometry and Graphics 1 (1997), 105–118. https://www.geometrie.tuwien.ac.at/stachel/jgg0113.pdf
- Kuleshov, Hubbard, Peterson and Gede, *Motion of the Oloid on the Horizontal Plane*, Nonlinear Dynamics (2011). https://nd.ics.org.ru/nd1104006/

## Server commands

```bash
cd /root/elab1/hysteresis
B=q550_projected_silhouette_gait_oloid_like_kinematic_analogy_v18_55i_bundle
unzip -q "$B.zip"
set -o pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55i.sh" --preflight 2>&1 | tee v18_55i_preflight.log
PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server_v18_55i.sh" --require-parent 2>&1 | tee v18_55i_server.log
```

### Output

Seven CSV tables, per-case projective silhouette image overlays, 3D *display-axis* silhouette tubes (`xi` plus **two abstract display axes**, not ordinary 3D geometry), view-sensitivity profiles, event alignment, and projection-alias scatterplots, a static oloid construction diagram, JSON and Markdown scientific reports, output SHA-256 manifest and `_server_sendback.zip` with complete scripts and analysis outputs. Full authenticated parent inputs are **not copied** into the small sendback but remain in the source ZIP.

Scripts and figures are in English. The source bundle retains h Fix1 scripts and original source manifest snapshots, f/g/e parent sendbacks, and the 99 MB physical baseline. **No local heavy physical integration is required**; the server reconstructs model frames on three grids.
