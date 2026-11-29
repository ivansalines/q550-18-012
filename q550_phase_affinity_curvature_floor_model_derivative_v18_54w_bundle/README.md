# Q550 v18.54w — Phase Affinity, Curvature Floor & Model-Derivative Audit

Purpose: distinguish an actually affine reconstructed phase from a small physical curvature or numerical derivative noise. This audit does not presume a model-derived phase evolution law.

Tests: parent v authenticity (manifest and 96 completed IVPs); full parent i/h-r1 genealogy; phase-slope and curvature central/backward stencils across 9 step sizes, 5 anchors and two branches; affine residual over 8 xi; slope and second derivative of a shape-preserving PCHIP control; source introspection; RHS sensitivity to phase, analytic provenance notes; 5 original scientific plots; CSV, JSON and reports. All plots and documentation in English. No assumption that spline-based recovered phase is an independent physical variable.

Run:
```bash
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --preflight
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --require-parent
```
