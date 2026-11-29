# Q550 — v18.54x Phase-Source Genealogy & Pre-Interpolation Affinity Audit

This audit reconstructs phase nodes directly from the authenticated 10D source and 11D trajectory by independently repeating the 2x2 Gram inversion before interpolation. Compares original CubicSpline and PCHIP, affine residual of raw nodes over 8 xi, raw nodal decimation, and sensitivity to inferred omega. No constitutive phase law is claimed.

Run Python 3.13:
```bash
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --preflight
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --require-parent
```

The parent v18.54i Fix1 (~99 MB) and v18.54v sendback are embedded and SHA-authenticated; no server-side fallback. Outputs include four genuine PNG plots, CSVs, report.json, methodological report, signed output manifest and ZIP sendback. All scientific script comments and report text are in English.
