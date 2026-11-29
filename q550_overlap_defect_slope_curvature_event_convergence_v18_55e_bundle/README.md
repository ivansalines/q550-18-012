# Q550 v18.55e — Overlap-Defect Slope, Curvature & Event Convergence Audit

This audit starts from authenticated v18.55d and reconstructs principal-direction overlap and the small principal channel at N=129,257,513 using the unchanged v18.55d analysis. It computes 1-overlap, local derivatives and curvature after Gaussian smoothing at fixed physical widths in xi. It reports the nearest association of overlap defect peaks to small-channel minima, as well as cross-grid event matching. **No fit to future events and no physics certificate are implied.**

* `scripts/run_audit_d.py`: preserved functional v18.55d generator.
* `scripts/run_audit.py`: new v18.55e analysis, derivative, peak and convergence figures.
* `inputs/v18_55d_authenticated_server_sendback.zip`: original authenticated sendback included.
* Other `inputs/`: unchanged authenticated Q550 ancestry.

### Server

```bash
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --preflight
PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --require-parent
```

### Outputs

`results/overlap_profiles.csv`, `overlap_events.csv`, `sampling_summary.csv`, `report.json`, `SCIENTIFIC_REPORT_SERVER.md` and 12 original PNGs (6 per case). `OUTPUT_MANIFEST.json` is generated after the audit and checked during sendback packaging.

### Methodological warning

The overlap signal approaches unity as sampling gets finer, so its raw defect is *not* a discretization-independent physical amplitude. The h² normalization is a diagnostic assumption to test, not an a priori established scaling law. Only features stable under refinement **and** reasonable smoothing variations warrant follow-up. Endpoint artifacts are not interpreted as events.
