# Q550 — v18.55b: Residual Directional Transport, Frame-Gauge Robustness & Path-Dependence Audit

Reuses authenticated v18.55a and v18.54z Fix1 source genealogy. The oriented 10D response is **the frozen-state derivative** `partial_external_phase g10`, not a material derivative. Produces oriented transport comparisons in the fixed laboratory bivector chart, stepwise q-minimal SO(5) reference, endpoint-anchored q-radial frame, and controlled SO(4) stabilizer gauge rotations. Compares samplings 65,129,257,513; 257 is the main sweep. No IVP, no phase fit.

Caution: A nonzero q-minimal residual is not gauge invariant and not a material memory certificate. End point relative operator discrepancy is not an angle. A prescribed SO(4) stabilizer changes the gauge but leaves q unchanged, exhibiting the unfixed frame freedom. The anchored gauge telescopes exactly, and is thus a diagnostic reference rather than a physical constitutive connection.

Commands: `PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --preflight`; then `PYTHON_BIN=python3.13 bash scripts/run_on_server.sh --require-parent`. This generates a full sendback next to bundle. Plots are generated from genuine source-trace nodes only on server.
