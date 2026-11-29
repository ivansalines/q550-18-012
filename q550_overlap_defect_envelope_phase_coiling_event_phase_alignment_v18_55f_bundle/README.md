# Q550 v18.55f — Overlap-Defect Envelope, Phase-Coiling & Event-Phase Alignment Audit

This is a new analysis of the authenticated v18.55e Fix1 CSV results and its embedded authenticated ancestry. It does **not** independently regenerate the phase-space trajectory; the parent measurements are preserved verbatim with SHA-256 and provenance. The server runs a new diagnostic on the authenticated 129/257/513-node profiles and events.

The audit tests event intervals, phase progression from peaks, modulation envelopes, fixed-grid cross-resolution profile convergence, harmonic-fit explanatory power, and event alignment with small-channel minima. A single harmonic plus a trend is an **empirical descriptor**, not an independently derived phase law. No physical period or memory certificate is implied. Most importantly, only four peaks survive all three resolutions: a five-peak claim on all three grids is prohibited.

To run, set `PYTHON_BIN=python3.13` and invoke `bash scripts/run_on_server.sh --preflight`, followed by `--require-parent`. Python needs NumPy, Pandas, SciPy, Matplotlib. Send back the generated sibling `_server_sendback.zip`. Figures and all comments in English.
