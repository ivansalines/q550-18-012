# Parent provenance

- Authenticated v18.54i-fix1 nested upstream sendback is carried unchanged, authenticated by the inherited `parent_i.py` code.
- v18.54r original executable modules (`parent_i.py`, `trajectory_j.py`, `clock_curvature_i.py`, `geometry_i_verified.py`, `parent_m.py`, etc.) are retained functionally unchanged, except for the new run driver and package script.
- The exact v18.54r sendback is separately included in `inputs/` and checked against its output SHA-256 manifest before execution.
- No external server path assumptions except the root folder in the ZIP and standard `run_on_server.sh` entrypoint.
