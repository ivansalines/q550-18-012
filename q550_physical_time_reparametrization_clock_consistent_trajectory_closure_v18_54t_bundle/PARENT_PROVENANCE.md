# Authentic inputs
- v18.54i Fix1 authenticated parent: byte-identical ZIP inherited from v18.54s (all ancestor validations via parent_i.py).
- v18.54s sendback ZIP supplied by user, SHA-256 pinned in `inputs_config.json` and individual output hashes verified.
- Reused Python model modules `trajectory_j.py`, `parent_i.py`, and `clock_curvature_i.py` from v18.54s.
- Files in `inputs/` are included, rather than linked from the server filesystem.
