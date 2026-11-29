# Authenticated parent genealogy

- Frozen source: parent v18.54i Fix1 archive with full historical ancestor chain (SHA and contents checked by `parent_i.py`).
- Reconciled source convention: v18.54z Fix1 sendback, checked by `transport_a.check_z`.
- Oriented derivative v18.55a sendback, checked by inherited `check_a`.
- Frame-gauge v18.55b sendback, newly checked by v18.55c.

All four parent archives are embedded unchanged in `inputs/`; source-level and output-level SHA-256 checked in preflight. The exact numerical identity of predecessors is mandatory. This new audit does not modify or regenerate ancestor results.


## v18.55d supplement
Authentic v18.55c sendback SHA-256: `c13e195b17e61cc53c272bc96044e92449b539d2aafba4d936853fead15d2556`. This bundle retains full v18.55c functional code as `scripts/audit_c.py` and records the c server outputs as a parent; ancestral archives remain byte-exact.

## v18.55e extension
Authentic v18.55d sendback included at inputs/v18_55d_authenticated_server_sendback.zip SHA256 179821d65f890d36f268564b7dae0a934c29bc2e77cfe9f835a0a06b1b9e32df; v18.55d generator preserved as scripts/run_audit_d.py.
