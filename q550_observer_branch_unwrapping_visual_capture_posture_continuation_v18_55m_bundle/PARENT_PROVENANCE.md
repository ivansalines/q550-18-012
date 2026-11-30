# Parent provenance — Q550 v18.55m

The model data are **not integrated** in this audit. Source:

- `inputs/v18_55l_authenticated_source_bundle.zip`: original full source bundle for v18.55l, including the historical nested v18.55i authenticated server sendback, v18.55h Fix1 and preceding genealogy. The historical output inside this source ZIP is a different local-run artifact and is NOT substituted for the independent server l sendback.
- `inputs/v18_55l_authenticated_server_sendback.zip`: independent user-provided v18.55l server sendback, used for primary rates and original/autonomous geometry.

Before running, checks enforce the SHA-256 of both parent ZIPs, the internal source manifest of the full parent, the server output manifest, the original v18.55i nested archive hash and its output manifest. The v18.55i 2×2 Gram matrices are used to reconstruct the optimizer objective independently of the v18.55l CSV angle. SHA values and child code are in `inputs_config.json` and `SOURCE_MANIFEST.json`.

Historical scripts are retained inside the full v18.55l parent source archive; the complete new v18.55m scripts are at `scripts/` in this ZIP.
