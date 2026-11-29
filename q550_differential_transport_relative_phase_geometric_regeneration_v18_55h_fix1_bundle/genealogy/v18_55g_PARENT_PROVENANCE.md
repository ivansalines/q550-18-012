# Authenticated ancestry

The complete v18.55f source bundle (including its embedded antecedents v18.54i Fix1, v18.54z Fix1, v18.55a–e Fix1) is preserved as byte-identical source files under `inputs/` and original legacy `scripts/`; the authenticated v18.55f server sendback is included under `inputs/v18_55f_authenticated_server_sendback.zip`. The v18.55g runtime verifies the v18.55f `OUTPUT_MANIFEST.json` against the v18.55f sendback, and independently verifies the embedded v18.55e Fix1 output manifest. All files except generated outputs are covered by new SHA-256 source manifest.
