#!/usr/bin/env python3
"""Check static source and optional scientific-output hashes; never include bytecode."""
from pathlib import Path
import hashlib,json,sys
r=Path(__file__).resolve().parents[1]
for fn in ['SOURCE_MANIFEST.json']+(['OUTPUT_MANIFEST.json'] if '--with-outputs' in sys.argv else []):
    files=json.loads((r/fn).read_text())['files']
    for rel,digest in files.items():
        p=r/rel
        if Path(rel).is_absolute() or '..' in Path(rel).parts:raise SystemExit('V1855H_UNSAFE_PATH '+rel)
        if not p.is_file():raise SystemExit('V1855H_MISSING '+rel)
        h=hashlib.sha256()
        with p.open('rb') as f:
            for block in iter(lambda:f.read(1048576),b''):h.update(block)
        if h.hexdigest()!=digest:raise SystemExit('V1855H_MANIFEST_FAIL '+rel)
    print('V1855H_'+fn.split('_')[0]+'_MANIFEST_PASS',len(files),flush=True)
