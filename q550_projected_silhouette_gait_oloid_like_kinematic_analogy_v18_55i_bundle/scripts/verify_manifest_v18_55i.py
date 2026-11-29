#!/usr/bin/env python3
"""Verify fixed source and optional generated output SHA-256 manifests; no .pyc files."""
from pathlib import Path
import hashlib,json,sys
r=Path(__file__).resolve().parents[1]
for name in ['SOURCE_MANIFEST.json']+(['OUTPUT_MANIFEST.json'] if '--with-outputs' in sys.argv else []):
    m=json.loads((r/name).read_text())['files']
    for rel,expected in m.items():
        pp=Path(rel)
        if pp.is_absolute() or '..' in pp.parts or '__pycache__' in pp.parts or pp.suffix=='.pyc':
            raise SystemExit('V1855I_UNSAFE_MANIFEST_PATH '+rel)
        p=r/pp
        if not p.is_file():raise SystemExit('V1855I_MISSING '+rel)
        sha=hashlib.sha256()
        with p.open('rb') as f:
            for chunk in iter(lambda:f.read(2**20),b''):sha.update(chunk)
        if sha.hexdigest()!=expected:raise SystemExit('V1855I_MANIFEST_FAIL '+rel)
    print('V1855I_'+name.split('_')[0]+'_MANIFEST_PASS',len(m),flush=True)
