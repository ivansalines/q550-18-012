#!/usr/bin/env python3
from pathlib import Path
import json,hashlib,sys
r=Path(__file__).resolve().parents[1]
for n in ['SOURCE_MANIFEST.json']+(['OUTPUT_MANIFEST.json'] if '--with-outputs' in sys.argv else []):
    d=json.loads((r/n).read_text())['files']
    for rel,v in d.items():
        f=r/rel
        if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=v: raise SystemExit('V1855F_MANIFEST_FAIL '+rel)
    print('V1855F_'+n.split('_')[0]+'_MANIFEST_PASS',len(d),flush=True)
