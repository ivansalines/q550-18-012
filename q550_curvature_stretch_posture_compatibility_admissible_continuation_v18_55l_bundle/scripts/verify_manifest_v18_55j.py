#!/usr/bin/env python3
from pathlib import Path
import hashlib,json,sys
root=Path(__file__).resolve().parents[1]
for mname in ['SOURCE_MANIFEST.json']+(['OUTPUT_MANIFEST.json'] if '--with-outputs' in sys.argv else []):
    files=json.loads((root/mname).read_text())['files']
    for rel,d in files.items():
        p=Path(rel)
        if p.is_absolute() or '..' in p.parts or '__pycache__' in p.parts or p.suffix=='.pyc':raise RuntimeError('UNSAFE_MANIFEST_ENTRY '+rel)
        f=root/p
        if not f.is_file():raise RuntimeError('MISSING_MANIFEST_ENTRY '+rel)
        sha=hashlib.sha256()
        with f.open('rb') as h:
            for ch in iter(lambda:h.read(1<<20),b''):sha.update(ch)
        if sha.hexdigest()!=d:raise RuntimeError('MANIFEST_FAIL '+rel)
    print('V1855J_'+mname.replace('_MANIFEST.json','')+'_MANIFEST_PASS',len(files),flush=True)
