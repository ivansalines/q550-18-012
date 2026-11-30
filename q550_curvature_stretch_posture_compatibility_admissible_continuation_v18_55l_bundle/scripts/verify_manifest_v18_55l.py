#!/usr/bin/env python3
import hashlib,json,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
for name in ['SOURCE_MANIFEST.json']+(['OUTPUT_MANIFEST.json'] if '--with-outputs' in sys.argv else []):
    record=json.loads((root/name).read_text())
    if record.get('version')!='v18.55l':raise RuntimeError('VERSION_MISMATCH '+name)
    for rel,d in record['files'].items():
        p=Path(rel)
        if p.is_absolute() or '..' in p.parts or '__pycache__' in p.parts or p.suffix=='.pyc':raise RuntimeError('UNSAFE_MANIFEST_ENTRY '+rel)
        source=root/p
        if not source.is_file():raise RuntimeError('MISSING_MANIFEST_ENTRY '+rel)
        h=hashlib.sha256()
        with source.open('rb') as f:
            for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
        if h.hexdigest()!=d:raise RuntimeError('MANIFEST_FAIL '+rel)
    print('V1855L_'+name.replace('_MANIFEST.json','')+'_MANIFEST_PASS',len(record['files']),flush=True)
