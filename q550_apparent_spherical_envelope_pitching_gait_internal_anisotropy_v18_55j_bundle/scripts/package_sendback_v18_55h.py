#!/usr/bin/env python3
"""Generate scientific result manifest and compact script-inclusive server sendback."""
from pathlib import Path
import json,hashlib,zipfile
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
files={}
for p in sorted(OUT.rglob('*')):
    if p.is_file():
        if '__pycache__' in p.parts or p.suffix=='.pyc':raise RuntimeError('BYTECODE_IN_RESULTS')
        files[p.relative_to(ROOT).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
if 'results/report.json' not in files or len(files)<12:raise RuntimeError('SCIENTIFIC_OUTPUT_MISSING')
(ROOT/'OUTPUT_MANIFEST.json').write_text(json.dumps({'version':'v18.55h','hash_algorithm':'sha256','files':files},indent=2)+'\n')
sendback=ROOT.parent/(ROOT.name+'_server_sendback.zip')
with zipfile.ZipFile(sendback,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(ROOT.rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(ROOT)
        if rel.parts[0]=='inputs' or '__pycache__' in rel.parts or p.suffix=='.pyc':continue
        z.write(p,arcname=ROOT.name+'/'+rel.as_posix())
with zipfile.ZipFile(sendback) as z:
    if z.testzip():raise RuntimeError('SENDBACK_CRC_FAIL')
    for rel,digest in files.items():
        if hashlib.sha256(z.read(ROOT.name+'/'+rel)).hexdigest()!=digest:raise RuntimeError('SENDBACK_RESULT_HASH_FAIL '+rel)
print('V1855H_OUTPUT_MANIFEST_PASS',len(files),flush=True)
print('V1855H_SENDBACK_WRITTEN',sendback,sendback.stat().st_size,flush=True)
