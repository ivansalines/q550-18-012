#!/usr/bin/env python3
"""Package independently generated reports, plots and complete script genealogy."""
from pathlib import Path
import hashlib,json,zipfile
r=Path(__file__).resolve().parents[1];out=r/'results'
files={}
for p in sorted(out.rglob('*')):
    if not p.is_file():continue
    rel=p.relative_to(r)
    if '__pycache__' in rel.parts or p.suffix=='.pyc':raise RuntimeError('BYTECODE_IN_OUTPUTS')
    files[rel.as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
needed=('results/report.json','results/SCIENTIFIC_REPORT_SERVER.md','results/projected_gait_geometry_nodes.csv',
        'results/intrinsic_5d_plane_return_and_lag.csv','results/STATIC_OLOID_CONSTRUCTION_REFERENCE_NOT_ROLLING.png')
for n in needed:
    if n not in files:raise RuntimeError('MISSING_SCIENTIFIC_RESULT '+n)
if len(files)<18:raise RuntimeError('TOO_FEW_SCIENTIFIC_RESULTS')
(r/'OUTPUT_MANIFEST.json').write_text(json.dumps({'version':'v18.55i','hash_algorithm':'sha256','files':files},indent=2)+'\n')
q=r.parent/(r.name+'_server_sendback.zip')
with zipfile.ZipFile(q,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(r.rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(r)
        if rel.parts[0]=='inputs' or '__pycache__' in rel.parts or p.suffix=='.pyc':continue
        z.write(p,arcname=r.name+'/'+rel.as_posix())
with zipfile.ZipFile(q) as z:
    if z.testzip():raise RuntimeError('SENDBACK_BAD_CRC')
    for rel,digest in files.items():
        if hashlib.sha256(z.read(r.name+'/'+rel)).hexdigest()!=digest:
            raise RuntimeError('SENDBACK_OUTPUT_SHA_MISMATCH '+rel)
print('V1855I_OUTPUT_MANIFEST_PASS',len(files),flush=True)
print('V1855I_SENDBACK_WRITTEN',q,q.stat().st_size,flush=True)
