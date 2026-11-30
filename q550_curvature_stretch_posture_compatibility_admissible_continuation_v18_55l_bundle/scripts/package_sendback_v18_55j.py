#!/usr/bin/env python3
"""Retain executable source genealogy and outputs, exclude giant authenticated source inputs."""
import hashlib,json,zipfile
from pathlib import Path
r=Path(__file__).resolve().parents[1];out=r/'results'
needed=['results/report.json','results/SCIENTIFIC_REPORT_SERVER.md','results/projected_shape_and_conditioned_pitch_profiles.csv','results/observational_circularity_events.csv','results/view_and_grid_shape_summary.csv']
files={}
for p in sorted(out.rglob('*')):
    if not p.is_file():continue
    rel=p.relative_to(r)
    if '__pycache__' in rel.parts or p.suffix=='.pyc':raise RuntimeError('BYTECODE_FORBIDDEN')
    files[rel.as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
for name in needed:
    if name not in files:raise RuntimeError('MISSING_RESULT '+name)
if len(list(out.glob('*.png')))<15:raise RuntimeError('FIGURE_COUNT_TOO_LOW')
(r/'OUTPUT_MANIFEST.json').write_text(json.dumps({'version':'v18.55j','hash_algorithm':'sha256','files':files},indent=2)+'\n')
output=r.parent/(r.name+'_server_sendback.zip')
with zipfile.ZipFile(output,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(r.rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(r)
        if rel.parts[0]=='inputs' or '__pycache__' in rel.parts or p.suffix=='.pyc':continue
        z.write(p,arcname=r.name+'/'+rel.as_posix())
with zipfile.ZipFile(output) as z:
    if z.testzip():raise RuntimeError('SENDBACK_BAD_CRC')
    for rel,d in files.items():
        if hashlib.sha256(z.read(r.name+'/'+rel)).hexdigest()!=d:raise RuntimeError('SENDBACK_SHA_ERROR '+rel)
print('V1855J_OUTPUT_MANIFEST_PASS',len(files),flush=True)
print('V1855J_SENDBACK_WRITTEN',output,output.stat().st_size,flush=True)
