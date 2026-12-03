#!/usr/bin/env python3
"""Package all k results and exact source scripts; omit only big inherited input archives."""
from pathlib import Path
import hashlib,json,zipfile
root=Path(__file__).resolve().parents[1];folder=root.name
out=root/'results'
files={}
for p in sorted(out.rglob('*')):
    if p.is_file() and '__pycache__' not in p.parts and p.suffix!='.pyc':
        files[str(p.relative_to(root))]=hashlib.sha256(p.read_bytes()).hexdigest()
(root/'OUTPUT_MANIFEST.json').write_text(json.dumps({'version':'v18.55k','hash_algorithm':'sha256','files':files},indent=2)+'\n')
archive=root.parent/(folder+'_server_sendback.zip')
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(root.rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(root)
        if rel.parts[0]=='inputs':continue
        if '__pycache__' in rel.parts or p.suffix=='.pyc':continue
        z.write(p,folder+'/'+str(rel))
    if z.testzip():raise RuntimeError('SENDBACK_ZIP_CRC_FAIL')
print('V1855K_SENDBACK_PACKAGED',archive.name,len(files),'OUTPUTS',archive.stat().st_size,'BYTES',flush=True)
