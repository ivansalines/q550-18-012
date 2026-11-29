#!/usr/bin/env python3
from pathlib import Path
import json,hashlib,zipfile
r=Path(__file__).resolve().parents[1]
files={str(p.relative_to(r)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((r/'results').glob('*')) if p.is_file()}
(r/'OUTPUT_MANIFEST.json').write_text(json.dumps({'version':'v18.55g','files':files},indent=2)+'\n'.replace('\\n','\n'))
out=r.parent/(r.name+'_server_sendback.zip')
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in [*r.glob('*.md'),*r.glob('*MANIFEST.json'),r/'inputs_config.json',*(r/'scripts').glob('*.py'),*(r/'scripts').glob('*.sh'),*(r/'results').glob('*')]:
        if p.is_file():z.write(p,arcname=str(Path(r.name)/p.relative_to(r)))
print('V1855G_SENDBACK',out,flush=True)
