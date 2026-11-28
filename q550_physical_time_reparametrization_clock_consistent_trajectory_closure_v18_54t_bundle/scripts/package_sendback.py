#!/usr/bin/env python3
from pathlib import Path
import zipfile,json,hashlib
root=Path(__file__).resolve().parents[1]
files={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((root/'results').glob('*')) if p.is_file()}
(root/'OUTPUT_MANIFEST.json').write_text(json.dumps({'version':'v18.54t','files':files},indent=2)+'\n')
target=root.parent/(root.name+'_server_sendback.zip')
with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in [*root.glob('*.md'),*root.glob('*MANIFEST.json'),*root.glob('inputs_config.json'),*(root/'scripts').glob('*.py'),*(root/'scripts').glob('*.sh'),*(root/'results').glob('*')]:
  if p.is_file():z.write(p,arcname=str(Path(root.name)/p.relative_to(root)))
print('V1854T_SENDBACK',target,flush=True)
