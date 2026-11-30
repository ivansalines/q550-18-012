#!/usr/bin/env python3
"""Hash all deterministic primary results including plots, before sendback."""
import pathlib,hashlib,json
R=pathlib.Path(__file__).resolve().parents[1]
def h(p):
 sh=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):sh.update(b)
 return sh.hexdigest()
files={p.relative_to(R).as_posix():h(p) for p in sorted((R/'results').iterdir()) if p.is_file()}
assert any(x.endswith('report.json') for x in files)
assert len([x for x in files if x.endswith('.png')])>=15
(R/'OUTPUT_MANIFEST.json').write_text(json.dumps({'version':'v18.55m','hash_algorithm':'sha256','files':files},indent=2)+'\n')
print('V1855M_OUTPUT_MANIFEST_WRITTEN',len(files))
