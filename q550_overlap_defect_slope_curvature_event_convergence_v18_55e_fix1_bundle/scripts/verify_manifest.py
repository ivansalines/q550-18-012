#!/usr/bin/env python3
from pathlib import Path
import sys,json,hashlib
r=Path(__file__).resolve().parents[1]
for name in ('SOURCE_MANIFEST.json','OUTPUT_MANIFEST.json' if '--with-outputs' in sys.argv else None):
 if name is None:continue
 for rel,expected in json.loads((r/name).read_text())['files'].items():
  p=r/rel
  if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:raise SystemExit('MANIFEST_FAIL '+rel)
 print('V1855E_'+('SOURCE' if name.startswith('SOURCE') else 'OUTPUT')+'_MANIFEST_PASS',flush=True)
