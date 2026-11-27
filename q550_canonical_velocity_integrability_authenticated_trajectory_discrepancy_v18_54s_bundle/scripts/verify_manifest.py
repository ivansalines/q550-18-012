#!/usr/bin/env python3
from pathlib import Path
import sys,json,hashlib
root=Path(__file__).resolve().parents[1]
for fname in ('SOURCE_MANIFEST.json', 'OUTPUT_MANIFEST.json' if '--with-outputs' in sys.argv else None):
 if not fname:continue
 for rel,expected in json.loads((root/fname).read_text())['files'].items():
  p=root/rel
  if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:raise SystemExit('MANIFEST_FAIL '+rel)
 print('V1854S_'+('SOURCE' if fname.startswith('SOURCE') else 'OUTPUT')+'_MANIFEST_PASS',flush=True)
