#!/usr/bin/env python3
"""Verify this bundle's SHA-256 source and optional output manifests."""
import argparse,hashlib,json,pathlib
ROOT=pathlib.Path(__file__).resolve().parents[1]
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for x in iter(lambda:f.read(1<<20),b''):h.update(x)
 return h.hexdigest()
def verify(name):
 m=json.loads((ROOT/name).read_text())
 for rel,want in m['files'].items():
  p=pathlib.Path(rel)
  if p.is_absolute() or '..' in p.parts:raise RuntimeError('UNSAFE_MANIFEST_PATH '+rel)
  full=ROOT/p
  if not full.is_file() or sha(full)!=want:raise RuntimeError('MANIFEST_HASH_FAIL '+rel)
 print(name,'PASS',len(m['files']))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--with-outputs',action='store_true');a=p.parse_args()
 verify('SOURCE_MANIFEST.json')
 if a.with_outputs:verify('OUTPUT_MANIFEST.json')
