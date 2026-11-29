#!/usr/bin/env python3
"""Read authenticated v18.54i Fix1 and its entire authenticated h-r1 chain."""
from pathlib import Path
from contextlib import ExitStack
import tempfile,zipfile,hashlib,json,importlib.util,sys,shutil
ROOT=Path(__file__).resolve().parents[1]
CFG=json.loads((ROOT/'inputs_config.json').read_text())

def sha(fp):
 h=hashlib.sha256()
 for b in iter(lambda:fp.read(2**20),b''):h.update(b)
 return h.hexdigest()

def load_parent(stack,light=False):
 p=ROOT/'inputs'/CFG['parent_i_filename']
 with p.open('rb') as f:
  if sha(f)!=CFG['parent_i_sha256']:raise RuntimeError('PARENT_I_HASH_MISMATCH')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('PARENT_I_CRC_FAIL')
  roots={x.split('/')[0] for x in z.namelist() if '/' in x}
  if len(roots)!=1:raise RuntimeError('PARENT_I_BAD_ROOTS')
  prefix=roots.pop()+'/'
  totals={}
  for mf in ('SOURCE_MANIFEST.json','OUTPUT_MANIFEST.json'):
   files=json.loads(z.read(prefix+mf))['files'];totals[mf]=len(files)
   for rel,expected in files.items():
    if Path(rel).is_absolute() or '..' in Path(rel).parts:raise RuntimeError('PARENT_I_UNSAFE_ENTRY')
    with z.open(prefix+rel) as f:
     if sha(f)!=expected:raise RuntimeError('PARENT_I_MANIFEST_SHA_FAILED '+rel)
  if totals!={'SOURCE_MANIFEST.json':19,'OUTPUT_MANIFEST.json':11}:raise RuntimeError('PARENT_I_MANIFEST_COUNTS '+str(totals))
  ireport=json.loads(z.read(prefix+'results/report.json'))
  if ireport.get('n_physical_nodes')!=108 or ireport.get('n_localized_curvature_rows')!=324:raise RuntimeError('PARENT_I_REPORT_COUNT')
  print('AUTHENTIC_PARENT_I_FIX1_PASS',totals,flush=True)
  if light:return {'parent_i':totals,'i_report':ireport}
  temp=Path(stack.enter_context(tempfile.TemporaryDirectory(prefix='q550_v1854j_parent_i_')))/prefix.rstrip('/')
  need=['inputs_config.json','scripts/parent_r1.py','scripts/clock_families.py','scripts/geometry_i.py','inputs/v18_54h_r1_authenticated_server_sendback.zip']
  for rel in need:
   dst=temp/rel;dst.parent.mkdir(parents=True,exist_ok=True)
   with z.open(prefix+rel) as fi,dst.open('wb') as fo:shutil.copyfileobj(fi,fo,2**20)
 spec=importlib.util.spec_from_file_location('q550_1854j_unique_authenticated_parent_r1',temp/'scripts/parent_r1.py')
 mod=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mod;spec.loader.exec_module(mod)
 d=mod.authenticated_parent(stack)
 d['i_report']=ireport
 d['ancestor']={'parent_i_fix1':totals,**d['ancestor']}
 return d
