from pathlib import Path
import hashlib,json,zipfile
from parent_i import ROOT,CFG

def check_a():
 p=ROOT/'inputs'/CFG['parent_a_filename']
 with p.open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
 if digest!=CFG['parent_a_sha256']:raise RuntimeError('PARENT_A_SHA_MISMATCH')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('PARENT_A_ZIP_CRC_FAIL')
  mf=next(n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json'));prefix=mf.rsplit('/',1)[0]+'/'
  data=json.loads(z.read(mf))['files']
  for k,v in data.items():
   if hashlib.sha256(z.read(prefix+k)).hexdigest()!=v:raise RuntimeError('PARENT_A_OUTPUT_SHA_MISMATCH '+k)
  if json.loads(z.read(prefix+'results/report.json')).get('version')!='v18.55a':raise RuntimeError('PARENT_A_VERSION_FAIL')
 print('AUTHENTIC_V1855A_PARENT_PASS',len(data),'outputs',flush=True)
