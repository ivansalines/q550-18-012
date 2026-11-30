#!/usr/bin/env python3
"""Package output and source scripts, but avoid reuploading the huge parent archive."""
import json,zipfile,pathlib
ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT.parent/(ROOT.name+'_server_sendback.zip')
paths=[ROOT/'SOURCE_MANIFEST.json',ROOT/'OUTPUT_MANIFEST.json',ROOT/'inputs_config.json',ROOT/'README.md',ROOT/'SCIENTIFIC_DECISION_RULES.md',ROOT/'PARENT_PROVENANCE.md']
paths.extend(sorted((ROOT/'scripts').glob('*.py')))
paths.extend(sorted((ROOT/'scripts').glob('*.sh')))
paths.extend(sorted((ROOT/'results').glob('*')))
paths.extend(sorted((ROOT/'genealogy').glob('*')))
with zipfile.ZipFile(OUT,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in paths:
  if p.is_file():z.write(p,arcname=ROOT.name+'/'+p.relative_to(ROOT).as_posix())
with zipfile.ZipFile(OUT) as z:
 assert z.testzip() is None
print('V1855M_SENDBACK_WRITTEN',OUT,OUT.stat().st_size)
