#!/usr/bin/env python3
"""Make a temporary plotting-input ZIP from the canonical public data, not a second submission package."""
import argparse,zipfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=a.repo/'reproduce_manuscript';a.out.parent.mkdir(parents=True,exist_ok=True);assert not a.out.exists(),a.out
with zipfile.ZipFile(a.out,'w',zipfile.ZIP_DEFLATED) as z:
 for f in sorted((r/'publication_update_20261214/02_Tables_to_update').glob('*.csv')):z.write(f,'02_Tables_to_update/'+f.name)
 for f in sorted((r/'extended_data').glob('DataS[1-5]_*')):
  if f.is_file():z.write(f,'03_Extended_Data/'+f.name)
with zipfile.ZipFile(a.out) as z:assert z.testzip() is None and len(z.namelist())==16
print(a.out)
