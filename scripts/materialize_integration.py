"""Instantiate path slots in a NEW private working directory; no downloads or model runs."""
import os,re,sys,shutil
from pathlib import Path
src=Path(__file__).resolve().parents[1]/"revision_multimethod_20261210"; dest=Path(sys.argv[1]).resolve()
if dest.exists():raise SystemExit("Choose a fresh destination (never overwrite existing work).")
files={}
for p in src.rglob("*"):
 if not p.is_file():continue
 s=p.read_text(encoding="utf8")
 for k in sorted(set(re.findall(r"@([A-Z_]+)@",s))):
  v=os.environ.get(k,"")
  if not re.fullmatch(r"/[A-Za-z0-9_./-]+",v):raise SystemExit("Missing/unsafe absolute POSIX path: "+k)
  s=s.replace("@"+k+"@",v)
 files[p.relative_to(src)]=s
for n,s in files.items():
 p=dest/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(s,encoding="utf8")
print("Materialized",len(files),"scripts. See the runbook before execution.")
