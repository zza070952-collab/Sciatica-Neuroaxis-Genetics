"""Fetch only figure-level outputs from the author's server; remote originals are read-only."""
from pathlib import Path
import sys,subprocess,os,shlex,re
P=Path(__file__).resolve().parent; dest=P.parents[1]/"source_data"/"figure_inputs";dest.mkdir(parents=True,exist_ok=True)
host=os.environ["SCIATICA_SSH_HOST"]; root=os.environ["SCIATICA_REVIEW_ROOT"]
ssh=os.environ.get("SSH_EXE","ssh"); env="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1;"
def run(cmd,stdin=b""):
 t=subprocess.run([ssh,"-o","BatchMode=yes",host,env+cmd],input=stdin,capture_output=True)
 if t.returncode:raise RuntimeError(t.stderr.decode(errors="replace")[-1900:]+t.stdout.decode(errors="replace")[-950:])
 return t.stdout
if sys.argv[1]=="r":
 b=run("cd "+shlex.quote(root+"/core")+" && Rscript --vanilla -",(P/"derive_display_R.R").read_bytes())
 tabs=re.findall(rb"TABLE_START (\w+)\r?\n(.*?)TABLE_END",b,re.S)
 assert len(tabs)==2
 for n,body in tabs:(dest/(n.decode()+".tsv")).write_bytes(body)
elif sys.argv[1]=="umap":
 b=run("cd "+shlex.quote(root+"/atlas")+" && "+shlex.quote(os.environ["SCIATICA_ATLAS_PYTHON"])+" -",(P/"derive_display_py.py").read_bytes())
 assert b.startswith(b"cell\ttype\tdonor\tUMAP1\tUMAP2") and len(b.splitlines())==1067
 (dest/"DRG_UMAP.tsv").write_bytes(b)
elif sys.argv[1]=="cis":
 s=b"""import pandas as pd,sys
for gene,id in [('TXNL1','ENSG00000091164'),('WDR7','ENSG00000091157')]:
 t=pd.read_csv('harmonized/'+id+'__QTD000021.tsv.gz',sep='\\t')
 print('COLS',list(t),file=sys.stderr)
 cols=['rsid','position','g_p','q_p']
 if not set(cols)<=set(t):raise RuntimeError('review schema before plotting')
 t=t[cols].copy();t['gene']=gene;t.to_csv(sys.stdout,index=False,sep='\\t',header=gene=='TXNL1')
"""
 b=run("cd "+shlex.quote(root+"/cis")+" && "+shlex.quote(os.environ["SCIATICA_ATLAS_PYTHON"])+" -",s);(dest/"regional_monocyte.tsv").write_bytes(b)
