"""Real observed injury atlas by library; no nucleus- or library-level case/control p values."""
from pathlib import Path
import os,csv,concurrent.futures as cf
import numpy as np,pandas as pd
from scipy.io import mmread
from fetch09 import get,C,raw
os.environ['PATH']='@CONDA_ROOT@/bin:'+os.environ['PATH']
rr=[r for r in csv.DictReader(open(C/'download_manifest.tsv'),delimiter='\t') if r['file'].startswith('GSM879')]
assert len(rr)==24
with cf.ThreadPoolExecutor(2) as ex:res=list(ex.map(get,rr))
pd.DataFrame(res,columns=['file','url','bytes','sha256','status','diagnostic']).to_csv(C/'M09_library_fetch.tsv',sep='\t',index=False)
out=[]
for p in sorted(raw.glob('GSM879*_DGE_filtered_DGE.mtx.gz')):
 pre=p.name.removesuffix('_DGE.mtx.gz');meta=pd.read_csv(raw/(pre+'_cell_metadata.csv.gz'));a=pd.read_csv(raw/(pre+'_all_genes.csv.gz'));x=mmread(p).tocsr();x.eliminate_zeros();ids=np.flatnonzero(a.gene_name=='Txnl1')
 assert len(ids)==1 and x.shape==(len(meta),len(a)) and np.array_equal(np.asarray(x.sum(1)).ravel(),meta.tscp_count.values)
 v=x[:,ids[0]];out.append([pre.split('_')[0],pre.split('_')[1],len(meta),int((v>0).sum()),int(v.sum()),int(x.sum()),float((v>0).sum()/len(meta)),';'.join(meta.columns),'not_identifiable_as_independent_animals'])
pd.DataFrame(out,columns=['GSM','library','n_nuclei','Txnl1_detected_nuclei','Txnl1_counts','total_counts','fraction_detected','metadata_columns','inference']).to_csv(C/'M09/GSE289659_library_description.tsv',sep='\t',index=False)
print('libraries',len(out),flush=True)
