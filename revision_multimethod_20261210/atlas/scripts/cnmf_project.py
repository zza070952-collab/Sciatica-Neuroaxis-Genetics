"""Fixed-weight projection, held-out donors and a separately processed adult DRG atlas. No disease tests."""
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
from scipy.optimize import nnls,linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from cnmf import cNMF
from cnmf.cnmf import load_df_from_npz
import sys
o=Path('outputs');w=Path('work');basepath=w/'cnmf'
k=int(pd.read_csv(o/'cnmf_k_selection.tsv',sep='\t').query('selected').k.iloc[0])
main=cNMF(output_dir=str(basepath),name='adult');U,S,T,top=main.load_results(k,.1)
def project(obj,train,columns):
 _,_,TPM,_=train.load_results(k,.1); stats=load_df_from_npz(train.paths['tpm_stats'])
 genes=[g for g in Path(train.paths['nmf_genes_list']).read_text().splitlines() if g in obj.var_names and g in TPM.index and stats.loc[g,'__std']>0];assert len(genes)>=1000,(len(genes),'insufficient cross-platform features')
 lib=np.asarray(obj.X.sum(axis=1)).ravel();assert np.all(lib>0)
 X=obj[:,genes].X.toarray().astype(float)/lib[:,None]*1e6;sd=stats.loc[genes,'__std'].to_numpy();X/=sd
 A=TPM.loc[genes].values/sd[:,None];res=np.vstack([nnls(A,y)[0] for y in X]);rs=res.sum(1);res=np.divide(res,rs[:,None],out=np.full_like(res,np.nan),where=rs[:,None]>0)
 return pd.DataFrame(res,index=obj.obs_names,columns=columns),len(genes)
allraw=ad.read_h5ad(w/'counts.h5ad')
def lodo(d):
 obj=allraw[allraw.obs.donor!=d].copy();held=allraw[allraw.obs.donor==d].copy();cf=w/f'train_{d}.h5ad';obj.write_h5ad(cf,compression='lzf')
 t=cNMF(output_dir=str(basepath),name=f'omit_{d}')
 t.prepare(str(cf),components=[k],n_iter=50,seed=20261210,num_highvar_genes=2000,densify=True)
 t.factorize(worker_i=0,total_workers=1);t.combine();t.consensus(k,density_threshold=.1,local_neighborhood_size=.30,show_clustering=False,build_ref=False)
 _,_,wt,_=t.load_results(k,.1)
 h=list(set(Path(main.paths['nmf_genes_list']).read_text().splitlines())&set(Path(t.paths['nmf_genes_list']).read_text().splitlines()));h.sort()
 # Match ALL programs, not only the TXNL1-positive. Common feature-wise train SD and cosine.
 sd=load_df_from_npz(main.paths['tpm_stats']).loc[h,'__std'].values
 sim=1-cdist((T.loc[h].values/sd[:,None]).T,(wt.loc[h].values/sd[:,None]).T,metric='cosine');r,c=linear_sum_assignment(-sim)
 pr,n=project(held,t,list(wt));links=[]
 for i,j in zip(r,c):
    pg=T.columns[i];tg=wt.columns[j];x=U.loc[pr.index,pg];y=pr[tg];links.append([d,pg,tg,sim[i,j],spearmanr(x,y).statistic,len(h),n,len(x),'train on other two; assigned cosine; held-out comparison to non-independent full-data projection'])
 pd.DataFrame(links,columns=['omitted','full_program','train_program','matched_cosine','heldout_usage_rho','common_hvg','projection_hvg','heldout_cells','scope']).to_csv(o/f'program_LODO_{d}.tsv',sep='\t',index=False)
def external():
 b=Path('@ATLAS_REFERENCE_ROOT@/06_scDRS/GSE201586.adult_author.raw_counts.h5ad')
 a=ad.read_h5ad(b,backed='r');assert 'cell_class' in a.obs and 'gene_symbol' in a.var
 q=a[a.obs.cell_class=='DRG Neuron'].to_memory();sym=q.var.gene_symbol.astype('string');# aggregate duplicate symbols, keep library sizes (never renormalize the filter)
 good=sym.fillna('').astype(str);good=good.where(~good.duplicated(keep=False)&(good!=''),q.var_names.to_series().map(lambda s:'UNMAPPED_'+s));q.var_names=good.to_numpy(dtype=str)
 assert q.obs.donor.nunique()==5
 pr,n=project(q,main,list(T));pr['donor']=q.obs.loc[pr.index,'donor'];r=pr.groupby('donor',observed=True)[list(T)].agg(['mean','median','size']).stack(level=0,future_stack=True).reset_index();r.columns=['donor','program','mean_usage','median_usage','n_cells'];r['common_hvg']=n;r['scope']='fixed full-data TPM spectra; adult GSE201586 broad neurons only; detected program usage is not disease replication';r.to_csv(o/'program_external_projection.tsv',sep='\t',index=False)
if sys.argv[1]=='external':external()
else:lodo(sys.argv[1])
