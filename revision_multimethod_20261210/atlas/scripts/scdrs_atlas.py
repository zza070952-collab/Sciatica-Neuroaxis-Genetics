"""Official scDRS: refit model, matched control sets and group test per independent branch."""
from pathlib import Path
import numpy as np,pandas as pd,scanpy as sc,anndata as ad,scdrs,sys
from scipy import sparse
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
from magma import gene_results
import json,os
o=Path('outputs');w=Path('work')
elig=pd.read_csv(o/'subtype_eligibility.tsv',sep='\t',index_col=0);primary=set(elig.index[elig.primary])
g=gene_results().sort_values(['ZSTAT','GENE'],ascending=[False,True],kind='stable').iloc[:1000].copy();g.to_csv(o/'scdrs_locked_top1000.tsv',sep='\t',index=False)
dataset=sys.argv[1] if len(sys.argv)>1 else 'GSE249746'
pr=dataset=='GSE249746'
if pr: base=ad.read_h5ad(w/'log.h5ad')
else:
    backup=Path('@ATLAS_REFERENCE_ROOT@/06_scDRS/GSE201586.adult_author.raw_counts.h5ad')
    base=ad.read_h5ad(backup);print('BACKUP',base.shape,list(base.obs),list(base.var),list(base.var_names[:5]),flush=True)
    sym=base.var.gene_symbol.astype('string')
    # Map backup Ensembl identifiers to that accession's own author gene symbols. Ambiguous pairs are excluded.
    keep=sym.notna()&(sym!='')&(~sym.duplicated(keep=False));base=base[:,keep.to_numpy(dtype=bool)].copy();base.var_names=sym[keep].tolist()
    maps=pd.read_csv('inputs/backup_map.tsv',sep='\t',index_col=0);assert set(maps.index)==set(base.obs_names)
    for v in ['type','donor']:base.obs[v]=maps.loc[base.obs_names,v].to_numpy()
    assert base.obs.donor.nunique()==5
    sc.pp.normalize_total(base,target_sum=1e4);sc.pp.log1p(base)
    c=pd.crosstab(base.obs.type,base.obs.donor);primary=set(c.index[((c>=10).sum(axis=1)>=3)])
outdir=o if pr else o/'backup_scdrs';outdir.mkdir(exist_ok=True)
donors=sorted(base.obs.donor.unique());idx=0;coverage=[];gt=[];cells=[];don=[]
branches=[('primary',None,g)]
if pr:
    no18=g[g.CHR.astype(str)!='18'];assert len(no18)<len(g) and 'TXNL1' not in set(no18.symbol)
    branches += [('minus_TXNL1',None,g[g.symbol!='TXNL1']),('minus_chr18',None,no18)]+[(f'omit_{d}',d,g) for d in donors]
if os.environ.get('SCDRS_BRANCH'):
    branches=[t for t in branches if t[0]==os.environ['SCDRS_BRANCH']]
    assert len(branches)==1;outdir=w/'scdrs_correction';outdir.mkdir(exist_ok=True)
for name,excl,keepgenes in branches:
  x=base[base.obs.donor!=excl].copy() if excl else base.copy()
  keep=x.var_names[np.asarray((x.X>0).sum(axis=0)).ravel()>0]
  x=x[:,keep].copy(); tmp=keepgenes[keepgenes.symbol.isin(x.var_names)]
  coverage.append(dict(dataset=dataset,branch=name,requested=len(keepgenes),in_matrix=len(tmp),n_cells=x.n_obs,n_donors=x.obs.donor.nunique(),TXNL1_in_scores='TXNL1' in set(tmp.symbol)))
  cov=pd.get_dummies(x.obs.donor.astype(str),drop_first=True,dtype=float);assert np.linalg.matrix_rank(np.c_[np.ones(len(cov)),cov])==1+cov.shape[1]
  # Use official recommended group heterogeneity graph. Scoring always uses all detectable genes.
  graph=x.copy();sc.pp.highly_variable_genes(graph,n_top_genes=2000,flavor='seurat');sc.pp.pca(graph,n_comps=20,random_state=20261210);sc.pp.neighbors(graph,n_pcs=20,n_neighbors=15,random_state=20261210);x.obsp['connectivities']=graph.obsp['connectivities'];del graph
  scdrs.pp.preprocess(x,cov=cov)
  score=scdrs.method.score_cell(x,list(tmp.symbol),list(tmp.ZSTAT),n_ctrl=1000,ctrl_match_key='mean_var',weight_opt='vs',return_ctrl_norm_score=True,random_seed=20261210)
  if pr:score.to_csv(w/f'scdrs_{dataset}_{name}_full.tsv.gz',sep='\t')
  else:np.savez_compressed(w/f'scdrs_{dataset}_{name}_controls.npz',control=score.filter(like='ctrl_norm').values,index=score.index.to_numpy(dtype=str))
  ds=x.obs[['donor','type']].join(score[[v for v in ['raw_score','norm_score','pval','nlog10_pval','zscore'] if v in score]])
  ds['branch']=name;ds.index.name='cell';cells.append(ds.reset_index());a=ds.groupby(['donor','type'],observed=True).norm_score.agg(['size','mean','median','std']).reset_index();a['branch']=name;don.append(a)
  # Dropping tiny groups from the heterogeneity analysis does not change cell scores.
  enough=set(x.obs.type.value_counts().loc[lambda z:z>=3].index)
  xx=x[x.obs.type.isin(enough)].copy();res=scdrs.method.downstream_group_analysis(xx,score.loc[xx.obs_names],group_cols=['type'])['type']
  res=res.reindex(sorted(x.obs.type.unique()));res.index.name='type';res['branch']=name;res['eligible_primary']=res.index.isin(primary)
  for p in ['assoc_mcp','hetero_mcp']:
    idx=res.index[res.eligible_primary&res[p].notna()]
    res.loc[idx,p+'_BH']=multipletests(res.loc[idx,p],method='fdr_bh')[1] if len(idx) else []
  res['mean_norm_score']=ds.groupby('type',observed=True).norm_score.mean();gt.append(res.reset_index())
  for filename,df in [('scdrs_cell_scores.tsv.gz',pd.concat(cells)),('scdrs_group_results.tsv',pd.concat(gt)),('scdrs_donor_sensitivity.tsv',pd.concat(don)),('gene_set_coverage.tsv',pd.DataFrame(coverage))]:df.to_csv(outdir/filename,sep='\t',index=False)
  print('BRANCH_FINISHED',name,coverage[-1],flush=True)
