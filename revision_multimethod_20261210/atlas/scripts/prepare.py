from pathlib import Path
import gzip,json
import numpy as np,pandas as pd,anndata as ad
from scipy import sparse
from importlib.metadata import version
out=Path('outputs');w=Path('work')
s=[]
for l in gzip.open('inputs/family.soft.gz','rt'):
    l=l.rstrip('\n')
    if l.startswith('^SAMPLE = '):s.append({'gsm':l.split(' = ',1)[1]})
    elif s and l.startswith('!Sample_title = '):s[-1]['cell']=l.split(' = ',1)[1]
    elif s and l.startswith('!Sample_characteristics_ch1 = '):
        k,v=l.split(' = ',1)[1].split(': ',1);s[-1][k]=v
m=pd.DataFrame(s).set_index('cell').rename(columns={'donor id':'donor','cell identity':'type','sequencing batch':'batch'})
x=pd.read_csv('inputs/counts.csv.gz',index_col=0)
assert x.index.is_unique and x.columns.is_unique and m.index.is_unique and set(x)==set(m.index)
m=m.loc[x.columns];z=x.to_numpy();assert np.issubdtype(z.dtype,np.integer) and z.min()>=0
m['reads']=x.sum(axis=0);m['genes']=(x>0).sum(axis=0);m['TXNL1_reads']=x.loc['TXNL1'];m['kept']=(m['type']!='Glia.cont')&(m.reads>0)
a=pd.read_csv('inputs/author_newname.csv',index_col=0)
assert set(a.index)==set(m[m.kept].index) and (a['cl.conserv_final']==m.loc[a.index,'type']).all()
m['display_type']=m.type.str.replace('hAb.','hAβ.',regex=False).str.replace('hAd.','hAδ.',regex=False)
m.index.name='cell';m.to_csv(out/'cell_qc.tsv',sep='\t');m.reset_index()[['cell','gsm','donor','batch','age(years)','gender','region','type','display_type','kept']].to_csv(out/'donor_library_map.tsv',sep='\t',index=False)
m=m[m.kept].copy(); genes=x.index.astype(str);c=sparse.csr_matrix(x[m.index].values.T,dtype=np.float32);del x,z
A=ad.AnnData(c,obs=m,var=pd.DataFrame(index=pd.Index(genes,name='gene')))
A.write_h5ad(w/'counts.h5ad',compression='lzf');N=A.copy();N.X=N.X.multiply((1e4/N.obs.reads.to_numpy())[:,None]).tocsr().astype(np.float32);np.log1p(N.X.data,out=N.X.data);N.write_h5ad(w/'log.h5ad',compression='lzf')
sizes=pd.crosstab(m.type,m.donor);sizes['primary']=(sizes>=10).all(axis=1);sizes['sensitivity_ge5']=(sizes[list(sorted(m.donor.unique()))]>=5).all(axis=1);sizes.to_csv(out/'subtype_eligibility.tsv',sep='\t')
rows={}
for (d,t),g in m.groupby(['donor','type']):rows[d+'|'+t]=np.asarray(N.X[m.index.get_indexer(g.index)].mean(axis=0)).ravel()
pd.DataFrame(rows,index=A.var_names).to_csv(w/'donor_type_expression.tsv.gz',sep='\t',float_format='%.8g')
print('shape',A.shape,'magma eligible',sizes.primary.sum(),'sensitivity',sizes.sensitivity_ge5.sum(),'donors',list(m.donor.unique()),'versions',[(k,version(k)) for k in ['numpy','scipy','anndata','pandas']])
