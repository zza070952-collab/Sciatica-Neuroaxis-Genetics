"""Call official CELLEX functions; freeze common donor-specific ANOVA universe before ES computation."""
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path('work/CELLEX').resolve()))
import cellex
import pandas as pd,numpy as np
p=cellex.preprocessing;o=Path('outputs');w=Path('work');seed=20261210;np.random.seed(seed)
meta=pd.read_csv(o/'cell_qc.tsv',sep='\t',index_col=0)
qual=pd.read_csv(o/'subtype_eligibility.tsv',sep='\t',index_col=0);types=list(qual.index[qual.primary])
meta=meta[meta.kept & meta.type.isin(types)];X=pd.read_csv('inputs/counts.csv.gz',index_col=0);profiles={};annotations={};audit=[]
for dn,obs in meta.groupby('donor'):
 m=X[obs.index].astype('float32');ann=obs.type
 m,ann=cellex.utils.parse_input(m,ann,False)
 m=p.remove_non_expressed(df=m,verbose=False);m=p.log_normalize(df=m,verbose=False)
 mm=p.anova(df=m,annotation=ann,verbose=False)['df'];profiles[dn]=mm;annotations[dn]=ann
 audit.append([dn,len(set(obs.type)),len(obs),len(X),len(m),len(mm)]);print('pass1',audit[-1],flush=True)
shared=sorted(set.intersection(*(set(s.index) for s in profiles.values())))
assert len(shared)>5
scores=[]
for dn,mm in profiles.items():
 es=cellex.ESObject(data=mm.loc[shared],annotation=pd.Series(annotations[dn],index=mm.columns),remove_non_expressed=False,normalize=False,anova=False,verbose=True)
 es.compute(verbose=True);q=es.results['esmu'].reindex(index=shared,columns=types);assert np.isfinite(q).all().all();q.to_csv(w/f'CELLEX_{dn}.tsv.gz',sep='\t');scores.append(q)
a=sum(scores)/len(scores);a.index.name='symbol';a.to_csv(w/'cellex_equal_donor.tsv.gz',sep='\t')
z=pd.DataFrame(audit,columns=['donor','subtypes','cells','input_genes','expressed_genes','pass_ANOVA_genes']);z['shared_eligible_genes']=len(a);z.to_csv(o/'cell_annotation_manifest.tsv',sep='\t',index=False)
a.corr().to_csv(o/'cellex_gene_specificity_correlation.tsv',sep='\t')
print('FINAL',a.shape,z.to_dict('records'),flush=True)
