"""Additional adult-only GSE201586 broad-class comparator and separate age sensitivity, no subtype relabelling."""
import tarfile,hashlib,io,h5py
import pandas as pd,numpy as np
from scipy import sparse
from magma import gene_results,base,raw,w,o,subprocess,shlex,multipletests,Path
root=Path('@AUXILIARY_REFERENCE_ROOT@')
tar=root/'01_data_raw/human_drg_final/GSE201586/GSE201586_RAW.tar'
meta=root/'06_results_tables/P2_GSE201586_CELL_METADATA.tsv.gz'
donorfile=Path('@ATLAS_REFERENCE_ROOT@')/'GSE201586_ADULT_DONOR_ELIGIBILITY.tsv'
m=pd.read_csv(meta,sep='\t')
assert m.cell_id.is_unique and m.Species.eq('Human').all()
aa=pd.read_csv(donorfile,sep='\t').set_index('donor');adults=aa.index[aa.adult_status=='INCLUDE_ADULT'].tolist()
assert len(adults)==5 and pd.isna(aa.at['Hom_1','age_years']) and aa.at['Hom_5','age_years']==16
out=o/'backup_magma';out.mkdir(exist_ok=True)
ex={};n={};inter=[];symbol=None
with tarfile.open(tar) as ar:
 for member in ar:
  if not member.name.endswith('_raw_feature_bc_matrix.h5'):continue
  gsm,lib=Path(member.name).name.split('_')[:2];q=m.loc[m['orig.ident']==lib].copy();assert len(q) and q.GEO_sample.eq(gsm).all()
  with ar.extractfile(member) as inp:dat=inp.read()
  mh=hashlib.sha256(dat).hexdigest()
  with h5py.File(io.BytesIO(dat),'r') as ff:
   h=ff['matrix'];key=h['features/name'].asstr()[:];gid=h['features/id'].asstr()[:];bits=h['barcodes'].asstr()[:]
   if symbol is None:
    symbol=pd.Index(key);ids=pd.Index(gid);assert ids.is_unique
   else:assert np.array_equal(key,symbol) and np.array_equal(ids,gid)
   idx=pd.Index(bits).get_indexer(q.cell_id.str.rsplit('_',n=1).str[0]);hit=idx>=0;count=len(q);q=q.loc[hit];idx=idx[hit]
   f=sparse.csc_matrix((h['data'][:],h['indices'][:],h['indptr'][:]),shape=tuple(h['shape'][:]))[:,idx].T.tocsr().astype('float32')
  names=q.celltype.astype(str).values;dd=q.donor.unique();assert len(dd)==1;d=dd[0];total=np.asarray(f.sum(axis=1)).ravel();assert (total>0).all()
  f=f.multiply((1e4/total)[:,None]).tocsr();np.log1p(f.data,out=f.data)
  for t in sorted(set(names)):
   sub=(names==t);pair=d,t;ex[pair]=ex.get(pair,0)+np.asarray(f[sub].sum(axis=0),dtype=float).ravel();n[pair]=n.get(pair,0)+int(sub.sum())
  inter.append([gsm,lib,d,count,len(q),count-len(q),mh]);del f,dat
pd.DataFrame(inter,columns=['GSM','preparation','donor','author_cells','matched','unmatched','raw_H5_sha256']).to_csv(out/'library_match.tsv',sep='\t',index=False)
pd.Series(n,name='n_cells').rename_axis(['donor','cell_class']).to_csv(out/'all_donor_counts.tsv',sep='\t')
assert len(inter)==18
for pair in ex:ex[pair]/=n[pair]
types=sorted({t for _,t in n if sum(n.get((d,t),0)>=10 for d in adults)>=3})
keep=~symbol.duplicated(keep=False)&symbol.notna()&(symbol!='');gene=gene_results();rows=[]
for fam,ds in [('adults_only',adults),('adults_plus_unknown',adults+['Hom_1']),('adults_plus_16',adults+['Hom_5'])]:
 Q=pd.DataFrame({t:np.mean([ex[(d,t)][keep] for d in ds if n.get((d,t),0)>=10],axis=0) for t in types},index=symbol[keep])
 Q=Q[Q.sum(axis=1)>0].join(gene.set_index('symbol')[['GENE']],how='inner').set_index('GENE');Q['Average']=Q.mean(axis=1)
 for j,t in enumerate(types):
  prefix=w/f'backup_age_{fam}_{j:02}';cov=str(prefix)+'.cov';sub=Q[[t,'Average']].rename(columns={t:'Subtype'});sub.to_csv(cov,sep='\t')
  cmd=[str(base/'work/software/phase3_magma/magma_v1.10/magma'),'--gene-results',str(raw),'--gene-covar',cov,'--model','direction-covar=greater','condition-hide=Average','--out',str(prefix)]
  with open(f'logs/backup_age_{fam}_{j:02}.log','w') as f:
   f.write(shlex.join(cmd)+'\n');f.flush();rc=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode
  r={'family':fam,'type':t,'donors_in_atlas':len(ds),'donors_meeting_cell_threshold':sum(n.get((d,t),0)>=10 for d in ds),'n_genes':len(sub),'exitcode':rc,'expression_average_correlation':sub.corr().iloc[0,1]}
  if not rc:
   z=pd.read_csv(str(prefix)+'.gsa.out',sep=r'\s+',comment='#').loc[lambda a:a.VARIABLE=='Subtype'].iloc[0]
   r.update(BETA=z.BETA,SE=z.SE,P=z.P)
  rows.append(r)
df=pd.DataFrame(rows);df['BH']=np.nan
for name,z in df.groupby('family'):
 i=z.index[z.P.notna()];df.loc[i,'BH']=np.minimum(1,multipletests(z.loc[i,'P'],method='fdr_bh')[1]*len(z)/len(i))
df.to_csv(out/'magma_broad_by_age_eligibility.tsv',sep='\t',index=False)
print(df.groupby('family').agg(tests=('type','count'),min_P=('P','min'),min_q=('BH','min')))
