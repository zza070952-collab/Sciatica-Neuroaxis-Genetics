"""Safe triangular MAGMA covariance subsetting, retaining signed lower diagonals.
Only published general features are read from the shared resource cache.
Fold-specific MAGMA excludes the held-out chromosome before input to ANY operation,
including upstream feature selection and covariance regularization using Var(Y).
"""
from pathlib import Path as P
import os, csv, sys, subprocess, json, concurrent.futures, collections, time, hashlib
import numpy as np
import pandas as pd
R=P(__file__).resolve().parent; ROOT=R.parents[1]; O=R/'M02'; O.mkdir(exist_ok=True)
SRC=ROOT/'work/software/src/phase5/pops-master'
REF=P('@REFERENCE_ROOT@/pops')
PRE=REF/'munged_features/pops_features'
PR=ROOT/'results/phase3_final/03_magma/raw/SCIATICA_10kb'
AN=SRC/'example/data/utils/gene_annot_jun10.txt'
REG=ROOT/'results/JTM_TXNL1_DRG_extension_20261128/results/locus'
PY='@CONDA_ROOT@/envs/pops_env/bin/python'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4<<20),b''):h.update(b)
 return h.hexdigest()
def tsv(df,name):df.to_csv(O/name,sep='\t',index=False,na_rep='NA')
def main():
 a=pd.read_csv(AN,sep='\t',dtype={'CHR':str}); s=pd.read_csv(str(PR)+'.genes.out',sep=r'\s+',dtype={'GENE':str,'CHR':str})
 loc=pd.read_csv(next((ROOT/'work/software/phase3_magma/NCBI37.3').glob('*.gene.loc')),sep='\t',header=None,names=['GENE','CHR','S0','S1','STRAND','NAME'],dtype={'GENE':str,'CHR':str})
 match=loc.merge(a,on=['NAME','CHR']); match=match[(match.S0<=match.END)&(match.S1>=match.START)]
 match=match[~match.duplicated('GENE',False)&~match.duplicated('ENSGID',False)]
 mapid=dict(zip(match.GENE,match.ENSGID))
 chunks=pd.read_csv(REF/'chunks.tsv',sep='\t'); features=[]
 for i,r in chunks.iterrows():
  n=int(r['chunk']); pp=str(PRE)+'.mat.%d.npy'%n
  h=sha(pp); ar=np.load(pp,mmap_mode='r'); cols=open(str(PRE)+'.cols.%d.txt'%n).read().splitlines(); assert len(cols)==ar.shape[1] and h==r.sha256 and ar.shape==(r.genes,r.features)
  features+=cols
 chkids=open(str(PRE)+'.rows.txt').read().splitlines(); assert set(chkids)==set(a.ENSGID) and len(set(features))==len(features) and len(features)>50000
 tsv(pd.DataFrame([dict(official_annotation_genes=len(a),magma_tested=len(s),retained_mapped_training_genes=s.GENE.isin(mapid).sum(),features=len(features),chunks=len(chunks),eligible_autosomal_reference_genes=a.CHR.isin([str(c) for c in range(1,23)]).sum(),feature_archive_sha256=(REF/'source_archive.sha256').read_text().split()[0],verified_chunks=len(chunks),magma_raw_sha256=sha(str(PR)+'.genes.raw'),magma_out_sha256=sha(str(PR)+'.genes.out'),software_sha256=sha(SRC/'pops.py'),map='exact unique symbol and chromosome, overlapping original gene intervals; duplicate ENSG or Entrez removed')]),'feature_qc.tsv')
 tsv(s[['GENE','CHR']].assign(ENSGID=lambda x:x.GENE.map(mapid)),'entrez_ensg_covariance_mapping.tsv')
 lines=open(str(PR)+'.genes.raw').read().splitlines(); head=lines[:2]; data=[v.split() for v in lines[2:] if v.strip()]
 assert [v[0] for v in data]==list(s.GENE)
 cleaned=[]; hist={}
 for v in data:
  ent,ch=v[:2]; history=hist.setdefault(ch,[])
  if ent in mapid:
   co=v[9:]; assert len(co)<=len(history)
   co2=[x for k,x in zip(history[-len(co):],co) if k] if co else []
   cleaned.append((ch,' '.join([mapid[ent]]+v[1:9]+co2)+'\n'))
  history.append(ent in mapid)
 sm=s[s.GENE.isin(mapid)].copy(); sm['GENE']=sm.GENE.map(mapid)
 folds=[18]+[i for i in range(1,23) if i!=18]
 meta=[]
 def one(fold):
  fd=O/('fold%02d'%fold);fd.mkdir(exist_ok=True)
  r=fd/'run'
  if not (fd/'validated.tsv').exists():
   p=fd/'train'; train=sm.loc[sm.CHR!=str(fold)].copy(); assert len(train)>10000
   with open(str(p)+'.genes.raw','w') as w:w.write('\n'.join(head)+'\n');w.writelines(v for ch,v in cleaned if ch!=str(fold))
   train.to_csv(str(p)+'.genes.out',sep='\t',index=False)
   cs=[str(i) for i in range(1,23) if i!=fold]
   args=[PY,str(SRC/'pops.py'),'--gene_annot_path',str(AN),'--magma_prefix',str(p),'--feature_mat_prefix',str(PRE),'--num_feature_chunks',str(len(chunks)),'--control_features_path',str(SRC/'example/data/utils/features_jul17_control.txt'),'--training_chromosomes']+cs+['--feature_selection_chromosomes']+cs+['--project_out_covariates_chromosomes']+cs+['--out_prefix',str(r),'--random_seed','42','--verbose']
   (fd/'command.json').write_text(json.dumps(args))
   env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
   with open(fd/'run.log','w') as log: ret=subprocess.call(args,stdout=log,stderr=log,env=env)
   if ret: raise RuntimeError('PoPS fold %s stopped %s; %s'%(fold,ret,(fd/'run.log').read_text()[-1400:]))
   pred=pd.read_csv(str(r)+'.preds',sep='\t').merge(a,on='ENSGID',validate='one_to_one')
   sub=pred[pred.CHR==str(fold)].copy()
   for c in ['training_gene','feature_selection_gene','project_out_covariates_gene']:assert not sub[c].astype(bool).any()
   assert sub.PoPS_Score.notna().all()
   sub.to_csv(fd/'validated.tsv',sep='\t',index=False)
  print('validated',fold,flush=True)
  tab=pd.read_csv(fd/'validated.tsv',sep='\t')
  if fold==18:
   rg=pd.read_csv(REG/'TXNL1_regional_gene_evidence.tsv',sep='\t'); rg=rg[rg.trait=='SCIATICA'][['gene_symbol']].drop_duplicates()
   zz=rg.merge(tab[['NAME','PoPS_Score']],left_on='gene_symbol',right_on='NAME',how='left'); zz['locus_rank_among_scored']=zz.PoPS_Score.rank(ascending=False,method='min');zz['status']=np.where(zz.PoPS_Score.notna(),'SCORED','NOT_TESTABLE_no_official_model');tsv(zz,'pops_chr18_competitors.tsv')
  return tab
 with concurrent.futures.ThreadPoolExecutor(2) as ex:
  tabs=list(ex.map(one,folds))
 g=pd.concat(tabs,ignore_index=True);g['rank']=g.PoPS_Score.rank(ascending=False,method='min');tsv(g,'pops_genomewide.tsv')
 c=pd.read_csv(ROOT/'results/phase3_final/07_genetic_candidates/provisional_genetic_candidates.tsv',sep='\t')
 tsv(c[['gene','ensembl_gene']].merge(g,how='left',left_on='ensembl_gene',right_on='ENSGID'),'pops_frozen_candidates.tsv')
 (O/'loco_audit.json').write_text(json.dumps({'heldouts':folds,'n_scored':len(g),'feature_selection_training_and_covariate_projection_exclude_each_heldout':True,'magma_inputs_pre_excluded_target_chr_even_from_regularization':True,'seed':42},indent=2))
if __name__=='__main__':main()
