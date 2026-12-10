from pathlib import Path as P
import os,sys,re,csv,subprocess,hashlib,json,math
from freshregional import R,ROOT,O,I,tsv
import pandas as pd
from scipy.stats import norm
from corrections import multipletests
FD=ROOT/'work/software/phase3_twas/fusion_twas'; FS=FD/'FUSION.assoc_test.R'
def main():
 out=O/'fusion_full_region';out.mkdir(exist_ok=True)
 meta=pd.read_csv(R/'M03_full_region/model_meta.tsv',sep='\t')
 # This version differs by ONE diagnostic print statement only; primary R code and outputs unchanged.
 src=FS.read_text(); needle='# Compute TWAS Z-score'; assert src.count(needle)==1
 diag='cat("REGION_QC",wgtlist$ID[w],sum(!cur.miss),length(cur.miss),if(sum(cur.miss)>0) mean(all.r2pred[wgt.matrix[,mod.best]!=0]) else 1,"\\n",sep="\\t")'
 repl=src.replace(needle,diag+'\n\t\t\t'+needle);sc=out/'FUSION.with_coverage_only.R';sc.write_text(repl)
 env=dict(os.environ,PATH='@CONDA_ROOT@/envs/fusion_twas_r/bin:'+os.environ['PATH'],OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
 rows=[]
 for sumf in sorted(I.glob('*.paddedfusion.tsv')):
  ds=sumf.name.replace('.paddedfusion.tsv','')
  for pos in sorted((R/'M03_full_region').glob('*.pos')):
   tissue=pos.stem;od=out/(ds+'.'+tissue);rf=str(od)+'.dat'
   args=['@CONDA_ROOT@/envs/fusion_twas_r/bin/Rscript',str(sc),'--sumstats',str(sumf),'--weights',str(pos),'--weights_dir',str(FD.parent/'FUSION_WEIGHTS_EUR/extracted'/tissue),'--ref_ld_chr',str(FD.parent/'LDREF/1000G.EUR.'),'--chr','18','--out',rf]
   with open(str(od)+'.log','w') as log:rc=subprocess.call(args,cwd=FD,env=env,stdout=log,stderr=log)
   if rc:raise RuntimeError((str(od)+'.log',rc))
   zz=pd.read_csv(rf,sep=r'\s+'); qc={}
   for ln in open(str(od)+'.log'):
    if ln.startswith('REGION_QC\t'):
     _,k,n,tot,r2=ln.strip().split('\t');qc[k]=(int(n),int(tot),float(r2))
   for _,v in zz.iterrows():
    k=v.ID; found=meta[(meta.tissue==tissue)&(meta.modelID==k)].iloc[0]
    observed,total,r2=qc.get(k,(None,None,None))
    rows.append(dict(module='M01',dataset=ds,phenotype='UKB self-report sciatica' if ds.startswith('categorical') else ('UKB phecode sciatica' if ds.startswith('phecode') else 'UKB M51 structural comparator'),dependence='UK_BIOBANK',gene=found.gene,tissue=tissue,model=v.MODEL,modelID=k,weight_Z=v['TWAS.Z'],p=v['TWAS.P'],n_observed_gwas_for_model=observed,n_gwas_for_model=total,imputation_R2_at_weight_snps=r2,coverage=observed/total if total else None,FinnGen_Z=next((z['zscore'] for z in csv.DictReader(open(ROOT/'results/JTM_TXNL1_DRG_extension_20261128/results/locus/A1_regional_FUSION_models.tsv'),delimiter='\t') if z['trait']=='SCIATICA' and z['tissue']==tissue and z['ensembl_gene']==k.split('.')[0]),None),status='RAN' if pd.notna(v['TWAS.P']) else 'NOT_TESTABLE',sumstat_sha256=hashlib.sha256(sumf.read_bytes()).hexdigest(),software_sha256=hashlib.sha256(FS.read_bytes()).hexdigest()))
  df=pd.DataFrame([z for z in rows if z['dataset']==ds]); valid=df.p.notna()
  if valid.any():df.loc[valid,'BH_q_all_regional_models']=multipletests(df.loc[valid,'p'],method='fdr_bh')[1]; df.loc[valid,'Holm_p_all_regional_models']=multipletests(df.loc[valid,'p'],method='holm')[1]
  df.to_csv(out/(ds+'.all_models.tsv'),sep='\t',index=False,na_rep='NA')
if __name__=='__main__':main()
