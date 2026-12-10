import numpy as np,pandas as pd,subprocess,shlex
from pathlib import Path
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
w=Path('work');o=Path('outputs');base=Path('../..')
groot=base/'results/phase3_final/03_magma/raw';raw=groot/'SCIATICA_10kb.genes.raw'
def gene_results():
    genes=pd.read_csv(groot/'SCIATICA_10kb.genes.out',sep=r'\s+',dtype={'GENE':str})
    an=pd.read_csv(base/'work/software/phase3_magma/NCBI37.3/NCBI37.3.gene.loc',sep=r'\s+',header=None,dtype=str)
    an=an[[0,5]].drop_duplicates();an=an[~an[0].duplicated(keep=False)&~an[5].duplicated(keep=False)];an.columns=['GENE','symbol']
    return genes.merge(an,validate='1:1',on='GENE')
def main():
 g=gene_results();ex=pd.read_csv(w/'donor_type_expression.tsv.gz',sep='\t',index_col=0)
 types=pd.read_csv(o/'subtype_eligibility.tsv',sep='\t',index_col=0)
 donors=sorted({i.split('|')[0] for i in ex.columns})
 result=[];coll=[]
 for fam, ts, ds in [('primary',list(types.index[types.primary]),donors),('ge5',list(types.index[types.sensitivity_ge5]),donors)]+[(f'omit_{d}',list(types.index[types.primary]),[dd for dd in donors if dd!=d]) for d in donors]:
    Q=pd.DataFrame({t:ex[[d+'|'+t for d in ds]].mean(axis=1) for t in ts});Q=Q.loc[Q.sum(axis=1)>0].merge(g.set_index('symbol')[['GENE']],left_index=True,right_index=True).set_index('GENE')
    Q['Average']=Q.mean(axis=1)
    for j,t in enumerate(ts):
       sub=Q[[t,'Average']].rename(columns={t:'Subtype'});r=sub.corr().iat[0,1];rank=np.linalg.matrix_rank(np.column_stack([np.ones(len(sub)),sub]));coll.append([fam,t,len(ds),len(sub),r,1/(1-r*r),rank])
       prefix=w/f'magma_{fam}_{j:02}';cov=str(prefix)+'.cov';sub.to_csv(cov,sep='\t')
       cmd=[str(base/'work/software/phase3_magma/magma_v1.10/magma'),'--gene-results',str(raw),'--gene-covar',cov,'--model','direction-covar=greater','condition-hide=Average','--out',str(prefix)]
       with open(f'logs/magma_{fam}_{j:02}.log','w') as f:
            f.write(shlex.join(cmd)+'\n');f.flush();rc=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode
       rr={'family':fam,'type':t,'n_donors':len(ds),'n_genes_input':len(sub),'exitcode':rc}
       if rc==0:
          res=pd.read_csv(str(prefix)+'.gsa.out',sep=r'\s+',comment='#');row=res.loc[res.VARIABLE=='Subtype'].iloc[0]
          rr.update(NGENES=row.NGENES,BETA=row.BETA,BETA_STD=row.BETA_STD,SE=row.SE,P=row.P,lo95=row.BETA-1.96*row.SE,hi95=row.BETA+1.96*row.SE)
       result.append(rr)
    df=pd.DataFrame(result);df['BH']=np.nan
    if 'P' in df:
      for n,dd in df.groupby('family'):
        idx=dd.index[dd.P.notna()];df.loc[idx,'BH']=multipletests(dd.loc[idx,'P'],method='fdr_bh')[1]
    for name,dd in [('magma_type_primary',df[df.family=='primary']),('magma_type_lodo',df[df.family.str.startswith('omit')]),('magma_type_ge5',df[df.family=='ge5'])]:dd.to_csv(o/(name+'.tsv'),sep='\t',index=False)
    pd.DataFrame(coll,columns=['family','subtype','donors','genes','pearson_type_average','VIF','design_rank_with_intercept']).to_csv(o/'covariate_collinearity.tsv',sep='\t',index=False)
    print(fam,len(ts),flush=True)
if __name__=='__main__':main()
