"""CELLECT continuous annotation (maximum overlapping gene ES, ±100kb), official CELLECT ldsc fork.
Vectorized interval assignment avoids ten full, per-type Python BEDTools re-parses per chromosome.
"""
import os,sys,shlex,re,subprocess,gzip,time
import numpy as np,pandas as pd
from pathlib import Path
from statsmodels.stats.multitest import multipletests
from scipy.stats import norm
repo=Path('work/CELLECT');r=repo/'data/ldsc';b=r/'1000G_EUR_Phase3_plink';w=Path('work/sl');w.mkdir(exist_ok=True);o=Path('outputs')
py='@CONDA_ROOT@/envs/ldsc/bin/python2.7';ld=str(repo/'ldsc/ldsc.py')
def invoke(args,log):
 with open('logs/'+log,'w') as f:f.write(shlex.join([str(x) for x in args])+'\n');f.flush();subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
def real(p):
 assert Path(p).exists(),str(p)
 with open(p,'rb') as f:assert not f.read(50).startswith(b'version https://git-lfs'),str(p)
def genes():
 co=repo/'data/shared/gene_coordinates.GRCh37.ensembl_v91.txt';real(co)
 ann=pd.read_csv(co,sep=r'\s+',header=None,names=['id','chr','start','end','strand','symbol'],dtype={'chr':str})
 pairs=ann[['id','symbol']].drop_duplicates();pairs=pairs[~pairs.id.duplicated(False)&~pairs.symbol.duplicated(False)]
 z=pd.read_csv('work/cellex_equal_donor.tsv.gz',sep='\t',index_col=0)
 assert len(z.columns)==9
 cols=pd.DataFrame({'type':z.columns,'code':['T%02d'%i for i in range(1,10)]});cols.to_csv(o/'cellect_subtype_key.tsv',sep='\t',index=False)
 z.columns=cols.code;z.index.name='symbol';z=z.merge(pairs.set_index('symbol'),left_index=True,right_index=True,how='inner')
 z['AllGenes']=1.;out=ann.merge(z.drop(columns=[],errors='ignore').reset_index(drop=True),on='id',validate='m:1');return out,list(cols.code)+['AllGenes']
def run_chr(chromosomes):
 a,cols=genes();diagnostics=[]
 for c in chromosomes:
    pref=w/f'all.{c}';x=a[a.chr==str(c)];bfile=b/f'1000G.EUR.QC.{c}';real(str(bfile)+'.bim');real(str(bfile)+'.bed');real(r/'print_snps.txt')
    snps=pd.read_csv(str(bfile)+'.bim',sep=r'\s+',header=None,usecols=[1,3],names=['rsid','bp']);bp=snps.bp.to_numpy();assert np.all(np.diff(bp)>=0)
    z=np.zeros((len(bp),len(cols)),np.float32)
    starts=np.maximum(0,x.start.to_numpy()-100000);ends=x.end.to_numpy()+100000
    # CELLECT uses BEDTools zero-width SNP positions and drop_duplicates(keep='first').
    # At a boundary shared with ANY preceding protein-coding segment the left interval wins.
    co=pd.read_csv(repo/'data/shared/gene_coordinates.GRCh37.ensembl_v91.txt',sep=r'\s+',header=None,dtype={1:str})
    cc=co[co[1]==str(c)].sort_values(2);A=np.maximum(0,cc[2].values-100000);B=np.maximum.accumulate(cc[3].values+100000)
    before=np.searchsorted(A,starts,side='left')-1;left_covered=(before>=0)&(B[np.maximum(before,0)]>=starts)
    left=np.where(left_covered,np.searchsorted(bp,starts,'right'),np.searchsorted(bp,starts,'left'))
    for l,h,val in zip(left,np.searchsorted(bp,ends,'right'),x[cols].to_numpy(np.float32)):np.maximum(z[l:h],val,out=z[l:h])
    edgefile=w/'official_endpoint_values.tsv'
    if edgefile.exists():
       edge=pd.read_csv(edgefile,sep='\t');ee=edge[edge.chr==c].drop_duplicates('bp').set_index('bp')
       ind=np.where(np.isin(bp,ee.index))[0]
       if len(ind):z[ind]=ee.loc[bp[ind],cols].to_numpy(dtype=np.float32)
    d=pd.DataFrame(z,columns=cols)
    d.to_csv(str(pref)+'.annot.gz',sep='\t',index=False,float_format='%.7g',compression={'method':'gzip','compresslevel':1})
    rr=d.astype('float64');ss=rr.sum();ct=rr.T.dot(rr);np.savez(w/f'corr_{c}.npz',n=len(d),s=ss.values,cp=ct.values)
    membership=(z[:,-1]>0).sum();diag=dict(chrom=c,genes=len(x),full_reference_snps=len(d),in_allgenes_window=membership,boundary_rule='BEDTools left segment wins')
    invoke([py,ld,'--l2','--bfile',str(bfile),'--ld-wind-cm','1','--annot',str(pref)+'.annot.gz','--thin-annot','--out',str(pref),'--print-snps',str(r/'print_snps.txt')],f'sldsc_{c:02}.log')
    ldfile=pd.read_csv(str(pref)+'.l2.ldscore.gz',sep=r'\s+');diag['regression_ldscore_rows']=len(ldfile);diagnostics.append(diag)
    # Split once; no change to scores or M; allows per-type + all-genes + baseline regression.
    M=[np.loadtxt(str(pref)+s,ndmin=1) for s in ['.l2.M','.l2.M_5_50']]
    for i,col in enumerate(cols):
        stack=w/f'{col}.{c}';f=ldfile.iloc[:,[0,1,2,3+i]].copy()
        f.to_csv(str(stack)+'.l2.ldscore.gz',sep='\t',index=False,compression={'method':'gzip','compresslevel':1})
        for arr,s in zip(M,['.l2.M','.l2.M_5_50']):np.savetxt(str(stack)+s,[arr[i]],fmt='%.14g')
    pd.DataFrame([diag]).to_csv(w/f'chrom_{c}.tsv',sep='\t',index=False);print('SCORES_OK',diag,flush=True)
def regress():
 a,cols=genes();diag=pd.concat([pd.read_csv(w/f'chrom_{i}.tsv',sep='\t') for i in range(1,23)]);diag.to_csv(o/'cellect_SNP_universe.tsv',sep='\t',index=False)
 mats=[np.load(w/f'corr_{i}.npz') for i in range(1,23)];n=sum(int(x['n']) for x in mats);ss=sum(x['s'] for x in mats);cp=sum(x['cp'] for x in mats);v=(cp-np.outer(ss,ss)/n)/(n-1);cor=v/np.sqrt(np.outer(np.diag(v),np.diag(v)));pd.DataFrame(cor,index=cols,columns=cols).to_csv(o/'annotation_correlation.tsv',sep='\t')
 base=r/'baseline_v1.1_thin_annot/baseline.';weights=r/'1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.'
 for c in range(1,23):
    for suffix in ('l2.ldscore.gz','l2.M_5_50'):real(str(base)+f'{c}.'+suffix)
    real(str(weights)+f'{c}.l2.ldscore.gz')
 ldcts=w/'annotations.ldcts';ldcts.write_text('\n'.join(f'{col}\t{w}/{col}.,{w}/AllGenes.' for col in cols[:-1])+'\n')
 suffix=str(w/'strict');invoke([py,ld,'--h2-cts','../../work/gwas/M13_SCIATICA.sumstats.gz','--ref-ld-chr',str(base),'--w-ld-chr',str(weights),'--ref-ld-chr-cts',str(ldcts),'--n-blocks','200','--out',suffix], 'sldsc_regression.log')
 df=pd.read_csv(suffix+'.cell_type_results.txt',sep=r'\s+');types=pd.read_csv(o/'cellect_subtype_key.tsv',sep='\t');df=df.merge(types,left_on='Name',right_on='code');assert len(df)==9
 df['BH']=multipletests(df.Coefficient_P_value,method='fdr_bh')[1];df.to_csv(o/'cellect_ldsc_all_types.tsv',sep='\t',index=False)
if __name__=='__main__':
 if sys.argv[1]=='regress':regress()
 else:run_chr([int(x) for x in sys.argv[1:]])
