"""Model selection uses official unfiltered cNMF K-selection stats; consensus uses the locked density filter."""
import warnings;warnings.filterwarnings('ignore',category=FutureWarning)
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad
from scipy import sparse
from scipy.optimize import linear_sum_assignment,nnls
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
from scipy.stats import t as tdist
from cnmf import cNMF
from cnmf.cnmf import load_df_from_npz
import sys,hashlib
o=Path('outputs');w=Path('work');p=cNMF(output_dir=str(w/'cnmf'),name='adult')
def select():
 s=[]
 for k in [10,15,20,25,30]:
    q=p.consensus(k,skip_density_and_return_after_stats=True,show_clustering=False,build_ref=False)['stats'].to_dict();q['n_initializations']=50;q['final_density_threshold']=.1;q['consensus_exists']=Path(p.paths['consensus_usages__txt']%(k,'0_1')).exists();s.append(q)
 df=pd.DataFrame(s);bound=1.10*df.prediction_error.min();df['within_error_band']=df.prediction_error<=bound;sel=int(df[df.within_error_band].sort_values(['silhouette','k'],ascending=[False,True]).k.iloc[0]);df['selected']=df.k==sel;df.to_csv(o/'cnmf_k_selection.tsv',sep='\t',index=False);return sel
def main(k):
 U,S,T,top=p.load_results(k,0.1);S.index.name='symbol';S.to_csv(w/'program_gene_weights.tsv.gz',sep='\t');T.to_csv(w/'program_TPM_weights.tsv.gz',sep='\t')
 A=ad.read_h5ad(w/'log.h5ad');m=A.obs.loc[U.index];x=A[U.index,['TXNL1']].X.toarray().ravel();depth=np.log1p(m.reads.to_numpy());design=pd.get_dummies(m[['donor','type']].astype(str),drop_first=True,dtype=float)
 D=np.c_[np.ones(len(m)),depth,design];rank=np.linalg.matrix_rank(D);dof=len(m)-rank-1
 cell=pd.read_csv(o/'scdrs_cell_scores.tsv.gz',sep='\t');scores={'TXNL1_logCP10K':x}
 coverage=pd.read_csv(o/'gene_set_coverage.tsv',sep='\t');assert coverage.loc[coverage.branch=='minus_chr18','TXNL1_in_scores'].tolist()==[False], 'chr18 exclusion failed self-containment audit'
 for br in ['primary','minus_TXNL1','minus_chr18']:scores['scdrs_'+br]=cell[cell.branch==br].set_index('cell').loc[U.index,'norm_score'].to_numpy()
 def residual(y):return y-D@np.linalg.lstsq(D,y,rcond=None)[0]
 out=[];qcs=[];ann=[];R=residual(U.to_numpy())
 for c in U:
    y=U[c];Tdon=y.groupby(m.donor,observed=True).mean();Ty=y.groupby(m.type,observed=True).mean();rho=spearmanr(y,depth).statistic
    for d in m.donor.unique():
       mask=m.donor==d;qcs.append([c,d,sum(mask),y[mask].mean(),y[mask].median(),spearmanr(y[mask],depth[mask]).statistic])
    drive=(np.sum([sum(m.donor==d)*(u-y.mean())**2 for d,u in Tdon.items()])/np.sum((y-y.mean())**2))
    ann.append(dict(program=c,top20_genes=';'.join(top[c].head(20)),highest_mean_subtype=Ty.idxmax(),top_donor=Tdon.idxmax(),donor_eta2=drive,depth_rho=rho,TXNL1_weight=S.at['TXNL1',c],TXNL1_rank=int(S[c].rank(ascending=False,method='min')['TXNL1']),annotation_scope='top ranked genes; observable subtype/donor/depth context; no pathway inference'))
 for name,y in scores.items():
    Y=residual(y);part=(Y@R)/(np.sqrt(Y@Y)*np.sqrt((R**2).sum(axis=0)));pp=2*tdist.sf(np.abs(part)*np.sqrt(dof/(1-part**2)),dof);bh=multipletests(pp,method='fdr_bh')[1]
    for c,r,p_,q in zip(U,part,pp,bh):out.append([c,name,r,p_,q,len(m),m.donor.nunique(),rank,dof,'conditional cell-level exploratory; not independent-donor inference'])
 pd.DataFrame(out,columns=['program','outcome','partial_r','p_cell_model','BH_within_outcome','cells','donors','design_rank','df','scope']).to_csv(o/'program_endpoint_associations.tsv',sep='\t',index=False)
 pd.DataFrame(qcs,columns=['program','donor','cells','mean_usage','median_usage','depth_rho']).to_csv(o/'donor_program_qc.tsv',sep='\t',index=False)
 pd.DataFrame(ann).to_csv(o/'program_annotation_all.tsv',sep='\t',index=False)
 U.to_csv(w/'cnmf_usages.tsv.gz',sep='\t');print('K',k,len(U),S.shape,flush=True)
if __name__=='__main__':
 k=select() if not (o/'cnmf_k_selection.tsv').exists() else int(pd.read_csv(o/'cnmf_k_selection.tsv',sep='\t').query('selected').k.iloc[0])
 main(k)
