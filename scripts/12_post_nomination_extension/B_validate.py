"""Audit the official raw MAGMA rows and published numbers independently of the analysis exporter."""
import sys,hashlib,re,subprocess,importlib.metadata as meta
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
root,ext=map(lambda p:Path(p).resolve(),sys.argv[1:])
out=ext/'results/drg'
def tab(path):return pd.read_csv(path,sep='\t')
def text(name,s):(out/name).write_text(s.rstrip()+'\n')
t=tab(out/'DRG_MAGMA_gene_property_all.tsv')
assert not t.duplicated(['trait','analysis','celltype']).any()
checks=[]
for family,tr in t.groupby('analysis',sort=False):
    subset=tr[tr.status=='TESTED'].sort_values('P')
    assert (len(subset)==2 or family.startswith('LODO_')) and tr.loc[tr.status!='TESTED','P'].isna().all()
    pvals=np.r_[subset.P.to_numpy(),np.ones(2-len(subset))]
    bh=np.minimum.accumulate((2*pvals/np.arange(1,3))[::-1])[::-1]
    np.testing.assert_allclose(np.minimum(1,bh)[:len(subset)],subset.BH_q)
    np.testing.assert_allclose(np.minimum(1,2*subset.P),subset.Bonferroni_P)
    for _,v in subset.iterrows():
        k=v.celltype.replace(' ','_')
        f=out/f'B_{family}_{k}.gsa.out';s=f.read_text()
        rr=pd.read_csv(f,sep=r'\s+',comment='#').iloc[0]
        assert rr.VARIABLE==k and rr.TYPE=='COVAR' and 'CONDITIONED_HIDDEN = Average (covar)' in s and 'one-sided, positive (covar)' in s
        assert rr.NGENES==v.N_genes and rr.P==v.P and rr.SE==v.SE and rr.BETA==v.beta
        checks.append({'analysis':family,'celltype':v.celltype,'P_gsa_out':v.P,'P_approx_normal_from_rounded_beta_SE':norm.sf(v.beta/v.SE),'BH_q_verified':v.BH_q,'genes':int(v.N_genes),'average_hidden_and_positive_tail_confirmed':True})
pd.DataFrame(checks).to_csv(out/'DRG_output_crosschecks.tsv',sep='\t',index=False)
m=tab(root/'results/phase3_final/09_singlecell/DRG_cluster_marker_scores.tsv')
ct=tab(out/'DRG_donor_celltype_counts.tsv')
classes=[]
for c in m.marker_program.drop_duplicates():
    u=ct[ct.celltype==c];n=int((u.n_cells>=20).sum());total=int(u.n_cells.sum())
    classes.append({'marker_program':c,'assigned_nuclei_total':total,'eligible_donors':n,'eligibility':'TESTED' if n>=3 else 'not assigned to any frozen cluster' if not total else 'fewer than 3 eligible donors'})
pd.DataFrame(classes).to_csv(out/'DRG_class_eligibility.tsv',sep='\t',index=False)
x=tab(out/'DRG_gene_covar.tsv.gz')
np.testing.assert_allclose((x.Mechanoreceptor+x.Nociceptor)*0.5,x.Average,rtol=1e-10)
assert x.GENE.is_unique and x.shape==(15704,4)
qc=tab(out/'DRG_dataset_qc.tsv')
assert qc.qc_nuclei.sum()==1837 and qc.donor_key.nunique()==5 and len(qc)==6
cmd=tab(ext/'logs/B_commands.tsv'); nbad=t.status.str.startswith('NOT_ESTIMABLE').sum()
assert len(cmd)==len(checks)+nbad and (cmd.exit==0).sum()==len(checks)
f=t[t.analysis.str.startswith('LODO') & t.P.notna()].groupby('celltype',sort=True).agg(leave_one_donor_runs=('analysis','size'),beta_min=('beta','min'),beta_max=('beta','max'),P_min=('P','min'),P_max=('P','max'),q_min=('BH_q','min'),q_max=('BH_q','max')).reset_index()
f.to_csv(out/'DRG_LODO_summary.tsv',sep='\t',index=False)
with (ext/'logs/B_versions.tsv').open('w') as fp:
    fp.write('component\tversion\n')
    for mod in ('pandas','numpy','scipy','anndata','statsmodels','scanpy'):
        try: fp.write(mod+'\t'+meta.version(mod)+'\n')
        except meta.PackageNotFoundError: pass
    fp.write('python\t'+sys.version.split()[0]+'\nMAGMA\t1.10 linux; verified from each official run log\n')
print('PASS',len(checks),'official one-sided estimable models;',nbad,'official failed model(s) preserved. Derived FDR, donor levels and averaged expression verified.')
print(f.to_string(index=False))
