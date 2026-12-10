"""Independent reconstruction audit, not the lost original HM3 producer."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from scipy.special import ndtri
C=Path(__file__).resolve().parent;P=C.parents[1];O=C/'M00'
def rd(p,**kw):return pd.read_csv(p,sep='\t',**kw)
refp=P/'raw/ld/ldsc_eur_w_ld_chr/w_hm3.snplist';ref=rd(refp).drop_duplicates().set_index('SNP')
rows=[]
for name,ep in [('SCIATICA','SCIATICA'),('LDH','LUMBAR_PROLAPSE')]:
 parent=P/f'results/phase2/01_gwas_qc_rescue/{name}_R13.gent_qc.tsv.gz';oldp=P/f'work/gwas/M13_{ep}.sumstats.gz';old=rd(oldp).set_index('SNP')
 obs=[];dup_old=int(old.index.duplicated().sum());assert not dup_old
 for x in rd(parent,usecols=['rsid','effect_allele','ref','z','p'],chunksize=350000):
  x=x[x.rsid.isin(ref.index)].set_index('rsid');obs.append(x)
 n=pd.concat(obs);dup=n.index.duplicated(keep=False);ndup=int(dup.sum());n=n[~dup];den=len(n);v=n.join(old,how='inner')
 direct=(v.effect_allele==v.A1)&(v.ref==v.A2);rev=(v.effect_allele==v.A2)&(v.ref==v.A1);sg=np.select([direct,rev],[1,-1],default=np.nan)
 z1=v.z*sg;z2=-ndtri(v.p/2)*np.sign(v.z)*sg
 for typ,z in [('beta_over_se',z1),('two_sided_p_to_signed_Z',z2)]:
  ok=np.isfinite(z)&v.Z.notna();delta=(z[ok]-v.Z[ok]).abs()
  rows.append(dict(trait=name,reconstructed_z_type=typ,HM3_reference_n=len(ref),release_QC_membership_n=den,duplicates_excluded_rows=ndup,archived_n=len(old),old_missing_in_reconstruction=len(old.index.difference(n.index)),reconstruction_extra_to_old=len(n.index.difference(old.index)),overlap_n=len(v),direct=int(direct.sum()),swap=int(rev.sum()),not_biallelic_match=int((~direct&~rev).sum()),finite_z_n=int(ok.sum()),abs_delta_median=delta.median(),abs_delta_p99=delta.quantile(.99),abs_delta_max=delta.max(),within_archived_rounding_0p00051=int((delta<=.00051).sum()),archived_N_values=';'.join(str(y) for y in old.N.unique()),parent=str(parent.relative_to(P)),historic_role='new_reconstruction_not_original_producer'))
 pd.DataFrame(rows).to_csv(O/'HM3_reconstruction_reconciliation.tsv',index=False,sep='\t')
 print(name,'complete',len(v),flush=True)
