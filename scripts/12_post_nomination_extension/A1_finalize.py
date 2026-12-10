"""Apply independent NCBI placement/QC after PLINK; preserve explicitly labelled assay-pair LD."""
from pathlib import Path
import pandas as pd, numpy as np
o=Path('results/locus'); cw=pd.read_csv(o/'TXNL1_variant_crosswalk.tsv',sep='\t')
db=pd.read_csv(o/'A1_dbSNP_placements.tsv',sep='\t')
flags={}
for i,r in cw.iterrows():
    d=db.loc[db.rsid==r.rsid];v=d[d.build=='GRCh38'];v37=d[d.build=='GRCh37']
    exact=(len(v)==1 and len(v37)==1 and v.iloc[0].status=='OK' and v37.iloc[0].status=='OK'
           and int(v.iloc[0].position_1based)==r.position38 and int(v37.iloc[0].position_1based)==r.position37
           and r.REF==v.iloc[0].ref and r.ALT in v.iloc[0].non_reference_alleles.split(';'))
    n=int(v.iloc[0].nsnp_alleles) if len(v)==1 else None
    flags[r.rsid]='unique_biallelic' if exact and n==2 else ('multi_ALT_locus_specific_pair_matched' if exact else 'dbSNP_mapping_unavailable_or_conflicting')
    cw.loc[i,'dbSNP157_qc']=flags[r.rsid];cw.loc[i,'dbSNP157_all_ALTs']=v.iloc[0].non_reference_alleles if len(v)==1 else None
    if flags[r.rsid]!='unique_biallelic':
        cw.loc[i,'alignment']='dosage applies only to explicitly reported REF/ALT; strict signed cross-study comparison excluded'
        if pd.notna(r.external_study):
            cw.loc[i,'external_beta_on_FinnGen_ALT']=np.nan
            cw.loc[i,'external_alignment']='strict orientation excluded for multi-ALT or unresolved public rsID; see original effect/pair and placement table'
cw.to_csv(o/'TXNL1_variant_crosswalk.tsv',sep='\t',index=False,na_rep='NA')
ld=pd.read_csv(o/'TXNL1_pairwise_LD.tsv',sep='\t')
ld['dbSNP157_pair_scope']=['strict biallelic' if all(flags.get(i)=='unique_biallelic' for i in (a,b)) else 'specific alleles in .bim only; not unrestricted rsID LD' for a,b in zip(ld.rsid1,ld.rsid2)]
ld.loc[ld.dbSNP157_pair_scope!='strict biallelic','r_FinnGen_ALT_dosages']=np.nan
ld.to_csv(o/'TXNL1_pairwise_LD.tsv',sep='\t',index=False,na_rep='NA')
print('Checked public assembles + exact allele pairs for',len(cw),'focal markers. Flagged:',{k:v for k,v in flags.items() if v!='unique_biallelic'})
assert cw.rsid.is_unique and not ld.duplicated(['reference','rsid1','rsid2']).any()
assert ld[ld.status=='measured'].r2.between(0,1).all() and len(ld)==3*len(cw)*(len(cw)-1)//2
