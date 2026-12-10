"""Build aggregate, finite inputs for S21/S22 from the locked result tables. No model is fitted."""
import argparse
from pathlib import Path
import pandas as pd

MARKERS = ['rs4608411','rs599550','rs596668','rs784256','rs579636','rs582183']
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--extension',type=Path,required=True)
    p.add_argument('--coverage',type=Path,required=True,help='archived Figure 4G G_context_coverage.tsv')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args(); out=a.out
    out.mkdir(exist_ok=True,parents=True)
    def take(area,n):
        return pd.read_csv(a.extension/'results'/area/(n+'.tsv'),sep='\t')
    def save(df,name):
        df.to_csv(out/(name+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.15g')
    loc=lambda n: take('locus',n)
    drg=lambda n: take('drg',n)
    r=loc('A1_region_definition');save(r[['build38_start','build38_end','n_gwas_variants','GWAS_regional_lead','regional_lead_p']],'S21_region')
    m=loc('TXNL1_variant_crosswalk').set_index('rsid').loc[MARKERS].reset_index()
    save(m[['rsid','position38','SCIATICA_p']],'S21_markers')
    l=loc('TXNL1_pairwise_LD')
    l=l[l.rsid1.isin(MARKERS)&l.rsid2.isin(MARKERS)&((l.rsid1=='rs582183')|(l.rsid2=='rs582183'))].copy()
    l['partner']=l.rsid1.where(l.rsid1!='rs582183',l.rsid2)
    assert len(l)==15
    save(l[['reference','n_reference_samples','rsid1','rsid2','partner','r2','status']],'S21_LD')
    g=loc('TXNL1_regional_gene_evidence');save(g[g.trait=='SCIATICA'][['gene_symbol','MAGMA_q','FUSION_top_q','coloc_status']],'S21_genes')
    c=loc('TXNL1_QTL_context_audit')
    sen=loc('TXNL1_QC_clean_ABF_sensitivity')[['dataset_id','n_removed','clean_PP4']]
    save(c[['dataset_id','context','qtl_nominal_N','n_common_ABF','abf_PP4','susie_status','susie_PP4']].merge(sen,validate='one_to_one'),'S21_QTL')
    t=loc('TXNL1_aligned_effects').query("dataset_id=='QTD000021' and rsid=='rs582183'").copy()
    cs=loc('TXNL1_credible_set_members')
    for side in ['GWAS','QTL']:
        cs1=cs[(cs.dataset_id=='QTD000021')&(cs.trait==side)]
        assert cs1.credible_set.nunique()==1 and len(cs1)==cs1.CS_size.iloc[0]
        t[side+'_cs_n']=len(cs1)
    assert len(t)==1 and (t.aligned_effect.iloc[0],t.aligned_other.iloc[0])==('T','C')
    save(t[['rsid','aligned_effect','aligned_other','gwas_beta','gwas_SE','qtl_aligned_beta','qtl_SE','GWAS_cs_n','QTL_cs_n','conditional_on_H4_SNP_PP','susie_gwas_marginal_PIP','susie_qtl_marginal_PIP']],'S21_shared')
    cover=pd.read_csv(a.coverage,sep='\t');assert len(cover)==5
    save(cover[['gene','tested','strong']],'S21_context_coverage')
    save(drg('DRG_class_eligibility'),'S22_eligibility')
    donors=drg('DRG_donor_celltype_counts');donors['donor']=donors.donor_key.str.replace(r'^GSE168243_(?:shared|unique)_donor_','',regex=True).str.replace('hDRG3_hDRG5','hDRG3/5',regex=False)
    save(donors[['donor','celltype','n_cells','include_donor_in_class','class_eligible']],'S22_counts')
    est=drg('DRG_MAGMA_gene_property_all');est=est[est.celltype.isin(['Mechanoreceptor','Nociceptor'])].copy()
    est['omitted_donor']=est.omitted_donor.str.replace(r'^GSE168243_(?:shared|unique)_donor_','',regex=True).str.replace('hDRG3_hDRG5','hDRG3/5',regex=False)
    est['analysis']=est.analysis.str.replace(r'^LODO_.*','LODO',regex=True)
    assert len(est)==16 and sum(est.status.str.startswith('NOT_ESTIMABLE'))==3
    save(est[['analysis','trait','celltype','omitted_donor','N_cells','N_donors','N_genes','beta','SE','P','BH_q','Bonferroni_P','status']],'S22_estimates')
    save(drg('DRG_gene_mapping_audit'),'S22_mapping')
    save(drg('DRG_covar_correlations'),'S22_profile_correlations')
    qa=drg('DRG_dataset_qc')
    totals=pd.DataFrame([{'QC_nuclei':qa.qc_nuclei.sum(),'preparations':qa.preparation.nunique(),'donors':qa.donor_key.nunique()}])
    save(totals,'S22_sample')
if __name__=='__main__': main()
