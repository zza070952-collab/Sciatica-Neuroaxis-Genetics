#!/usr/bin/env python3
"""Manifest every numerical input and independently compare the regional GWAS with its QC parent."""
import hashlib,csv,gzip,sys,math
from pathlib import Path
root,ext=map(Path,sys.argv[1:]);root=root.resolve();ext=ext.resolve()
def tab(p):
    op=gzip.open if str(p).endswith('.gz') else open
    with op(p,'rt') as f: yield from csv.DictReader(f,delimiter='\t')
def write(p,rows):
    rows=list(rows)
    with p.open('w') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
paths=[]
def add(p,role):
    p=Path(p)
    if not p.is_absolute():p=root/p
    paths.append((p,role))
col=root/'results/phase3_final/06_coloc'; tw=root/'results/phase3_final/05_twas'
for f in ('coloc_input_inventory.tsv','coloc_all.tsv','susie_coloc.tsv','susie_ld_manifest.tsv','coloc_environment_versions.txt'):add(col/f,'frozen analysis')
inv=[r for r in tab(col/'coloc_input_inventory.tsv') if r['gene_symbol']=='TXNL1']
for r in inv:
    add(r['gwas_file'],'archived GWAS regional input');add(r['qtl_file'],'archived exact-gene all cis QTL input');add('work/phase3_final/coloc/harmonized/TXNL1__'+r['dataset_id']+'.tsv.gz','original aligned full cis')
for r in tab(col/'susie_ld_manifest.tsv'):
    if r['gene_symbol']=='TXNL1':
        for suf in ('.bim','.fam','.bed','.ld.gz','.log'):add(r['plink_prefix']+suf,'signed LD input or production log')
for f in ('twas_all_results.tsv','conditional_joint_results.tsv'):add(tw/f,'FUSION official results')
so=Path('work/software/phase3_twas')
for suff in ('.bed','.bim','.fam'): add(so/('LDREF/1000G.EUR.18'+suff),'FUSION chr18 EUR LD')
for tissue in ('Muscle_Skeletal','Nerve_Tibial','Brain_Spinal_cord_cervical_c-1','Whole_Blood','Cells_Cultured_fibroblasts'):
    add(so/'FUSION_WEIGHTS_EUR'/'extracted'/tissue/('GTExv8.EUR.'+tissue+'.pos'),'tested model manifest')
add(so/'FUSION_WEIGHTS_EUR/extracted/Muscle_Skeletal/GTExv8.EUR.Muscle_Skeletal/ENSG00000091164.12.wgt.RDat','TXNL1 skeletal muscle model')
add('work/phase3_final/gwas_formats/SCIATICA.fusion.sumstats.gz','LD-harmonized FUSION GWAS summary')
add(so/'fusion_twas/FUSION.assoc_test.R','original assoc test implementation')
add(so/'fusion_twas/utils/plink_utils.R','original FUSION A1 allele reader')
for f in ('fetch_phase3_coloc_inputs.py','index_phase3_coloc_eaf.sh','run_phase3_coloc_abf.R','prepare_phase3_susie_ld.py','run_phase3_susie_coloc.R','prepare_fusion_sumstats.sh','run_fusion_one.sh'):add('scripts/phase3_final/'+f,'historical provenance/read only')
parent=root/'results/phase2/01_gwas_qc_rescue/SCIATICA_R13.gent_qc.tsv.gz'; add(parent,'QC-passed full genome GWAS, not pilot result')
region=inv[0]['query_region'];chrom,span=region.split(':'); lo,hi=map(int,span.split('-'))
regional={ (r['rsid'],r['position'],r['ref'],r['effect_allele']):r for r in tab(root/inv[0]['gwas_file']) }
matched=0; mismatches=0;worst=0.;extra=0;matchedkeys=set()
with gzip.open(parent,'rt') as f:
    header=f.readline().rstrip().split('\t')
    for line in f:
        seg=line.rstrip().split('\t',3)
        if seg[1]!=chrom:continue
        if not lo<=int(seg[2])<=hi:continue
        r=dict(zip(header,line.rstrip().split('\t')))
        k=(r['rsid'],r['position'],r['ref'],r['effect_allele'])
        if k not in regional:extra+=1;continue
        matched+=1;matchedkeys.add(k)
        delta=max(abs(float(r[fld])-float(regional[k][fld])) for fld in ('z','beta','se','p','EAF'))
        worst=max(worst,delta);mismatches+=delta>1e-12
assert len(matchedkeys)==len(regional) and mismatches==0, (len(regional),matched,mismatches)
write(ext/'inputs_manifest/A2_gwas_parent_check.tsv',[dict(parent=str(parent.relative_to(root)),build='GRCh38',region=region,frozen_regional_rows=len(regional),matched_parent_keys=len(matchedkeys),extra_parent_rows_in_query_window=extra,max_abs_diff_z_beta_se_p_EAF=worst,source_release_file_status='Upstream licensed DF13 endpoint gz previously not retained; used verified production full-genome QC parent')])
records=[]
for p,role in dict.fromkeys(paths):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
    records.append(dict(path_relative_to_project=str(p.relative_to(root)),role=role,bytes=p.stat().st_size,sha256=h.hexdigest()))
write(ext/'inputs_manifest/A2_inputs.tsv',records)
