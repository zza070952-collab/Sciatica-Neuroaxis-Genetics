"""Build typed payloads for the computational supplement from frozen sources. No GWAS refits."""
from pathlib import Path
import argparse,hashlib,re,json,csv,math
import pandas as pd
import openpyxl
HERE=Path(__file__).resolve(); OUT=HERE.parents[2]; BASE=OUT.parent; R=BASE/'revision_multimethod_20261210'
T=BASE/'tmp'/'final_noWB_supp';T.mkdir(parents=True,exist_ok=True)
for p in ['journal_upload','source_data','writing_handoff','audit']: (OUT/p).mkdir(exist_ok=True,parents=True)
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def wf(p,x): p.write_text(json.dumps(x,ensure_ascii=False,allow_nan=False),encoding='utf8')
def sv(x):
 if x is None or (isinstance(x,float) and not math.isfinite(x)):return None
 if not isinstance(x,str):return x
 if x.startswith('results/phase2/01_gwas_qc_rescue/') and x.endswith('.gent_qc.tsv.gz'):
  return 'Archived DF13 endpoint-derived QC parent ('+('strict sciatica' if 'SCIATICA_' in x else 'lumbar disc prolapse')+')'
 if re.search(r'/home/|/mnt/DATA|[A-Za-z]:[\\/]',x):
  x=re.sub(r'(?:/home/|/mnt/DATA/|[A-Za-z]:[\\/])[^\s;,|]+',lambda m: re.split(r'[\\/]',m[0])[-1],x)
 return x
def tr(x):
 if isinstance(x,str):
  x=re.sub(r'\bS(11|12|13)\b',lambda m:f'S{int(m[1])-1}',x)
  x=x.replace('LDH is a structural reference from the same release with shared controls.', 'Lumbar disc prolapse is a related same-release phenotype with shared controls.').replace('structural reference','disc-disease comparator').replace('structural comparator','disc-disease comparator')
 return sv(x)
groups={}; idx=[]
def block(sheet,label,num,src,note,stat,panel,columns,rows):
 rows=[[sv(y) for y in v] for v in rows]; idx.append([num,sheet,label,src,len(rows),note,stat,panel])
 groups.setdefault(sheet,[]).append({'num':num,'label':label,'src':src,'note':note,'stat':stat,'panel':panel,'columns':list(columns),'rows':rows})
def load(name):
 mod,key=name.split('/',1);folder=R/mod/'review'
 if mod=='new':return pd.read_csv(OUT/'source_data'/'figure_inputs'/key,sep='\t')
 p=folder/key
 if not p.exists():p=folder/'results'/key
 return pd.read_csv(p,sep='\t',low_memory=False)
def wb(args):
 p=Path(args.book)
 assert digest(p)=='ee4caf1c93e80f0dc64f701e60f84c2a40384adaa2103785ff9db1d8702d2547'
 old=openpyxl.load_workbook(p,data_only=False);natives=[]
 names=['S1–3 Cohorts GWAS LDSC','S4–5 MAGMA and TWAS','S6–7 Coloc and space','S8–9 Cells and candidates','S10 Regional markers','S11 Allelic effects','S12 DRG properties']
 m=[0,0,0,1,1,2,2,3,3,4,5,6];figs=['1, 2','2','2','3','4','4','5','6','1, 6','4, S17','4, S17','6, S18']
 for k,s in enumerate(old):
  n=k+1;sh=names[m[k]];raw=[[tr(v) for v in row] for row in s.values]
  section=[r[0] for r in raw[:4]]
  # Existing workbook has stacked reader tables. Rows with only the section heading precede each field row.
  heads=[j for j in range(5,len(raw)-1) if raw[j][0] and sum(v is not None for v in raw[j])==1 and sum(v is not None for v in raw[j+1])>=2]
  assert heads and len(heads)>=len(s.tables),(s.title,heads)
  for a,b in zip(heads,heads[1:]+[len(raw)]):
   cols=list(raw[a+1]); width=max([i+1 for i,x in enumerate(cols) if x is not None]);cols=cols[:width]
   body=[r for r in raw[a+2:b] if any(v is not None for v in r)]
   assert all(all(x is None for x in r[width:]) for r in body),(s.title,a)
   assert all(isinstance(x,str) for x in cols),(s.title,a,cols)
   block(sh,raw[a][0],f'S{n}',f'Frozen Table S{n} (this numbering)',section[2],section[3],figs[k],cols,[r[:width] for r in body])
   natives.append((n,a+2,len(body),width))
  for j,r in enumerate(raw[5:],start=5):
   if any(v is not None for v in r):assert any(a<=j<b for a,b in zip(heads,heads[1:]+[len(raw)])),(k,j)
 S={
 'S13 External and rank':('S13','2, S9, S19','UK Biobank releases overlap; same-person releases are not replications. PoPS and post-nomination sensitivity use the discovery GWAS.'),
 'S14 Regional FOCUS':('S14','4, S20','GRCh37 chr18:52–55.5 Mb; five GTEx contexts. Model PIPs are marginal; native 90% set flags are retained.'),
 'S15 Regulatory competition':('S15','4, S20','GWAS and eQTL data matched within context. FIN is nested within EUR. Unavailable or weak instruments are not negative signed effects.'),
 'S16 Human DRG atlases':('S16','6, S21','GSE249746 contains deep single-soma RNA-seq from three adult donors. GSE201586 provides an independent tissue reference, not an independent GWAS.'),
 'S17 Rat DRG contrasts':('S17','7, S22','Separate disease, tissue and day contrasts; same pools for original and reprocessed GSE145222.'),
 'S18 GO biological process':('S18','7, S22','All tested native-rat GO BP terms per contrast. Leading-edge values are rat Entrez identifiers.'),
 'S19 Reactome':('S19','7, S22','All tested native-rat Reactome pathways per contrast. Leading-edge values are rat Entrez identifiers.')}
 def add(key,l,f,method,df=None):
  sh=next(x for x in S if x.startswith(key+' '));num,panel,note=S[sh];x=load(f) if df is None else df
  cols=[c for c in x if not any(e in c.lower() for e in ('sha256','crosswalk_hash','affects_core_claim')) and c not in ['module','exitcode','source','type_of_run']]
  if 'Unnamed: 0' in cols:x=x.rename(columns={'Unnamed: 0':'row_model'});cols=[c if c!='Unnamed: 0' else 'row_model' for c in cols]
  block(sh,l,num,f.split('/')[-1],note,method,panel,cols,x[cols].astype(object).where(x[cols].notna(),None).values.tolist())
 for key,f,l,stat in [
 ('S13','core/HM3_template_vs_observed.tsv','Historic HapMap3 template versus finite data','Counts of template rows, observed Z and reported N; the complete template is not a count of finite GWAS Z values.'),
 ('S13','core/HM3_reconstruction_reconciliation.tsv','HapMap3 signed-Z reconstruction','Reconciled finite effects at archived three-decimal precision, not the historical preprocessing software.'),
 ('S13','core/spatial_donor_reconciliation.tsv','Official corrected spatial donor mapping','20 matched sections; metadata and formal donor IDs checked against the 2026 correction, including patient 15.'),
 ('S13','external/external_sentinels.tsv','All fixed external markers','Signed effects, SE and 95% CI; Holm across six markers within release.'),
 ('S13','external/candidate_gene_replication.tsv','Nominated gene tests','MAGMA P and gene-level corrections in each UKB release.'),
 ('S13','external/external_FUSION_all_regional_models.tsv','External regional TWAS','FUSION Z, P, BH and Holm within regional-model family.'),
 ('S13','external/pops_frozen_candidates.tsv','Frozen candidates in genome-wide PoPS','Scores and rank among 18,383 estimable genes.'),
 ('S13','external/pops_chr18_competitors.tsv','All regional PoPS contracts','Regional rank only among genes with scores.'),
 ('S13','core/candidate_rank_sensitivity.tsv','All 20 genes in six post-nomination scenarios','Midranks among estimable genes; missing domains are not zero.'),
 ('S13','core/rank_source_metrics.tsv','Observed inputs to exploratory ranks','Metric coverage and values used before within-scenario ranking.'),
 ('S14','external/model_coverage.tsv','All 240 gene by tissue contracts','Available predictions, SNP overlap and weight-energy coverage.'),
 ('S14','external/focus_all_models.tsv','All 18 model posteriors and null model','FOCUS native TWAS Z, model PIP and 90% credible-set indicator.'),
 ('S14','external/regional_model_correlation.tsv','Predicted-expression correlations','Signed correlation among the 18 retained models.'),
 ('S15','cis/regional_gene_coordinates.tsv','Regional gene universe','48 regional genes; positions and stable identifiers.'),
 ('S15','cis/regional_gene_context_complete.tsv','All regional gene-context contracts and priors','ABF PP0–PP4 for each usable full-cis context, including failures and three p12 priors.'),
 ('S15','cis/susie_signal_pairs.tsv','All reported SuSiE pairs','Pair-specific H0–H4, component IDs and signed-LD reference; p12 as recorded.'),
 ('S15','cis/ld_harmonization_audit.tsv','LD and allele matching','Allele harmonization, signed matrix diagnostics and fitted component counts.'),
 ('S15','cis/credible_sets_all.tsv','All credible-set membership records','Within-component alpha and marginal PIP are distinct quantities.'),
 ('S15','cis/drg_coloc.tsv','Public adult DRG direction-free ABF','Posteriors per overlap and prior. No signed inference without counted allele.'),
 ('S15','cis/drg_instrument_eligibility.tsv','Human DRG instrumental eligibility','All retained probe and instrument gates; not-estimated differs from no association.'),
 ('S15','cis/instrument_eligibility.tsv','Regional full-cis instrument eligibility','Strong full-cis lead, exact GWAS/LD availability and status in the public tissue contexts.'),
 ('S15','cis/smr_heidi_all_eligible.tsv','All eligible regional SMR tests','Three formal tissue-specific estimates following the instrument gate. No signed TXNL1 estimate.'),
 ('S16','atlas/subtype_eligibility.tsv','Fine-subtype donor coverage','Primary minimum ten cells in each of three donors; relaxed sensitivity minimum five.'),
 ('S16','atlas/gene_set_coverage.tsv','Fine atlas gene-set coverage','Numbers requested, measurable, retained cells and distinct donors for each score refit.'),
 ('S16','atlas/backup_scdrs/gene_set_coverage.tsv','Adult broad atlas gene-set coverage','Matched coverage for independent tissue reference using the same strict-sciatica GWAS.'),
 ('S16','atlas/scdrs_group_results.tsv','Fine-subtype scDRS','All six branches; empirical association and heterogeneity BH separately within eligible class families.'),
 ('S16','atlas/scdrs_donor_sensitivity.tsv','Fine-subtype score by donor','Mean, median and SD of cell scores within each donor by subtype and branch.'),
 ('S16','atlas/backup_scdrs/scdrs_group_results.tsv','Adult broad-class scDRS','Primary association and heterogeneity BH over eight eligible classes; adipocytes descriptive.'),
 ('S16','atlas/magma_type_primary.tsv','Conditional MAGMA, primary','One-sided conditional gene-property P and BH (nine hypotheses).'),
 ('S16','atlas/magma_type_ge5.tsv','Conditional MAGMA, relaxed coverage','Sensitivity at five cells per donor.'),
 ('S16','atlas/magma_type_lodo.tsv','Conditional MAGMA, donor omission','Conditional estimates and availability by omitted donor.'),
 ('S16','atlas/backup_magma/magma_broad_by_age_eligibility.tsv','Broad-class MAGMA age sensitivity','Adult-only primary and two separate sensitivity branches.'),
 ('S16','atlas/cellect_ldsc_all_types.tsv','CELLECT baseline v1.1','One-sided coefficient P, nine-subtype BH, 200-block jackknife SE.'),
 ('S16','atlas/cellect_sensitivity_baselineLD22.tsv','CELLECT baseline-LD v2.2','Same subtype family and corresponding re-estimated coefficients.'),
 ('S17','core/sample_unit_audit.tsv','Biological units for each contrast','Pools or independent libraries defined within contrast.'),
 ('S17','core/Txnl1_all_contrasts.tsv','All Txnl1 contrasts','limma, edgeR QL and DESeq2 separated. BH across eligible array features or genes. No estimated Wald CI for edgeR QL.'),
 ('S17','new/pool_values.tsv','Nine measured CCD array pools','RMA intensities from original CEL and author SST-RMA are on separate scales.'),
 ('S17','core/limma_leave_one_pool.tsv','Leave-one-pool-out, author SST-RMA','Moderated limma SE, CI, P and array-wide BH within each omission.'),
 ('S17','core/CEL_RMA_LOO.tsv','Leave-one-pool-out, raw CEL RMA','Moderated limma SE, CI, P and array-wide BH within each omission.'),
 ('S17','core/GSEA_family_summary.tsv','All GSEA testing families','Tested sets and BH results separately within contrast and library.')]:
  add(key,l,f,stat)
 cell=load('atlas/cell_qc.tsv');cell=cell[cell.kept==True].copy(); cell['detected']=cell.TXNL1_reads>0
 cell['log1p_cp10k']=(cell.TXNL1_reads/cell.reads*10000).map(math.log1p)
 ex=cell.groupby(['donor','type']).agg(cells=('detected','size'),positive=('detected','sum'),fraction_detected=('detected','mean'),mean_log1p_per_10k_reads=('log1p_cp10k','mean')).reset_index()
 add('S16','TXNL1 measured in retained somata by donor and subtype','atlas/cell_qc.tsv','Observed read counts; nonzero reads per soma, including zeros in mean.',ex)
 gs=load('core/GSEA_all_sets.tsv.gz'); assert len(gs)==61333 and len(gs.groupby(['family','contrast']))==22
 for fam,n in [('GO_BP','S18'),('Reactome','S19')]:
  part=gs[gs.family==fam].copy();part['leadingEdge']=part.leadingEdge.astype('string')
  add(n,f'{fam}: all tested sets and leading edges','core/GSEA_all_sets.tsv.gz','fgseaMultilevel; NES, nominal P and BH within contrast and library.',part)
 hits=load('new/GSEA_rank_hits.tsv');add('S17','Ranked rat genes and membership for displayed curves','new/GSEA_rank_hits.tsv','CCD CEL ranking for two GO terms; Entrez identification.',hits)
 idx.insert(0,['Index','Index','Contents and units','Frozen discovery and post-nomination results',len(idx),'Blank cells indicate unknown, not estimated or not applicable; never imputed as zero.','FDR method/family is stated for each block. Logical TRUE/FALSE denotes source indicators.','1–8'])
 wf(T/'payload.json',{'groups':groups,'index':idx})
 with (OUT/'writing_handoff'/'Supplementary_table_index.tsv').open('w',encoding='utf8',newline='') as o:
  wr=csv.writer(o,delimiter='\t');wr.writerow(['table','sheet','subtable','source','rows','unit_or_scope','statistic_and_family','figures']);wr.writerows(idx)
 print('Worksheet payload; sections, rows, original retained blocks:',len(idx),sum(len(b['rows']) for g in groups.values() for b in g),len(natives))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--book',required=True);wb(ap.parse_args())
