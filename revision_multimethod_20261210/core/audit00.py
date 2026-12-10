from pathlib import Path
import hashlib,sys,re
import pandas as pd
C=Path(__file__).resolve().parent;P=C.parents[1];O=C/'M00';O.mkdir(exist_ok=True);F=P/'results/phase3_final'
def tab(p):return pd.read_csv(p,sep='\t')
def save(d,n):d.to_csv(O/n,sep='\t',index=False,na_rep='NA')
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4<<20),b''):h.update(b)
 return h.hexdigest()
patterns=['01_gwas_qc/gwas_qc_summary.tsv','01_gwas_qc/hapmap3_intersection.tsv.gz','03_magma/gene_results.tsv','05_twas/twas_all_results.tsv','06_coloc/coloc_input_inventory.tsv','06_coloc/targeted_coloc_candidates_pre_qtl.tsv','06_coloc/susie_ld_manifest.tsv','07_genetic_candidates/provisional_genetic_candidates.tsv','08_gsmap/section_qc.tsv','09_singlecell/sample_manifest.tsv','09_singlecell/candidate_expression_by_celltype.tsv','09_singlecell/DRG_candidate_expression.tsv','09_singlecell/candidate_spatial_alignment.tsv','10_candidate_freeze/candidate_ranking.md','10_candidate_freeze/candidate_registry_final.tsv']
inputs=[F/p for p in patterns if (F/p).is_file()]
for root,pats in [('work',['*.genes.raw','*.genes.out','*annotated*.h5ad']),('results',['*frozen_anchors.tsv','*production_evidence.tsv','*donor*map*.tsv']),('raw',['*donor*map*.tsv'])]:
 for pat in pats:inputs.extend((P/root).rglob(pat))
rows=[]
for p in dict.fromkeys(inputs):
 if not p.is_file() or 'superseded' in str(p):continue
 sha=digest(p);s=Path(str(p)+'.sha256');old=s.read_text().split()[0] if s.exists() else None
 rows.append([str(p.relative_to(P)),p.stat().st_size,sha,old,'MATCH' if sha==old else ('NO_SIDECAR' if not old else 'DIFFERENT')])
d=pd.DataFrame(rows,columns=['source_file','bytes','sha256','production_sidecar','comparison'])
if 'after' in sys.argv:
 z=tab(O/'original_before.tsv').merge(d,on='source_file',how='outer',suffixes=('_before','_after'));z['unchanged']=z.sha256_before==z.sha256_after;save(z,'protected_input_comparison.tsv');sys.exit(0 if z.unchanged.all() else 3)
if not (O/'original_before.tsv').exists():save(d,'original_before.tsv')
pool=tab(F/'06_coloc/targeted_coloc_candidates_pre_qtl.tsv').rename(columns={'gene_symbol':'gene'});assert len(pool)==20 and pool.gene.is_unique
g=tab(F/'07_genetic_candidates/provisional_genetic_candidates.tsv').set_index('gene').reindex(pool.gene)
s=tab(F/'09_singlecell/candidate_spatial_alignment.tsv')
def cell(file):
 d=tab(F/'09_singlecell'/file);d['donor']=d.donor.replace({'hDRG5':'hDRG3'});d['detected']=d.n_cells*d.fraction_expressing
 a=d.groupby(['gene','donor','cell_type'])[['n_cells','detected']].sum();return a.detected.div(a.n_cells).groupby(['gene','donor']).mean().groupby('gene').mean()
raw=pd.DataFrame(index=g.index);raw['magma_q']=g.SCIATICA_MAGMA_FDR;raw['regulation']=g.coloc_max_PP4;raw['spatial']=s[s.trait.str.upper()=='SCIATICA'].groupby('gene').spearman_rho.median()
raw['spinal_detection']=cell('candidate_expression_by_celltype.tsv');raw['DRG_detection']=cell('DRG_candidate_expression.tsv');raw['cell']=raw[['spinal_detection','DRG_detection']].mean(axis=1,skipna=False);save(raw.reset_index(),'rank_source_metrics.tsv')
dom=pd.DataFrame({'genetics':-raw.magma_q,'regulation':raw.regulation,'spatial':raw.spatial,'cell':raw.cell});use=[c for c in dom if c!='cell' or dom[c].notna().all()];per=dom.rank(method='average',pct=True);rows=[]
for name,active in [('equal',use)]+[('omit_'+c,[u for u in use if u!=c]) for c in dom]+[('double_genetics',use)]:
 weights=pd.Series([2 if name=='double_genetics' and c=='genetics' else 1 for c in active],index=active);scores=per[active].mul(weights).sum(axis=1,min_count=len(active))/weights.sum()
 if name=='omit_cell' and 'cell' not in use:scores[:]=float('nan')
 ranks=scores.rank(ascending=False,method='average')
 for gene in scores.index:rows.append([name,gene,','.join(active),scores[gene],ranks[gene],int(scores.notna().sum())])
save(pd.DataFrame(rows,columns=['scenario','gene','domains_used','score','rank','rankable_n']),'candidate_rank_sensitivity.tsv')
docs=[]
for root in [P/'scripts',P/'workflow',P/'release_sciatica_computational_code']:
 for p in root.rglob('*'):
  if not p.is_file() or p.suffix.lower() not in ('.py','.r','.sh','.md','.smk') or p.stat().st_size>2000000:continue
  st=p.read_text(errors='ignore')
  for k,pattern in {'HM3':'hapmap3_intersection|hm3.snplist|w_hm3.snplist','donor_mapping':'2026.*correction|corrected.donor','S9_source':'leave.one.domain|alternative weights|ranking sensitivity'}.items():
   m=re.search(pattern,st,re.I)
   if m:docs.append([k,str(p.relative_to(P)),st[:m.start()].count('\n')+1,st[max(m.start()-35,0):m.end()+45].replace('\n',' ')])
save(pd.DataFrame(docs,columns=['topic','path','line','evidence_excerpt']),'script_provenance_search.tsv')
print('rows protected',len(inputs),'rank',len(rows),raw.notna().sum().to_dict(),flush=True)
