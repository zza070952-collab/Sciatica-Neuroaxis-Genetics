"""Use official FOCUS DB API (local versioned gene annotation), then unmodified single-population numerical routines."""
from pathlib import Path as P
import os,sys,hashlib,json,subprocess,runpy,importlib
import numpy as np,pandas as pd
R=P(__file__).resolve().parent;ROOT=R.parents[1]; O=R/'M03_full_region';S=R/'ma-focus';sys.path.insert(0,str(S))
import pyfocus as pf
CH=P('@REFERENCE_ROOT@/hg38ToHg19.over.chain')
LD=ROOT/'work/software/phase3_twas/LDREF/1000G.EUR.18'
TISS=['Nerve_Tibial','Brain_Spinal_cord_cervical_c-1','Whole_Blood','Muscle_Skeletal','Cells_Cultured_fibroblasts']
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 blocks=[]
 with open(CH) as f:
  for l in f:
   z=l.split()
   if not z:continue
   if z[0]=='chain':
    active=(z[2],z[4],z[7],z[9])==('chr18','+','chr18','+');t=int(z[5]);q=int(z[10])
   else:
    n=int(z[0])
    if active and t<60000000 and t+n>53000000:blocks.append((t,t+n,q))
    t+=n+(int(z[1]) if len(z)>1 else 0);q+=n+(int(z[2]) if len(z)>2 else 0)
 blocks.sort()
 def lift(p):
  z={q+(p-1-t)+1 for t,e,q in blocks if t<=p-1<e}
  return next(iter(z)) if len(z)==1 else None
 m=pd.read_csv(O/'model_meta.tsv',sep='\t'); w=pd.read_csv(O/'weights_for_import.tsv',sep='\t')
 b=pd.read_csv(str(LD)+'.bim',sep=r'\s+',names=['chr','snp','cm','bpLD','ld_a1','ld_a0'])
 assert not b.snp.duplicated().any()
 w['pos']=w.pos_source.map(lift)
 w=w.merge(b[['snp','bpLD','ld_a1','ld_a0']],on='snp',how='left',validate='many_to_one')
 def allele(v):
  if pd.isna(v.pos):return 'unresolved_chain'
  if pd.isna(v.ld_a1):return 'missing_LD'
  if {v.a1,v.a0}!={v.ld_a1,v.ld_a0}:return 'mismatch'
  if {v.a1,v.a0} in ({'A','T'},{'C','G'}):return 'ambiguous'
  if v.bpLD!=v.pos:return 'coordinate_mismatch'
  return 'match' if v.a1==v.ld_a1 else 'swap'
 w['audit']=w.apply(allele,axis=1)
 w[['ens','tissue','snp','pos_source','pos','bpLD','audit']].to_csv(O/'signed_variant_coordinate_audit.tsv',sep='\t',index=False,na_rep='NA')
 # Do not rescue ambiguous/mismatched variants by rsID alone.
 # Keep the fixed 3.5-Mb inferential interval. Model weights outside either edge
 # are counted in the input coverage audit, not used to expand the candidate set.
 lo,hi=52000000,55500000  # fixed region, not conditioned on model weights
 gs=ROOT/'work/phase3_final/gwas_formats/SCIATICA.metaxcan.tsv.gz'; gp=O/'gwas37.tsv'
 if not gp.exists():
  rs=[]
  for df in pd.read_csv(gs,sep='\t',chunksize=180000,dtype={'chr':str}):
   z=df.loc[(df.chr=='18')&df.position.between(54000000,59000000)].copy()
   if not len(z):continue
   z['BP']=z.position.map(lift)
   z=z[z.BP.between(lo,hi)&z.rsid.str.match(r'^rs\d+$',na=False)].copy();rs.append(z)
  g=pd.concat(rs);g=g[~g.rsid.duplicated(False)];g=g[g.ref.str.len().eq(1)&g.effect_allele.str.len().eq(1)].copy()
  g=g.loc[[{u,v} not in ({'A','T'},{'C','G'}) for u,v in zip(g.ref,g.effect_allele)]]
  gr=pd.DataFrame({'CHR':18,'BP':g.BP.astype(int),'SNP':g.rsid,'A1':g.effect_allele,'A2':g.ref,'Z':g.beta/g.se,'P':g.p,'N':375862})
  x=gr.merge(b,left_on='SNP',right_on='snp')
  x['signed_locus_ok']=[r.BP==r.bpLD and {r.A1,r.A2}=={r.ld_a1,r.ld_a0} for r in x.itertuples()]
  x[['SNP','BP','bpLD','A1','A2','ld_a1','ld_a0','signed_locus_ok']].to_csv(O/'gwas_ld_alignment.tsv',sep='\t',index=False)
  assert x.signed_locus_ok.mean()>=.99
  gr=gr[~gr.SNP.isin(x.loc[~x.signed_locus_ok,'SNP'])]
  assert 'rs582183' in set(gr.SNP) and gr.P.min()<5e-8
  gr.to_csv(gp,sep='\t',index=False)
 g=pd.read_csv(gp,sep='\t');w['in_gwas']=w.snp.isin(g.SNP)
 audit=[]; db=O/'regions_build37.db';make=not db.exists()
 if make:sess=pf.load_db(db)
 for t in TISS:
  if make:ref=pf.RefPanel(ref_name='gtex_v8_eur',tissue=t,assay='rnaseq')
  for _,v in m.loc[m.tissue==t].iterrows():
   ww=w[(w.ens==v.ens)&(w.tissue==t)].copy();eligible=ww[ww.audit.isin(['match','swap'])]
   frac=(eligible.weight**2).sum()/(ww.weight**2).sum()
   inside=eligible.pos.between(lo,hi);audit.append(dict(gene=v.gene,ens=v.ens,tissue=t,model=v.model,original_FUSION_model=v.fusion_model,cv_R2=v.cv_r2,cv_P=v.cv_p,model_available=True,nonzero=len(ww),signed_ld=len(eligible),inside_native_location=sum(inside),weight_energy_inside_native_location=(eligible.loc[inside,'weight']**2).sum()/(ww.weight**2).sum(),gwas_and_signed_ld=sum(eligible.in_gwas),gwas_and_signed_ld_fraction=eligible.in_gwas.sum()/len(ww),signed_weight_energy_fraction=frac,sha256_RDat=sha(v.source_path)))
   if len(eligible)==0 or frac<.9:
    pd.DataFrame(audit).to_csv(O/'model_coverage_partial.tsv',sep='\t',index=False)
    raise RuntimeError('Insufficient build- and LD-verified prediction weight energy for '+v.gene+'/'+t)
   if make:
    trans=[lift(int(v.P0)),lift(int(v.P1))];assert None not in trans
    gi={'geneid':v.ens,'txid':None,'name':v.gene,'type':None,'chrom':'18','txstart':min(trans),'txstop':max(trans)}
    si=eligible[['snp','chrom','pos','a1','a0']].copy();si['chrom']='18';attrs={'cv.R2':float(v.cv_r2),'cv.R2.pval':float(v.cv_p)}
    model=pf.build_model(gi,si,ref,eligible.weight.astype(float).tolist(),None,attrs,v.model);sess.add(model);sess.commit()
 annotation=pd.read_csv(R.parent/'cis/results/regional_gene_coordinates.tsv',sep='\t');gene_names=set(annotation.gene)|set(m.gene)
 for gene in sorted(gene_names):
  for t in TISS:
   if not any(v['tissue']==t and v['gene']==gene for v in audit):audit.append({'gene':gene,'tissue':t,'model_available':False})
 pd.DataFrame(audit).to_csv(O/'model_coverage.tsv',sep='\t',index=False,na_rep='NA')
 loc=O/'region.GRCh37.bed';loc.write_text('chrom\tstart\tstop\n18\t%d\t%d\n'%(lo,hi))
 if make:sess.close();importlib.import_module('pyfocus.models.db').session.clear()
 fm=importlib.import_module('pyfocus.finemap');orig=fm.calculate_pips
 def capture(meta,*args,**kw):
  out=orig(meta,*args,**kw);mm=out[0][0]; labs=[str(a)+' | '+str(t) for a,t in zip(mm['ens_gene_id'],mm['tissue'])]
  pd.DataFrame(out[2][0],index=labs,columns=labs).to_csv(O/'regional_model_correlation.tsv',sep='\t');return out
 fm.calculate_pips=capture;f0=pf.fine_map
 def save_results(*args,**kw):
  df=f0(*args,**kw)
  if df is not None:df.to_csv(O/'focus_all_models.tsv',sep='\t',index=False)
  return df
 pf.fine_map=save_results
 args=[str(S/'bin/focus'),'finemap',str(gp),str(LD),str(db),'--chr','18','--locations',str(loc),'--prior-prob','gencode37','--credible-level','0.90','--trait','DF13_strict_sciatica','--out',str(O/'official'),'--verbose']
 import sqlite3
 with sqlite3.connect('file:'+str(db)+'?mode=ro',uri=True) as con:
  assert con.execute('select count(*) from model').fetchone()[0]==len(m)
 (O/'execution_contract.json').write_text(json.dumps({'argv':args,'commit':subprocess.check_output(['@CONDA_ROOT@/bin/git','-C',str(S),'rev-parse','HEAD']).decode().strip(),'chain_sha256':sha(CH),'input_sha256':sha(gs),'ld_bed_sha256':sha(str(LD)+'.bed'),'ld_bim_sha256':sha(str(LD)+'.bim'),'ld_reference_n':sum(1 for line in open(str(LD)+'.fam')),'inference':'unaltered official MA-FOCUS single-ancestry; output callbacks only','coverage':{'gene_tissue_contracts':len(audit),'models':len(m),'individual_genes_modeled':int(m.ens.nunique())},'model_selection':'official FOCUS best non-top1 CV R2, may differ from FUSION min-CV-P','coordinate':'unique forward chr18 hg38->hg19; compare all overlapping SNPs against BIM','location':'prespecified GRCh37 chr18:52-55.5Mb; weight mass and SNP coverage within fixed boundaries reported per model'},indent=2))
 sys.argv=args
 try:runpy.run_path(args[0],run_name='__main__')
 except SystemExit as e:
  if e.code not in (0,None):raise
if __name__=='__main__':main()
