"""Genome-wide, validated-release-only external MAGMA, sorted streaming merge.
All three PanUKB definitions stay distinct and flag UKB overlap. No GCST risk scale meta.
"""
import csv,gzip,time,subprocess,math,os,sys,collections,itertools,hashlib,json
from pathlib import Path as P
from freshregional import R,ROOT,O,I,H,ROWS
import pandas as pd
from corrections import multipletests
def reference(fn):
 with open(fn) as f:
  for ln in f:
   c,s,_,p,a,b=ln.split()
   if c not in auto:continue
   if len(a)==len(b)==1 and {a,b} not in ({'A','T'},{'C','G'}) and s.startswith('rs'):yield (int(c),int(p)),(min(a,b),max(a,b),s)
auto=frozenset(map(str,range(1,23)))
def make_p(r,fn,out,bim):
 counters=collections.Counter();chroms=set(); prev=(-1,-1)
 def stream():
  with gzip.open(fn,'rt') as f:
   cols=f.readline().rstrip().split('\t'); inds=[cols.index(t) for t in ['chr','pos','ref','alt','af_controls_EUR','beta_EUR','se_EUR','neglog10_pval_EUR','low_confidence_EUR']]
   for ln in f:
    z=ln.rstrip('\n').split('\t');c,p,a,b,af,bt,se,q,flag=[z[j] for j in inds]; counters['released']+=1
    if c not in auto:continue
    counters['autosomal']+=1
    if flag!='false' or 'NA' in (af,bt,se,q):continue
    counters['confident_complete_EUR']+=1
    if len(a)!=1 or len(b)!=1 or {a,b} in ({'A','T'},{'C','G'}):continue
    if min(float(af),1-float(af))<.01 or float(se)<=0 or not math.isfinite(float(bt)) or not 0<=float(q)<310:continue
    counters['common_nonpalindromic_biallelic']+=1
    yield (int(c),int(p)),(min(a,b),max(a,b),float(q))
 it=iter(itertools.groupby(reference(bim),key=lambda z:z[0])); bk,bs=next(it)
 with open(out,'w') as w:
  w.write('SNP\tP\n')
  for coord,obs in itertools.groupby(stream(),key=lambda z:z[0]):
   assert coord>=prev,(coord,prev);prev=coord
   while bk is not None and bk<coord:
    bk,bs=next(it,(None,None))
   if bk!=coord:continue
   refs=collections.defaultdict(list);vs=collections.defaultdict(list)
   for _,(a,b,s) in bs:refs[(a,b)].append(s)
   for _,(a,b,p) in obs:vs[(a,b)].append(p)
   for k,ar in vs.items():
    if len(ar)==1 and len(refs[k])==1:
     w.write('%s\t%.12g\n'%(refs[k][0],10.**-ar[0]));counters['unique_matched_reference']+=1;chroms.add(coord[0])
 assert chroms==set(range(1,23)),chroms
 return counters
def run(r):
 fn=I/r['dataset_id']; mk=I/(fn.name+'.verified'); o=O/'magma';o.mkdir(exist_ok=True)
 p=o/(fn.name+'.pval'); pre=o/(fn.name+'.10kb'); src=ROOT/'work/software/phase3_magma'; base=src/'g1000_eur/g1000_eur';annot=ROOT/'results/phase3_final/03_magma/raw/primary_10kb.genes.annot'
 if not mk.exists():raise RuntimeError('full MD5/size/sha256 gate has not passed')
 if not (o/(fn.name+'.QC.json')).exists():
  c=make_p(r,fn,p,P(str(base)+'.bim'))
  (o/(fn.name+'.QC.json')).write_text(json.dumps({'counts':c,'source_sha256':mk.read_text().strip(),'build':'GRCh37','chr':'1-22','N_method':'4/(1/ncase+1/nctrl)','case':r['ncase'],'control':r['ncontrol']},indent=2))
 n=round(4/(1/int(r['ncase'])+1/int(r['ncontrol'])))
 args=[str(src/'magma_v1.10/magma'),'--bfile',str(base),'--pval',str(p),'N='+str(n),'--gene-annot',str(annot),'--out',str(pre)]
 with open(str(pre)+'.stdout.log','w') as f:subprocess.run(args,check=True,stdout=f,stderr=f)
 summarize(fn,o,pre)
def summarize(fn,o,pre):
 zz=pd.read_csv(str(pre)+'.genes.out',sep=r'\s+');zz['global_q']=multipletests(zz.P,method='fdr_bh')[1];zz['global_Bonf']=((zz.P*len(zz)).clip(upper=1));zz['dataset']=fn.name
 symbols=pd.read_csv(ROOT/'results/phase3_final/03_magma/gene_results.tsv',sep='\t',usecols=['gene','gene_symbol']).drop_duplicates()
 zz=zz.merge(symbols,left_on='GENE',right_on='gene',how='left')
 zz.to_csv(o/(fn.name+'.genomewide.tsv.gz'),sep='\t',index=False,compression='gzip')
 c=pd.read_csv(ROOT/'results/phase3_final/07_genetic_candidates/provisional_genetic_candidates.tsv',sep='\t').gene.tolist()
 reg=pd.read_csv(H/'TXNL1_regional_gene_evidence.tsv',sep='\t').gene_symbol.unique()
 fam=[]
 for nm,gg in [('frozen_20',c),('regional_competitors',reg)]:
  d=pd.DataFrame({'gene_symbol':gg}).merge(zz,on='gene_symbol',how='left');d['family']=nm;ok=d.P.notna()
  # Preserve planned family size; untested genes do not become positive; conservative padding for correction.
  vals=d.P.fillna(1);d['family_holm']=multipletests(vals,method='holm')[1];d.loc[~ok,'family_holm']=float('nan');d['testable']=ok
  fam.append(d)
 pd.concat(fam).to_csv(o/(fn.name+'.families.tsv'),sep='\t',index=False,na_rep='NA')
if __name__=='__main__':
 for r in [z for z in ROWS if z['dataset_id'].endswith('.bgz')]:
  flag=I/(r['dataset_id']+'.verified')
  for _ in range(360):
   if flag.exists():break
   if (R/'logs'/(r['dataset_id']+'.download.json')).exists():break
   time.sleep(15)
  if flag.exists():run(r)
