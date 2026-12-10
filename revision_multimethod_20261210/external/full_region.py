"""Outcomes-blind scan: all five GTEx .pos files, all fixed-region Ensembl genes, and official PoPS features."""
from pathlib import Path as P
import hashlib,os,sys,subprocess,gzip,csv,json,collections
import pandas as pd
R=P(__file__).resolve().parent;RT=R.parents[1];I=R/'inputs';OO=R/'M03_full_region';OO.mkdir(exist_ok=True); Q=R/'M02'
F=RT/'work/software/phase3_twas';B=F/'FUSION_WEIGHTS_EUR/extracted'
CH=P('@REFERENCE_ROOT@/hg38ToHg19.over.chain')
A=pd.read_csv(R.parent/'cis/results/regional_gene_coordinates.tsv',sep='\t')
assert len(A.gene_id.unique())==len(A)
def main():
 blocks=[]
 with open(CH) as f:
  for ll in f:
   z=ll.split()
   if not z:continue
   if z[0]=='chain':
    active=(z[2],z[4],z[7],z[9])==('chr18','+','chr18','+');t=int(z[5]);q=int(z[10])
   else:
    n=int(z[0])
    if active and t<62000000 and t+n>52000000:blocks.append((t,t+n,q))
    t+=n+(int(z[1]) if len(z)>1 else 0);q+=n+(int(z[2]) if len(z)>2 else 0)
 def lift(p):
  out={p-t+q for t,e,q in blocks if t<=p-1<e}
  return next(iter(out)) if len(out)==1 else None
 names=dict(zip(A.gene_id,A.gene));geneids=set(names); m=[]; audit=[]
 gcode=pd.read_csv(R/'ma-focus/pyfocus/data/gencode/gencode_map_v38.tsv',sep='\t')
 gnc=dict(zip(gcode.encode_id,gcode.gene_name))
 for t in sorted(B.iterdir()):
  pp=t/('GTExv8.EUR.'+t.name+'.pos')
  if not pp.exists():continue
  d=pd.read_table(pp);alln=len(d); d=d[d.CHR.astype(str)=='18'].copy()
  d['ens']=d.ID.str.split('.').str[0];d['pos37']=d.P1.map(lift)
  d['genic_member']=d.ens.isin(geneids);d['TSS_inside']=d.pos37.between(52000000,55500000)
  d['eligible']=(d.genic_member|d.TSS_inside).astype(int);d['tissue']=t.name;d['gene']=d.ens.map(lambda x:names.get(x,gnc.get(x,x)));d=d.rename(columns={'ID':'modelID'})
  m.append(d);audit.append(dict(tissue=t.name,total_model_rows=alln,chr18_model_rows=len(d),eligible_models=int(d.eligible.sum()),pos_sha256=hashlib.sha256(pp.read_bytes()).hexdigest()))
 m=pd.concat(m);m.to_csv(R/'all_FUSION_positions_build_scan.tsv',sep='\t',index=False)
 pd.DataFrame(audit).to_csv(OO/'all_tissue_positions_scan.tsv',sep='\t',index=False)
 x=pd.read_csv(Q/'fold18/validated.tsv',sep='\t')
 e=A.merge(x[['ENSGID','NAME','PoPS_Score','TSS','START','END']],left_on='gene_id',right_on='ENSGID',how='outer')
 e=e[e.gene_id.notna()|((e.START<=55500000)&(e.END>=52000000))].copy()
 e['gene_symbol']=e.gene.fillna(e.NAME);e['membership']=e.apply(lambda a:'fixed-region Ensembl overlapping gene' if pd.notna(a.gene_id) else 'PoPS annotation GRCh37 overlapping additional gene',axis=1)
 e['locus_rank_among_scored']=e.PoPS_Score.rank(ascending=False,method='min')
 e['status']=e.PoPS_Score.map(lambda v:'SCORED' if pd.notna(v) else 'NOT_TESTABLE_no_official_features')
 e.to_csv(Q/'pops_full_region.tsv',sep='\t',index=False,na_rep='NA')
 ld=pd.read_csv(F/'LDREF/1000G.EUR.18.bim',sep=r'\s+',names=['chr','snp','cm','pos','a','b']);ld=ld.set_index('pos')
 tab=next(P('@CONDA_ROOT@/pkgs').glob('htslib-1.24*/bin/tabix'));env=dict(os.environ,LD_LIBRARY_PATH='@CONDA_ROOT@/pkgs/libdeflate-1.25-h17f619e_0/lib:@CONDA_ROOT@/lib')
 # Prediction SNP padding only, no additional target genes. All official data local and MD5 passed.
 for f in I.glob('*.bgz'):
  assert (I/(f.name+'.verified')).exists()
  p=subprocess.run([str(tab),str(f),'18:50000000-57500000'],env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
  with gzip.open(f,'rt') as ff:cols=ff.readline().strip().split('\t')
  dr=csv.DictReader(p.stdout.decode().splitlines(),fieldnames=cols,delimiter='\t');out=[]
  for z in dr:
   pos=int(z['pos']);a,b=z['alt'],z['ref']
   if pos not in ld.index or z['low_confidence_EUR']!='false' or z['se_EUR']=='NA' or not float(z['se_EUR'])>0 or z['beta_EUR']=='NA' or {a,b} in ({'A','T'},{'C','G'}) or len(a)!=1 or len(b)!=1:continue
   ss=ld.loc[pos]
   if isinstance(ss,pd.DataFrame):continue
   if {str(ss.a),str(ss.b)}!={a,b}:continue
   out.append(dict(SNP=ss.snp,A1=a,A2=b,Z=float(z['beta_EUR'])/float(z['se_EUR'])))
  zz=pd.DataFrame(out); assert not zz.SNP.duplicated().any()
  zz.to_csv(I/(f.name+'.paddedfusion.tsv'),sep='\t',index=False)
 print(pd.DataFrame(audit).to_string(index=False),flush=True);print(e[['gene_symbol','PoPS_Score','locus_rank_among_scored']].dropna().sort_values('locus_rank_among_scored').to_string(index=False),flush=True)
if __name__=='__main__':main()
