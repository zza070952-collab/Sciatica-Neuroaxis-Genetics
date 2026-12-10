"""Audit official/native vs vectorized continuous features at all potentially ambiguous SNP endpoints."""
from sldsc_atlas import *
a,cols=genes();co=pd.read_csv(repo/'data/shared/gene_coordinates.GRCh37.ensembl_v91.txt',sep=r'\s+',header=None,dtype={1:str})
rows=[];files=[]
for c in range(1,23):
 x=a[a.chr==str(c)];cc=co[co[1]==str(c)].sort_values(2);A=np.maximum(0,cc[2].values-100000);B=cc[3].values+100000
 ref=b/f'1000G.EUR.QC.{c}.bim';bp=pd.read_csv(ref,sep=r'\s+',header=None,usecols=[3]).iloc[:,0].values
 starts=np.maximum(0,x.start.values-100000);ends=x.end.values+100000;pts=np.intersect1d(bp,starts)
 for point in pts:
  direct=((starts<=point)&(ends>=point));left=((starts<point)&(ends>=point)) if ((A<point)&(B>=point)).any() else direct
  def vals(active):return x.loc[active,cols].max().fillna(0).values if np.any(active) else np.zeros(len(cols))
  original,correct=vals(direct),vals(left)
  if np.max(abs(original-correct))>1.1e-7:rows.append([c,point]+list(correct))
 if c==22:
  off=pd.read_csv('work/official_annot_test/test.COMBINED_ANNOT.22.annot.gz',sep='\t');ini=pd.read_csv(w/'all.22.annot.gz',sep='\t')
  for _,pos,*vv in [row for row in rows if row[0]==22]:ini.loc[bp==pos,cols]=vv
  for col in cols:
    diff=abs(ini[col]-off[col]);files.append([c,col,len(ini),int((diff>1.1e-7).sum()),diff.max()])
pd.DataFrame(rows,columns=['chr','bp']+cols).to_csv(o/'CELLECT_boundary_corrections.tsv',sep='\t',index=False)
qc=pd.DataFrame(files,columns=['chr','annotation','SNP_rows','differ_over_tolerance_1.1e-7','max_abs_difference']);qc.to_csv(o/'CELLECT_official_corrected_method_equivalence.tsv',sep='\t',index=False);print('PRODUCTION_BOUNDARY_REPAIRS',len(rows));print(qc);assert not qc.iloc[:,3].any()
