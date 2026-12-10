"""Use locked original GEO files. Do not use any preanalysis DE values."""
import gzip,io,tarfile,re,csv,json,sys
from pathlib import Path
import pandas as pd,numpy as np
C=Path(__file__).resolve().parent;I=C/'inputs';O=C/'M09';O.mkdir(exist_ok=True);T=O/'prepared';T.mkdir(exist_ok=True)
def save(d,p):d.to_csv(p,sep='\t',index=False,na_rep='NA')
def loadgeo(n,token):
 t=gzip.open(I/n,'rt',errors='replace').read()
 return pd.read_csv(io.StringIO(t.split('!'+token+'_table_begin\n')[1].split('!'+token+'_table_end')[0]),sep='\t',low_memory=False),t
def emit(k,x,ids,symbols,groups,unit,target):
 assert x.index.is_unique and len(x.columns)==len(groups) and len(set(groups))==2 and np.isfinite(x.to_numpy()).all()
 if k!='GSE145222':assert (x.values>=0).all() and np.array_equal(x.to_numpy(),np.rint(x.to_numpy()))
 save(x.rename_axis('feature').reset_index(),T/(k+'_expression.tsv.gz'))
 save(pd.DataFrame({'feature':x.index,'entrez':np.asarray(ids),'symbol':np.asarray(symbols)}),T/(k+'_annotation.tsv.gz'))
 save(pd.DataFrame({'sample':x.columns,'case':groups,'sample_unit':unit,'target':target}),T/(k+'_design.tsv'))
def arr():
 x,s=loadgeo('GSE145222_series_matrix.txt.gz','series_matrix');x=x.set_index('ID_REF')
 title=next(l for l in s.splitlines() if l.startswith('!Sample_title'));titles=next(csv.reader([title],delimiter='\t'))[1:]
 gg=[('sham' not in t.lower()) for t in titles];assert len(gg)==9 and sum(gg)==4,(titles,gg)
 a,_=loadgeo('GSE145222_family.soft.gz','platform');a=a.set_index('ID').reindex(x.index);col='mrna_assignment'
 ids=[];sy=[]
 for st in a[col].fillna(''):
  hits=[v.split(' // ') for v in st.split(' /// ')];refs=sorted({v[0].split('.')[0] for v in hits if len(v)>1 and v[1]=='RefSeq'});ids.append(None);sy.append(';'.join(refs) if refs else None)
 assert 'Txnl1' in str(a.loc['TC1800001556.rn.2',col]);emit('GSE145222',x,ids,sy,gg,'pool_of_two_rats','TC1800001556.rn.2')
 with tarfile.open(I/'GSE145222_RAW.tar') as ar:
  r=[]
  for m in ar.getmembers():
   if '.cel' in m.name.lower():
    buf=ar.extractfile(m).read();buf=gzip.decompress(buf) if m.name.endswith('.gz') else buf;r.append([m.name,buf.find('Clariom_S_Rat'.encode('utf-16-be'))])
  assert len(r)==9 and min(y for _,y in r)>=0;save(pd.DataFrame(r,columns=['CEL','Clariom_S_Rat_header_offset']),O/'CEL_platform_audit.tsv')
def cci():
 a=pd.read_csv(I/'GSE212311_genes_fpkm_expression.txt.gz',sep='\t',low_memory=False).set_index('gene_id');x=a[[c for c in a if c.startswith('count.')]];assert len(x.columns)==6
 g=[bool(re.search('CCI',v,re.I)) for v in x.columns];assert sum(g)==3,(list(x),g)
 assert a.loc['MSTRG.13920','gene_name']=='Txnl1';emit('GSE212311',x,[None]*len(a),a.gene_name,g,'rat','MSTRG.13920')
def entrap():
 m=pd.read_csv(C/'GSE246156_metadata.csv');a={};ev=[]
 for (tis,day),group in m.groupby(['tissue','day']):
  pfx='GSE246156_'+tis.replace(' ','_')+'_day'+str(day)
  for gsm in group.gsm:
   paths=list(I.glob(gsm+'_*'));paths=[p for p in paths if not p.name.endswith('.part')];assert len(paths)==1,(gsm,paths)
   src=paths[0];op=gzip.open if src.suffix=='.gz' else open
   with op(src,'rt') as h:first=h.readline().strip()
   d=pd.read_csv(src,sep='\t',comment='#');assert list(d.columns[:6])==['Geneid','Chr','Start','End','Strand','Length'] and d.shape[1]==7
   ev.append([gsm,first,d.columns[-1]]);a[gsm]=d.set_index('Geneid').iloc[:,-1]
  x=pd.concat([a[v].rename(v) for v in group.gsm],axis=1)
  emit(pfx,x,[None]*len(x),[None]*len(x),group.condition.str.lower().eq('compression').tolist(),'library_within_tissue_day','ENSRNOG00000018818')
 save(pd.DataFrame(ev,columns=['GSM','featureCounts_command','count_column']),O/'GSE246156_header_audit.tsv')
def psnl():
 rows=[];v=[]
 with tarfile.open(I/'GSE117526_RAW.tar') as tar:
  for m in tar.getmembers():
   if not m.name.endswith('.gz'):continue
   d=pd.read_csv(io.BytesIO(gzip.decompress(tar.extractfile(m).read())),sep='\t',dtype={'gene_id':str}).set_index('gene_id')
   if 'expected_count' not in d:continue
   rows.append(d.expected_count.rename(m.name));v.append([m.name,len(d),d.loc['140922','expected_count'],float(d.loc['140922','FPKM']),(d.expected_count%1!=0).sum()])
 t=pd.concat(rows,axis=1);save(pd.DataFrame(v,columns=['library','observed_genes','Txnl1_expected_count','Txnl1_FPKM','fractional_rows']),O/'GSE117526_measured.tsv')
 (O/'GSE117526_missing.json').write_text(json.dumps({'libraries':len(v),'missing_gene_sample_entries':int(t.isna().sum().sum()),'imputed_entries':0}))
err=[]
for fun in [f for f in [arr,cci,entrap,psnl] if len(sys.argv)==1 or f.__name__ in sys.argv[1:]]:
 try:fun();print(fun.__name__,'OK',flush=True)
 except Exception as e:err.append([fun.__name__,type(e).__name__,str(e)]);print(err[-1],flush=True)
save(pd.DataFrame(err,columns=['branch','exception','message']),O/'prep_errors.tsv')
