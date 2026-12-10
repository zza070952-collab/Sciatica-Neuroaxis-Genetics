"""Server direct only. Retry bounded EBI ranges; require final official MD5."""
import csv,hashlib,urllib.request,time,json,concurrent.futures,shutil,re
from pathlib import Path as P
from acquire import sha
R=P(__file__).resolve().parent;I=R/'inputs'; D=I/'gcst_ranges';D.mkdir(exist_ok=True)
r=next(v for v in csv.DictReader((R/'gwas_manifest.tsv').open(),delimiter='\t') if v['dataset_id']=='GCST90038692')
u=r['raw_url'];size=int(r['raw_size_bytes']); obj=I/u.split('/')[-1]; dest=obj.with_suffix('.complete.tsv')
urls=[u,u.replace('https://','http://')]
op=urllib.request.build_opener(urllib.request.ProxyHandler({}));chunk=2<<20
def part(a):
 b=min(size-1,a+chunk-1);p=D/str(a)
 if p.exists() and p.stat().st_size==b-a+1:return
 for retry in range(6):
  try:
   req=urllib.request.Request(urls[retry%2],headers={'Range':'bytes=%s-%s'%(a,b),'User-Agent':'Biomedical summary-statistic download (bounded byte ranges)'})
   with op.open(req,timeout=45) as z:
    assert z.status==206 and z.headers['Content-Range'].lower()=='bytes %d-%d/%d'%(a,b,size)
    raw=z.read(b-a+2);assert len(raw)==b-a+1
   p.write_bytes(raw);return
  except Exception as e:
   print(a,retry,type(e).__name__,str(e)[:170],flush=True)
   time.sleep(min(10,2**retry))
 return 'range_unavailable'
def main():
 starts=list(range(0,size,chunk))
 for round_no in range(3):
  pending=[a for a in starts if not (D/str(a)).exists()]
  if not pending:break
  with concurrent.futures.ThreadPoolExecutor(3) as pool:
   for i,_ in enumerate(pool.map(part,pending)):
    if i%20==0:print('round',round_no,'ranges attempted',i+1,'/',len(pending),flush=True)
 assert all((D/str(a)).exists() for a in starts),'Some byte ranges unavailable after 3 rounds'
 with dest.open('wb') as w:
  for a in starts:
   with (D/str(a)).open('rb') as f:shutil.copyfileobj(f,w)
 assert dest.stat().st_size==size and sha(dest,'md5')==r['raw_md5_expected']
 # Keep earlier failed partial intact and verified source distinct.
 h=sha(dest,'sha256');(I/(dest.name+'.verified')).write_text(h+'\n')
 from freshregional import run_gcst
 run_gcst(dest)
if __name__=='__main__':main()
