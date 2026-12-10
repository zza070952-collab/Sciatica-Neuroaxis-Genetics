"""Direct public downloads to isolated directory only. No local proxy or authentication."""
import csv,hashlib,sys,os,concurrent.futures as cf,datetime,subprocess
from pathlib import Path
C=Path(__file__).resolve().parent; raw=C/'inputs';raw.mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def selected(n):
 return n.startswith(('GSE145222_','GSE212311_','GSE117526_','GSE246156_','GSM7863')) or (n.startswith('GSE289659_') and 'family' in n)
def get(r):
 n=r['file'];p=raw/n;t=p.with_suffix(p.suffix+'.part'); attempts=[]
 if p.is_file() and sha(p)==r['sha256']:return [n,r['url'],r['bytes'],r['sha256'],'CACHED_VERIFIED','']
 for trial in range(3):
  try:
   s=subprocess.run(['curl','--noproxy','*','-fsSL','--connect-timeout','8','--max-time','100','-o',str(t),r['url']],capture_output=True)
   attempts.append(s.stderr.decode(errors='replace').strip())
   if s.returncode==0 and t.stat().st_size==int(r['bytes']) and sha(t)==r['sha256']:
    t.replace(p);return [n,r['url'],p.stat().st_size,sha(p),'VERIFIED',' | '.join(attempts)]
   if s.returncode==0:attempts.append('bytes/hash mismatch')
  except Exception as e:attempts.append(str(e))
 return [n,r['url'],'NA','NA','BLOCKED_INPUT',' | '.join(attempts)]
if __name__=='__main__':
 with (C/'download_manifest.tsv').open(encoding='utf-8-sig') as f:rs=[r for r in csv.DictReader(f,delimiter='\t') if selected(r['file'])]
 # Probe before per-file transfer so a DNS outage does not create hundreds of requests.
 first=next(r for r in rs if r['file']=='GSE145222_series_matrix.txt.gz');a=get(first)
 with (C/'M09_fetch.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['name','url','bytes','sha256','status','diagnostic']);w.writerow(a);f.flush()
  if a[4]=='BLOCKED_INPUT' and ('resolve' in a[-1].lower() or 'connect' in a[-1].lower()):
   for r in rs:
    if r!=first:w.writerow([r['file'],r['url'],'NA','NA','HOST_PROBE_FAILED',a[-1]])
  else:
   with cf.ThreadPoolExecutor(3) as ex:
    for z in ex.map(get,[r for r in rs if r!=first]):w.writerow(z);f.flush()
 print('download manifest rows',len(rs),a[4],a[-1],flush=True)
