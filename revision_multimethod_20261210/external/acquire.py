import csv, pathlib as P, subprocess as S, concurrent.futures as CF, hashlib, json, time, os, shutil
R=P.Path(__file__).resolve().parent
def sha(p,a):
 h=hashlib.new(a)
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4<<20),b''): h.update(b)
 return h.hexdigest()
def fetch(r):
 u=r['raw_url']; obj=R/'inputs'/u.split('/')[-1]
 args=['wget','--no-proxy','--timeout=20','--tries=3','--continue','--no-verbose','-O',str(obj),u]
 with (R/'logs'/(obj.name+'.download.log')).open('a') as log:
  rc=S.call(args,stderr=log,stdout=log)
 valid=rc==0 and obj.stat().st_size==int(r['raw_size_bytes']) and sha(obj,'md5')==r['raw_md5_expected']
 out={'url':u,'rc':rc,'bytes':obj.stat().st_size,'expected_md5':r['raw_md5_expected'],'md5_ok':valid,'sha256':sha(obj,'sha256') if valid else None}
 (R/'logs'/(obj.name+'.download.json')).write_text(json.dumps(out,indent=2))
 if valid:
  (R/'inputs'/(obj.name+'.verified')).write_text(out['sha256']+'\n')
 return out
if __name__=='__main__':
 for sub in ['inputs','logs']:(R/sub).mkdir(exist_ok=True)
 rows=[r for r in csv.DictReader((R/'gwas_manifest.tsv').open(),delimiter='\t') if r['index_url'] or r['dataset_id']=='GCST90038692']
 rows=[r for r in rows if r['dataset_id']!='ukb-b-8194']
 with CF.ThreadPoolExecutor(3) as pool:
  for r in pool.map(fetch,rows):print(r,flush=True)
