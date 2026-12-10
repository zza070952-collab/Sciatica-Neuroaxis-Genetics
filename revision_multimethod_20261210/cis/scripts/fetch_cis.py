"""Run only inside isolated server workdir; no system proxy or local computer download."""
import os,sys,urllib.request as u,shutil,pathlib as p,hashlib,json,gzip,concurrent.futures as cf,traceback,time,struct
D=p.Path.cwd(); I=D/'inputs'; L=D/'logs'
op=u.build_opener(u.ProxyHandler({}))
def fetch(name,url,maxsize,md5=None,header={}):
    f=I/name
    if f.exists():return True
    tmp=I/(name+'.part'); st=time.time()
    try:
        h={'User-Agent':'Sciatica-research/1.0','Accept':'*/*',**header}
        with op.open(u.Request(url,headers=h),timeout=30) as r,open(tmp,'wb') as t:
            size=0; hh=hashlib.md5()
            while True:
                b=r.read(1024*1024)
                if not b:break
                size+=len(b)
                if size>maxsize:raise ValueError('size bound exceeded')
                t.write(b);hh.update(b)
        if md5 and (hh.hexdigest()!=md5 or size!=maxsize):raise ValueError(('size or md5 mismatch',size,hh.hexdigest()))
        tmp.rename(f); status='ok'
    except Exception as e: status=repr(e)
    (L/(name+'.access.json')).write_text(json.dumps(dict(name=name,url=url,status=status,direct_no_proxy=True,seconds=round(time.time()-st,2),bytes=f.stat().st_size if f.exists() else tmp.stat().st_size if tmp.exists() else 0)))
    print(name,status,flush=True);return status=='ok'
if __name__=='__main__':
    items=[('DRG_matrix_eQTL.tar.gz','https://humanpaingeneticsdb.ca/DRG-eQTLs/DRG_matrix_eQTL.tar.gz',866552124,'2864c40ec03afdc83efbf9ba418e218e'),('ensembl37.json','https://grch37.rest.ensembl.org/overlap/region/human/18:52000000-55500000?feature=gene;content-type=application/json',2000000),('ensembl38.json','https://rest.ensembl.org/overlap/region/human/18:54000000-59000000?feature=gene;content-type=application/json',3000000)]
    with cf.ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(lambda a:fetch(*a),items))
