import os,pathlib as P,sys,subprocess as sp,json,csv,gzip,concurrent.futures as cf,time,shutil
d=P.Path.cwd();root=d.parents[1];i=d/'inputs';rr=d/'results';l=d/'logs'
home=P.Path.home();tab=next((home/'miniconda3/pkgs').glob('htslib-1.24*/bin/tabix'))
os.environ['LD_LIBRARY_PATH']=':'.join(map(str,[home/'miniconda3/pkgs/libdeflate-1.25-h17f619e_0/lib',home/'miniconda3/lib']))
for e in ['http_proxy','https_proxy','all_proxy','HTTP_PROXY','HTTPS_PROXY','ALL_PROXY']:os.environ.pop(e,None)
g37=json.loads((i/'ensembl37.json').read_text()); g38={x['id']:x for x in json.loads((i/'ensembl38.json').read_text())}
ids={}
for a in g37:
    gid=a['id'];b=g38.get(gid,{})
    tss=b['start' if b['strand']==1 else 'end'] if b else None
    ids[gid]=dict(gene_id=gid,gene=b.get('external_name') or a.get('external_name') or gid,hg19_symbol=a.get('external_name') or gid,biotype=a['biotype'],grch37_start=a['start'],grch37_end=a['end'],grch38_tss=tss,grch38_strand=b.get('strand'),cis_start=tss-1000000 if tss else None,cis_end=tss+1000000 if tss else None)
def tsv(p,rows,cols):
    with open(p,'w') as f:w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
tsv(rr/'regional_gene_coordinates.tsv',ids.values(),next(iter(ids.values())).keys())
region='18:%d-%d'%(min(a['cis_start'] for a in ids.values() if a['cis_start']),max(a['cis_end'] for a in ids.values() if a['cis_end']))
gw=root/'work/phase3_final/coloc/SCIATICA.coloc_eaf.tsv.bgz'
with gzip.open(i/'regional_gwas.tsv.gz','wt') as f:
    f.write('rsid\tchr\tposition\tref\teffect_allele\tz\tbeta\tse\tp\tEAF\n')
    o=sp.check_output([str(tab),str(gw),region],text=True);f.write(o)
qcols='molecular_trait_id chromosome position ref alt variant ma_samples maf pvalue beta se type ac an r2 molecular_trait_object_id gene_id median_tpm rsid'.split()
context=[('QTD000001','QTS000001',84),('QTD000021','QTS000002',191)]+[('QTD'+k,'QTS000015',n) for k,n in [('000201',126),('000216',483),('000281',702),('000286',532),('000356',670)]]
def fetch(t):
    id,st,n=t;url=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{st}/{id}/{id}.all.tsv.gz'
    target=i/(id+'.tsv.gz'); tmp=i/(id+'.tsv.gz.partial')
    err=l/(id+'.tabix.log')
    priorfile=l/(id+'.status.json')
    if target.exists() and priorfile.exists():return json.loads(priorfile.read_text())
    count=0; lines=0; stt=time.time()
    with open(err,'w') as ef,gzip.open(tmp,'wt') as out:
        out.write('\t'.join(qcols)+'\n'); proc=sp.Popen([str(tab),url,region],cwd=i,stderr=ef,stdout=sp.PIPE,text=True)
        for ln in proc.stdout:
            lines+=1;v=ln.rstrip('\r\n').split('\t')
            if len(v)!=len(qcols):raise ValueError('QTL file schema changed')
            a=ids.get(v[16].split('.')[0]);pos=int(v[2])
            if a and a['cis_start'] and a['cis_start']<=pos<=a['cis_end']:out.write(ln);count+=1
        rc=proc.wait()
    if rc==0:tmp.rename(target)
    r=dict(id=id,qtl_N=n,uri=url,query=region,status='QUERY_OK' if rc==0 else 'QUERY_FAILED',returned_lines=lines,selected_rows=count,sec=round(time.time()-stt,2),stderr=err.read_text()[-2000:]);priorfile.write_text(json.dumps(r));print(r,flush=True);return r
with cf.ThreadPoolExecutor(max_workers=2) as pool:res=list(pool.map(fetch,context))
tsv(rr/'QTL_fetch_status.tsv',res,res[0].keys())
