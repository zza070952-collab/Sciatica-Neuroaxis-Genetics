from pathlib import Path
import subprocess,os,gzip,time
I=Path('inputs');L=Path('logs');H=Path.home();ht=next((H/'miniconda3/pkgs').glob('htslib-1.24*/bin/tabix')).resolve()
os.environ.update(HTS_PATH=str(ht.parents[1]/'libexec/htslib'),LD_LIBRARY_PATH=':'.join(str(v) for v in [H/'miniconda3/pkgs/libdeflate-1.25-h17f619e_0/lib',H/'miniconda3/lib']))
for k in ('HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy'):os.environ.pop(k,None)
fname='ALL.chr18.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
urls=['https://1000genomes.s3.amazonaws.com/release/20130502/'+fname,'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/'+fname]
for j,url in enumerate(urls):
    tmp=I/'phase3_source_positions.partial';counts=0
    with open(L/f'original_1kg{j}.log','w') as lg,gzip.open(tmp,'wt') as o:
        o.write('chr\tpos37\trsid\tref\talt\n');p=subprocess.Popen([str(ht),url,'18:50500000-57000000'],stdout=subprocess.PIPE,stderr=lg,text=True,cwd=I)
        for line in p.stdout:
            a=line.split('\t',5);o.write('\t'.join(a[:5])+'\n');counts+=1
        rc=p.wait()
    print(url,rc,counts,flush=True)
    if rc==0 and counts:
        tmp.rename(I/'phase3_source_positions.tsv.gz');break
