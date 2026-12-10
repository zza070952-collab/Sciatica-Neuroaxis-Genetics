"""Map exact GRCh37 positions through forward UCSC chain; no assumed allele coding."""
from pathlib import Path
import csv,gzip
pos={int(r['pos37']) for r in csv.DictReader(open('results/drg_public_variant_mapping.tsv'),delimiter='\t')}
v=sorted(pos);import bisect
mapping={}
with gzip.open('inputs/hg19ToHg38.over.chain.gz','rt') as f:
    for l in f:
        a=l.split()
        if not a:continue
        if a[0]=='chain':
            _,_,ch,_,sd,t0,_,ch2,_,sd2,q0,_,_=a;active=ch=='chr18' and ch2=='chr18' and sd==sd2=='+';t=int(t0);q=int(q0)
        else:
            n=int(a[0])
            if active:
                for p in v[bisect.bisect_right(v,t):bisect.bisect_right(v,t+n)]:mapping.setdefault(p,set()).add(p-t+q)
            if len(a)==3:t+=n+int(a[1]);q+=n+int(a[2])
with open('results/drg_lift.tsv','w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['pos37','pos38']);w.writerows((p,next(iter(s))) for p,s in sorted(mapping.items()) if len(s)==1)
