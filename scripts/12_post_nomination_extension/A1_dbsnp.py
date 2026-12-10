"""Fetch only the public primary chr18 placements of the tested markers (NCBI dbSNP)."""
from pathlib import Path
import sys,time,csv,urllib.request,json
x=Path(sys.argv[1]);snpfile=x/'results/locus/TXNL1_variant_crosswalk.tsv'
if snpfile.is_file():
    with snpfile.open() as f: ids={r['rsid'] for r in csv.DictReader(f,delimiter='\t')}
else:ids={'rs138954447','rs2658761','rs3760609','rs4608411','rs4801035','rs56094304','rs579636','rs582183','rs593190','rs596668','rs599550','rs72928359','rs784256'}
ids.add('rs681176')
op=urllib.request.build_opener(urllib.request.ProxyHandler({'https':sys.argv[2]} if len(sys.argv)>2 else {}))
rows=[]
for s in sorted(ids):
    url='https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/'+s[2:]
    cache=x/'work'/('A1_dbsnp_'+s+'.json')
    try:
        if not cache.exists():
            with op.open(url,timeout=10) as resp:data=resp.read(500000)
            json.loads(data);cache.write_bytes(data);time.sleep(.36)
        a=json.loads(cache.read_bytes());primary=a['primary_snapshot_data']['placements_with_allele']
        for seq,build in [('NC_000018.9','GRCh37'),('NC_000018.10','GRCh38')]:
            hits=[p for p in primary if p['seq_id']==seq]
            for p in hits:
                alleles=[v['allele']['spdi'] for v in p['alleles']]; poss={v['position']+1 for v in alleles};refs={v['deleted_sequence'] for v in alleles};alts={v['inserted_sequence'] for v in alleles}-refs
                rows.append(dict(rsid=s,build=build,seq=seq,position_1based=';'.join(map(str,sorted(poss))),ref=';'.join(sorted(refs)),non_reference_alleles=';'.join(sorted(alts)),n_local_placements=len(hits),nsnp_alleles=len(refs|alts),dbsnp_build=a['last_update_build_id'],url=url,status='OK' if len(poss)==len(refs)==len(hits)==1 else 'ambiguous'))
    except Exception as e:rows.append(dict(rsid=s,url=url,status='unavailable: '+str(e)))
with open(x/'results/locus/A1_dbSNP_placements.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['rsid','build','seq','position_1based','ref','non_reference_alleles','n_local_placements','nsnp_alleles','dbsnp_build','url','status'],delimiter='\t');w.writeheader();w.writerows(rows)
print(len(rows),'public dbSNP placements for',len(ids),'markers')
