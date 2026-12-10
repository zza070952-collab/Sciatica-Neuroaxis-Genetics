"""Prepare covariate-complete matrices privately on the server. Only aggregate diagnostics and variant/probe associations may leave."""
from pathlib import Path
import csv,gzip,json,re,collections,numpy as np,os
os.umask(0o077);I=Path('inputs');F=I/'private_drg';W=F/'model';W.mkdir(mode=0o700,exist_ok=True);R=Path('results')
def read(p):return list(csv.DictReader((gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)),delimiter='\t'))
def wr(p,rows,headers):
    with open(p,'w') as f:
        w=csv.DictWriter(f,fieldnames=headers,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def norm(cl):return re.sub(r'\.\d+$','',cl)
c=F/'IMPUTED_chr18';m=F/'MERGED';probes={r['cluster']:r for r in read(R/'drg_probe_retention.tsv') if r['retained_in_author_gene_expression']=='True'}
sources=read(I/'phase3_source_positions.tsv.gz'); assert len(sources)>10000
bypos=collections.defaultdict(set)
for a in sources:
    bypos[int(a['pos37'])].add((a['ref'],a['alt']))
mapping={};ambig=set();terms=set()
with open(c/'matrix_eQTL_SNPs.txt') as f:
    next(f)
    for line in f:terms.add(line.split(maxsplit=1)[0].split(':')[0])
with gzip.open(I/'chr18_dbSnp155.bed.gz','rt') as f:
    for l in f:
        v=l.rstrip('\n').split('\t');rs=v[3]
        if rs not in terms:continue
        if rs in mapping:ambig.add(rs)
        ref=v[4];alts=v[6].rstrip(',').split(',');pos=int(v[1])+1
        matches=[(r,a) for r,a in bypos.get(pos,[]) if r==ref and a in alts and len(r)==len(a)==1]
        # Bare rsIDs have no alleles in the author file. Signed direction remains unknown.
        proven=len(alts)==1 and len(matches)==1 and int(v[2])==pos
        mapping[rs]=dict(pos37=pos,ref=ref if proven else '',alt=alts[0] if proven else '',source=('dbSNP155_and_1000G_hg19' if proven else 'dbSNP155_position_only'))
for k in ambig:mapping.pop(k,None)
with open(c/'matrix_eQTL_Covs.txt') as f:
    ids=next(f).split()[1:];cov=[line.split() for line in f if line.strip()]
def num(v):
    try:return float(v)
    except ValueError:return np.nan
covstr=cov[2][0].lower();labels=('avg','avrg','av','ave','mean','avgexp','avexp','ge','geavg','meange','rin','pmi','batch','average')
covdescr=covstr if covstr in labels else 'unclassified_for_public_report'
cv=np.array([[num(v) for v in r[1:]] for r in cov]); assert cv.shape[0]==5
with open(c/'matrix_eQTL_SNPs.txt') as f:gn=next(f).split()[1:]
with open(m/'GE_pp0.txt') as f:en=next(f).split()[1:]
assert all(len(set(a))==len(a) for a in (ids,gn,en))
usable=[s for j,s in enumerate(ids) if s in gn and s in en and np.all(np.isfinite(cv[:,j]))];ic=[ids.index(s) for s in usable];ig=[gn.index(s) for s in usable];ie=[en.index(s) for s in usable]
snames=[f'unit_{i+1}' for i in range(len(usable))];x=cv[:,ic];assert np.linalg.matrix_rank(np.column_stack((np.ones(len(usable)),x.T)))==6
def table(path,heads):
    f=open(path,'w');a=csv.writer(f,delimiter='\t',lineterminator='\n');a.writerow(heads);return f,a
fo,wo=table(W/'cov.tsv',['variable']+snames)
for l,v in enumerate(x):wo.writerow(['cov'+str(l+1)]+list(v))
fo.close();fo,wo=table(W/'phenotypes.tsv',['probe']+snames);qsd={}
with open(m/'GE_pp0.txt') as f:
    next(f)
    for line in f:
        v=line.split();cl=norm(v[0])
        if cl in probes:
            y=np.array([num(v[j+1]) for j in ie]);assert np.all(np.isfinite(y)) and y.std()>0
            wo.writerow([cl]+list(y));qsd[cl]=float(np.std(y,ddof=1))
fo.close();positions={}
with open(m/'GE_pp0_pos.txt') as f:
    next(f)
    for line in f:
        v=line.split();cl=norm(v[0])
        if cl in probes:
            assert v[1]=='chr18' and v[2]==v[3];positions[cl]=int(v[2])
minp=min(positions.values())-1000000;maxp=max(positions.values())+1000000
stat=collections.Counter();infos=[];fo,wo=table(W/'geno.tsv',['variant_key']+snames);seen={}
with open(c/'matrix_eQTL_SNPs.txt') as f:
    next(f)
    for l,line in enumerate(f):
        v=line.split();key=v[0];a=key.split(':');rs=a[0];s=mapping.get(rs);compound=len(a)>=4 and a[1].isdigit()
        if compound and s and int(a[1])!=int(s['pos37']):stat['author_and_dbSNP_different_representation']+=1;s=None
        if s:pos=int(s['pos37']);source=s['source'];ref=s['ref'];alt=s['alt']
        elif compound:pos=int(a[1]);source='author_compound_variant_position';ref='';alt=''
        else:stat['bare_rsid_not_found_in_regional_dbSNP_reference']+=1;continue
        if compound and not ref:
            ma=[(r,b) for r,b in bypos.get(pos,[]) if {r,b}==set(a[2:4]) and len(r)==len(b)==1]
            if len(ma)==1:ref,alt=ma[0];source='author_pair_and_1000G_hg19'
        if pos<minp or pos>maxp:continue
        vals=np.array([num(v[1+j]) for j in ig]);ok=np.isfinite(vals);nn=int(sum(ok))
        if not nn or not set(vals[ok]).issubset({0,1,2}) or np.std(vals[ok])==0:stat['non_polymorphic_or_invalid']+=1;continue
        ac=float(np.nansum(vals));mac=min(ac,2*nn-ac);maf=mac/(2*nn)
        native=':'.join(a[2:4]) if compound else ''
        stable='V_'+str(l+1);wo.writerow([stable]+[('NA' if np.isnan(z) else int(z)) for z in vals])
        info=dict(variant_key=stable,raw_variant_id=key,rsid=rs,pos37=pos,position_source=source,public_ref=ref,public_alt=alt,author_unordered_alleles=native,counts_nonmissing=nn,counts_missing=len(usable)-nn,MAF=maf,MAC=int(mac),dosage_direction='UNKNOWN_NUCLEOTIDE',compound_ref_pair_matches_1000G=(set(a[2:4])=={ref,alt}) if compound and ref else '')
        infos.append(info);stat['region_supported_variant_records']+=1
fo.close();assert infos;wr(R/'drg_public_variant_mapping.tsv',infos,list(infos[0]))
probeinfo=[dict(probe=k,gene=g['gene'],gene_id=g['gene_id'],tss37=positions[k],sdY=qsd[k]) for k,g in probes.items()];wr(R/'drg_model_probes.tsv',probeinfo,list(probeinfo[0]))
qc=dict(complete_case_N=len(usable),covariate_rows_used='all five rows as archived; no inferred replacement',third_covariate_schema=covdescr,design_rank=6,df_if_mean_imputed=len(usable)-7,variant_eligibility=stat,reference_row_count=len(sources),reference_region='18:50500000-57000000 GRCh37',signed_analysis='BLOCKED: counted nucleotide not defined by source genotype file, including compound rsIDs',limitations='an unresolved bare SNP ID with no query-region reference hit cannot be proven absent from the cis region; all mappable cis rows retained')
(R/'drg_design_qc.json').write_text(json.dumps(qc,indent=2));print(json.dumps(qc))
