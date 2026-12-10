"""Only emit aggregate structural schema or whitelisted assay columns. Never export donor/sample IDs or per-person values."""
import pathlib as P,gzip,json,csv,re,collections,hashlib
I=P.Path('inputs');D=I/'private_drg';R=P.Path('results')
sel=['MERGED/GE_pp0.txt','MERGED/GE_pp0_pos.txt','IMPUTED_chr18/matrix_eQTL_Covs.txt','IMPUTED_chr18/matrix_eQTL_SNPs.txt']; allowed={'gene','snp','chr','chromosome','start','end','position','pos','id','probe','geneid','strand','left','right','symbol','geneid','genename','genestart','geneend','genebp','p1','p2','pc1','pc2','age','gender','sex','eig1','eig2','snpid','average','mean','geneexpression','meanexpression','globalexpression'}
def role(v):
    low=re.sub('[^a-z0-9]','',v.lower())
    if low in allowed:return low
    if re.search(r'^(TC|PSR|JUC|HTA)\d+',v):return 'ARRAY_PROBE_ID'
    if re.match('^rs[0-9]+',v):return 'DBSNP_ID'
    if re.match('^chr[0-9]+$',v):return 'CHROMOSOME'
    if re.match('^[-+0-9.e]+$',v):return 'NUMERIC'
    if low.startswith('eig') or low.startswith('pc'):return 'PC_LABEL'
    if 'expr' in low or 'mean' in low or 'aver' in low:return 'EXPRESSION_LABEL'
    return 'REDACTED'
out={}
for fn in sel:
    with open(D/fn) as f:
        rows=[l.strip().split() for _,l in zip(range(12),f)]
    out[fn]={'n_fields_first_row':len(rows[0]),'n_fields_second_row':len(rows[1]),'header_structural_types':[role(x) for x in rows[0][:6]],'first_column_structural_types':[role(x[0]) for x in rows],'data_row_structural_types':[role(x) for x in rows[1][:5]],'N_whitespace_rows_sampled':len(rows)}
geo=I/'GSE78148_soft_retry.gz'; gs={r['gene_id']:r for r in csv.DictReader(open(R/'regional_gene_coordinates.tsv'),delimiter='\t')}
keys={}
for gid,g in gs.items():
    for k in [g['hg19_symbol'],g['gene']]:keys[k]=gid
if (I/'hgnc_complete_set.txt').exists():
    aliases=collections.defaultdict(set)
    for row in csv.DictReader(open(I/'hgnc_complete_set.txt'),delimiter='\t'):
        gid=row.get('ensembl_gene_id'); gid=gid or ''
        for s in [row.get('symbol','')]+[s for k in ['alias_symbol','prev_symbol'] for s in (row.get(k) or '').split('|')]:
            if s:aliases[s].add(gid or row.get('hgnc_id',''))
    for sym,ids in aliases.items():
        if len(ids)==1 and list(ids)[0] in gs:keys.setdefault(sym,list(ids)[0])
det=collections.defaultdict(set);headers=[]
with gzip.open(geo,'rt',errors='replace') as f:
    for l in f:
        if l.startswith('!platform_table_begin'):headers=next(f).strip().split('\t');break
    for l in f:
        if l.startswith('!platform_table_end'):break
        v=l.rstrip('\n').split('\t')
        if len(v)<15 or v[4]!='chr18':continue
        for sym in re.split(r'\s*[/;,|]+\s*',v[13]):
            if sym in keys and re.fullmatch(r'TC[0-9]+\.hg(?:\.\d+)?',v[3]):
                det[keys[sym]].add((v[3],sym,v[4],v[5],v[7],v[10],v[11]))
out['GEO_platform_headers']=headers
out['GEO_genes_with_probe']=len(det)
with open(R/'drg_public_probe_map.tsv','w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow('gene_id gene cluster platform_symbol chr reference strand start end'.split())
    for gid,arr in det.items():
        for info in sorted(arr):w.writerow([gid,gs[gid]['gene'],*info])
(R/'drg_redacted_schema.json').write_text(json.dumps(out,indent=2))
