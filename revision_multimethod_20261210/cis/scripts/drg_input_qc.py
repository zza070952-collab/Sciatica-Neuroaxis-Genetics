import pathlib as P,json,csv,gzip,re,collections
import numpy as np
D=P.Path('inputs/private_drg');M=D/'MERGED';C=D/'IMPUTED_chr18';R=P.Path('results')
def sanitize(s):return re.sub(r'\.\d+$','',s)
probes={r['cluster']:r for r in csv.DictReader(open(R/'drg_public_probe_map.tsv'),delimiter='\t')}
nm=[];hits={};pos={};pcount=0
with open(M/'GE_pp0.txt') as f:
    names=next(f).split()[1:]; total=np.zeros(len(names)); valid=np.zeros(len(names))
    for line in f:
        v=line.split();pcount+=1;vals=np.array([float(z) if z not in ('NA','NaN','.') else np.nan for z in v[1:]]);mask=np.isfinite(vals);total[mask]+=vals[mask];valid[mask]+=1
        cl=sanitize(v[0])
        if cl in probes:hits[cl]=dict(coefficient_of_variation=np.nanstd(vals,ddof=1)/np.nanmean(vals),expression_variance=np.nanvar(vals,ddof=1),nonmissing_expression=int(np.sum(mask)))
with open(M/'GE_pp0_pos.txt') as f:
    header=next(f)
    for l in f:
        v=l.split();cl=sanitize(v[0])
        if cl in probes:pos[cl]=(v[1],int(v[2]),int(v[3]))
with open(C/'matrix_eQTL_Covs.txt') as f:
    cohead=next(f).split()[1:]; rows=[z.split() for z in f if z.strip()]
with open(C/'matrix_eQTL_SNPs.txt') as f:ghead=next(f).split()[1:]
assert all(len(set(v))==len(v) for v in [names,cohead,ghead])
ix=[cohead.index(x) for x in names if x in cohead and x in ghead];iy=[names.index(x) for x in names if x in cohead and x in ghead]
q=[];vvs=[]
for row in rows:
    ty='REDACTED_UNKNOWN_COVARIATE'
    s=row[0].lower()
    if s in ('sex','gender','age') or re.fullmatch('(pc|pca|eig|ev)[_ -]?[12]',s):ty=s
    for keyword,tag in [('aver','expression_average'),('mean','mean'),('exp','expression'),('intens','intensity'),('met','metric'),('rma','RMA'),('rle','RLE'),('snr','SNR'),('med','median'),('race','ancestry'),('rna','rna'),('pmi','PMI')]:
        if keyword in s:ty=tag;break
    vv=np.array([float(r) if re.fullmatch(r'-?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?',r) else np.nan for r in row[1:]])[ix];vvs.append(vv);m=total[iy]/valid[iy];good=np.isfinite(vv)
    q.append(dict(covariate_schema_class=ty,n_numeric=int(sum(good)),n_other=int(sum(~good)),corr_with_sample_mean_in_retained_probe_matrix=np.corrcoef(vv[good],m[good])[0,1] if sum(good)>2 else None,match_sample_mean=np.allclose(vv[good],m[good],rtol=1e-4,atol=1e-4),n_levels_numeric=len(np.unique(vv[good]))))
vv=np.array(vvs).T;ok=np.isfinite(vv).all(axis=1);rr=np.linalg.matrix_rank(np.column_stack([np.ones(sum(ok)),vv[ok]]))
for cl,g in probes.items():
    g.update(hits.get(cl,{}),retained_in_author_gene_expression=cl in hits,author_position=pos.get(cl),in_positions=cl in pos)
with open(R/'drg_probe_retention.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for g in probes.values() for k in g)),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(probes.values())
out=dict(matched_before_covariate_QC=len(ix),expression_header_N=len(names),genotype_header_N=len(ghead),covariates_header_N=len(cohead),published_retained_gene_probes=36552,archive_gene_probes=pcount,covariates=q,all_covariate_complete_count=int(sum(ok)),design_rank_including_intercept=int(rr),design_columns_including_intercept=vv.shape[1]+1,retained_target_probes=list(hits),n_donors_claim_boundary='matched specimen IDs; independent donors as identified by source study, no unrelatedness assumption recomputed')
(R/'drg_qc_aggregates.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
