"""Summarize unresolved bare IDs using publication order for coverage diagnostics only. Never infer an association coordinate."""
from pathlib import Path
import csv,json,bisect,collections
R=Path('results');mapped={r['raw_variant_id']:int(r['pos37']) for r in csv.DictReader(open(R/'drg_public_variant_mapping.tsv'),delimiter='\t')};genes={r['gene']:int(r['tss37']) for r in csv.DictReader(open(R/'drg_model_probes.tsv'),delimiter='\t')}
allpos=[];missing=[]
with open('inputs/private_drg/IMPUTED_chr18/matrix_eQTL_SNPs.txt') as f:
    next(f)
    for j,l in enumerate(f):
        key=l.split(maxsplit=1)[0];z=key.split(':');pos=mapped.get(key) or (int(z[1]) if len(z)>=4 and z[1].isdigit() else None)
        if pos is not None:allpos.append((j,pos))
        else:missing.append(j)
indices=[a for a,p in allpos];order_violation=sum(b[1]<a[1] for a,b in zip(allpos[:-1],allpos[1:]));stats={}
for g,t in genes.items():
    low,high=t-1000000,t+1000000;inside=boundary=wide=0
    for ix in missing:
        k=bisect.bisect(indices,ix)
        if k==0 or k==len(allpos):continue
        p1,p2=allpos[k-1][1],allpos[k][1]
        if p2<p1:continue
        if p1>=low and p2<=high:inside+=1
        elif p1<=high and p2>=low:boundary+=1
    stats[g]={'unplaced_variants_between_two_located_rows_both_inside_cis':inside,'unplaced_rows_between_markers_straddling_cis_boundary':boundary}
(R/'drg_unmapped_order_audit.json').write_text(json.dumps(dict(rows_with_coordinate_anchors=len(allpos),rows_without_embedded_or_mapped_position=len(missing),local_reverse_adjacent_anchor_steps=order_violation,counts_by_gene=stats,interpretation='flanking sequence positions audit coverage only; no imputed coordinates, inferred alleles or added association tests'),indent=2))
