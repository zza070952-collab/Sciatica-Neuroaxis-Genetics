from pathlib import Path
import hashlib,csv,tarfile,sys,shutil
root=Path.cwd();v=root/'drg_verified_2';files=['drg_coloc.tsv','drg_probe_retention.tsv','drg_model_QC.tsv','drg_design_qc.json','drg_instrument_eligibility.tsv','drg_public_probe_map.tsv','drg_qc_aggregates.json','full_cis_reconstructed.tsv.gz','drg_model_probes.tsv'];arts=[v/'results'/f for f in files]
arts += [root/'results'/f for f in ['Parisien_archive_checksum.json','drg_archive_members.tsv','ensembl_unresolved_id_audit.tsv']]
inputs=[root/'inputs'/f for f in ['DRG_matrix_eQTL.tar.gz','GSE78148_soft_retry.gz','MatrixEQTL_2.4.tar.gz','hgnc_complete_set.txt','phase3_source_positions.tsv.gz','regional_gwas.tsv.gz','hg19ToHg38.over.chain.gz','smr.zip']]+[v/'inputs/chr18_dbSnp155.bed.gz',v/'inputs/bigBedToBed.linux.x86_64.v385']
def hash(p):
    h=hashlib.sha256();m=hashlib.md5()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b);m.update(b)
    return p.relative_to(root),p.stat().st_size,m.hexdigest(),h.hexdigest()
with (v/'results/drg_verified_inputs_outputs.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(('server_relative_to_cis','bytes','MD5','SHA256'));w.writerows(hash(p) for p in inputs+arts)
arts.append(v/'results/drg_verified_inputs_outputs.tsv')
with tarfile.open(root/'cis_verified_small_results.tar.gz','x:gz') as t:
    for p in arts:t.add(p,arcname=p.name)
print(sum(p.stat().st_size for p in arts),'small aggregate bytes, no participant files')
