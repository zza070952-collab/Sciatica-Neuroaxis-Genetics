"""Parse archived A1/A2/B code; replay the existing validation only in an isolated fresh folder."""
import argparse, ast, csv, hashlib, os, shutil, subprocess, tempfile, time
from pathlib import Path

def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser()
    for n in ['project','archived','audit-parent','rscript','validator-python']:p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();root=a.project.resolve();src=a.archived.resolve();audit=a.audit_parent.resolve()
    assert src.parent==root/'results' and audit.parent.parent==root/'results'
    assert 'publication_package_' in audit.parent.name and audit.name=='audit'
    temp=Path(tempfile.mkdtemp(prefix='extension_check_',dir=str(audit)));dest=temp/'results/drg'
    dest.mkdir(parents=True);(temp/'logs').mkdir()
    rows=[];inputs={}
    def add(stage,file,msg):
        rows.append((stage,str(file),'PASS',msg))
    scripts=src/'scripts'
    for r in sorted(scripts.glob('[AB]*.R')):
        subprocess.run([str(a.rscript),'--vanilla','-e','invisible(parse(file=commandArgs(TRUE)[1]))',str(r)],check=True,capture_output=True,text=True)
        add('R parse (not executed)',r.name,'source sha256='+digest(r))
    for sh in sorted(scripts.glob('[AB]*.sh')):
        subprocess.run(['bash','-n',str(sh)],check=True,capture_output=True)
        add('bash -n (not executed)',sh.name,'source sha256='+digest(sh))
    for py in sorted(scripts.glob('[AB]*.py')):
        ast.parse(py.read_text(encoding='utf-8'),filename=py.name);add('Python AST (not executed)',py.name,'source sha256='+digest(py))
    sr=src/'results/drg'
    files=[sr/n for n in ['DRG_MAGMA_gene_property_all.tsv','DRG_donor_celltype_counts.tsv','DRG_gene_covar.tsv.gz','DRG_dataset_qc.tsv']]
    files+=sorted(sr.glob('B_*.gsa.out'))
    for path in files:
        inputs[path]=digest(path);shutil.copyfile(path,dest/path.name)
    for rel in ['logs/B_commands.tsv']:
        path=src/rel;inputs[path]=digest(path);shutil.copyfile(path,temp/rel)
    marker=root/'results/phase3_final/09_singlecell/DRG_cluster_marker_scores.tsv';inputs[marker]=digest(marker)
    env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env['OPENBLAS_NUM_THREADS']='1';env['LD_LIBRARY_PATH']=str(a.validator_python.parent.parent/'lib')+':'+env.get('LD_LIBRARY_PATH','')
    r=subprocess.run([str(a.validator_python),str(scripts/'B_validate.py'),str(root),str(temp)],env=env,capture_output=True,text=True)
    (temp/'logs/validate_stdout.txt').write_text(r.stdout);(temp/'logs/validate_stderr.txt').write_text(r.stderr)
    if r.returncode:raise RuntimeError(r.stderr)
    assert 'PASS 13 official one-sided estimable models; 3 official failed model(s) preserved.' in r.stdout
    add('replay on isolated copied aggregates','B_validate.py',r.stdout.splitlines()[0])
    for n in ['DRG_output_crosschecks.tsv','DRG_class_eligibility.tsv','DRG_LODO_summary.tsv']:
        assert digest(dest/n)==digest(sr/n),n
        add('reproduced output SHA-256',n,digest(sr/n))
    for path,h in inputs.items():assert digest(path)==h
    add('source protection','archived audit inputs',f'{len(inputs)} consumed files unchanged; copied small aggregate / GSA tables only; no full GWAS, donor raw counts or genotype matrices copied.')
    with (temp/'extension_syntax_smoke.tsv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['scope','file','status','verification']);w.writerows(rows)
    print('AUDIT_LOCATION='+str(temp));print('CHECKS='+str(len(rows)));print(r.stdout.strip())
if __name__=='__main__':main()
