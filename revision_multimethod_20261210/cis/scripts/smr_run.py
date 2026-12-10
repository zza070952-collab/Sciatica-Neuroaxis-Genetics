import pathlib as P, csv, gzip, json, subprocess as S, math, os,zipfile
D=P.Path.cwd();I=D/'inputs';R=D/'results';W=D/'smr_work';W.mkdir(exist_ok=True);O=D/'logs'
def read(p):return list(csv.DictReader((gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)),delimiter='\t'))
def wr(path,rows,cols):
    with open(path,'w') as f:
        w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore',delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def run(args,log):
    with open(log,'w') as f:return S.run([str(x) for x in args],stdout=f,stderr=S.STDOUT,env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}).returncode
archive=zipfile.ZipFile(I/'smr.zip');members=[a for a in archive.infolist() if not a.is_dir() and not a.filename.startswith('__') and ('smr' in a.filename.split('/')[-1].lower()) and '.txt' not in a.filename.lower() and a.file_size>1000000];print([(a.filename,a.file_size) for a in members],flush=True)
assert len(members)==1;smr=W/'smr';smr.write_bytes(archive.read(members[0]));smr.chmod(0o700)
coords={r['gene_id']:r for r in read(R/'regional_gene_coordinates.tsv')};gr37={g['id']:g for g in json.loads((I/'ensembl37.json').read_text())}
ld={r['rsid']:r for r in read(I/'LD_build_map.tsv')};ref=I/'LD_region';raw_g=read(I/'regional_gwas.tsv.gz');ma=W/'gwas.ma'
gwrows=[]
for r in raw_g:
    a=ld.get(r['rsid'])
    if a and a['pos38']==r['position'] and {a['a1'],a['a2']}=={r['effect_allele'],r['ref']}:
        gwrows.append(dict(SNP=r['rsid'],A1=r['effect_allele'],A2=r['ref'],freq=r['EAF'],b=r['beta'],se=r['se'],p=r['p'],N=375862))
counts={}
for r in gwrows:counts[r['SNP']]=counts.get(r['SNP'],0)+1
gwrows=[r for r in gwrows if counts[r['SNP']]==1];gwset=set(r['SNP'] for r in gwrows)
wr(ma,gwrows,'SNP A1 A2 freq b se p N'.split())
all_out=[];all_gate=[]
for gf in sorted(R.glob('*_SMR_gate.tsv')):
    gates=read(gf);q=gf.name.split('_')[0];wd=W/q;wd.mkdir(exist_ok=True);fl=[];dct={}
    for g in gates:
        g['SMR_status']='NOT_ELIGIBLE';all_gate.append(g)
        if g['stage']!='ELIGIBLE_PENDING_SIGNED_LD_CHECK':continue
        gid=g['gene_id'];top=g['top_qtl_full_rsid'];hs=read(D/'harmonized'/(gid+'__'+q+'.tsv.gz'))
        rows=[]
        for r in hs:
            a=ld.get(r['rsid'])
            if a and r['rsid'] in gwset and r['position']==a['pos38'] and {a['a1'],a['a2']}=={r['ref'],r['alt']}:
                rows.append(dict(Chr=18,SNP=r['rsid'],Bp=a['bp37'],A1=r['alt'],A2=r['ref'],Freq=r['q_eaf'],Beta=r['q_b'],se=r['q_se'],p=r['q_p']))
        if not any(r['SNP']==top for r in rows):g['SMR_status']='TOP_INSTRUMENT_ABSENT_OR_UNALIGNED_IN_EUR_LD';continue
        ep=wd/(gid+'.esd');wr(ep,rows,'Chr SNP Bp A1 A2 Freq Beta se p'.split());a=gr37[gid]
        fl.append(dict(Chr=18,ProbeID=gid,GeneticDistance=0,ProbeBp=a['start'] if a['strand']==1 else a['end'],Gene=g['gene'],Orientation='+' if a['strand']==1 else '-',PathOfEsd=str(ep)))
        g['SMR_status']='SUBMITTED_TO_OFFICIAL_SMR';g['n_allele_position_matched_for_smr']=len(rows);dct[gid]=g
    if not fl:continue
    flist=wd/'eqtl.flist';wr(flist,fl,'Chr ProbeID GeneticDistance ProbeBp Gene Orientation PathOfEsd'.split());besd=wd/'eqtl';out=wd/'smr'
    cr=run([smr,'--eqtl-flist',flist,'--make-besd','--cis-wind','2000','--out',besd],O/(q+'.besd.log'))
    if cr or not besd.with_suffix('.besd').exists():
        for g in dct.values():g['SMR_status']='BESD_FAILED_CHECK_LOG'
        continue
    sr=run([smr,'--bfile',ref,'--gwas-summary',ma,'--beqtl-summary',besd,'--peqtl-smr','5e-8','--cis-wind','2000','--thread-num','1','--out',out],O/(q+'.smr.log'))
    p=out.with_suffix('.smr')
    if sr or not p.exists():
        for g in dct.values():g['SMR_status']='OFFICIAL_SMR_FAILED_OR_NO_OUTPUT'
        continue
    with open(p) as fp:
        col=next(fp).split()
        for line in fp:
            v=dict(zip(col,line.split()));g=dct[v.get('ProbeID',v.get('probeID'))]; g['SMR_status']='COMPLETED' if v.get('p_HEIDI') not in (None,'NA','nan') else 'SMR_COMPLETE_HEIDI_UNAVAILABLE'
            if v.get('topSNP',v.get('SNP'))!=g['top_qtl_full_rsid']:
                g['SMR_status']+=';SMR_INTERNAL_TOP_DIFFERS';v['top_check']='p_from_effect_SE_or_LD_QC_may_change_selected_tool'
            all_out.append({**g,**v})
    for g in dct.values():
        if g['SMR_status']=='SUBMITTED_TO_OFFICIAL_SMR':g['SMR_status']='NOT_RETAINED_BY_OFFICIAL_SMR_QC'
    vals=[x for x in all_out if x['dataset_id']==q and x.get('p_SMR') not in (None,'NA')];vals.sort(key=lambda x:float(x['p_SMR']))
    m=len(dct);last=1.
    for k in range(len(vals)-1,-1,-1):
        x=vals[k];last=min(1.,last,float(x['p_SMR'])*m/(k+1));x['BH_within_tissue_all_submitted']=last;x['BH_denominator']=m
wr(R/'instrument_eligibility.tsv',all_gate,list(dict.fromkeys(key for row in all_gate for key in row)))
wr(R/'smr_heidi_all_eligible.tsv',all_out,list(dict.fromkeys(key for row in all_out for key in row)) or ['dataset_id','gene_id','p_SMR','p_HEIDI','status'])
print('full instrument eligibility',len(all_gate),'official SMR outputs',len(all_out),flush=True)
