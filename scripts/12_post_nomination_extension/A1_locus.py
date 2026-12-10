"""Post hoc chr18 regional evidence, on production data. cwd = isolated extension; old inputs are read only."""
from pathlib import Path
import csv,gzip,sys,subprocess,hashlib,shlex,json,itertools,collections,os
import numpy as np
import pandas as pd
import openpyxl
X=Path.cwd(); R=X.parents[1]; W=X/'work'; O=X/'results/locus'; L=X/'logs'; I=X/'inputs_manifest'
for p in [W,O,L,I]:p.mkdir(parents=True,exist_ok=True)
P=R/'results/phase3_final'; N='NA'; doc='10.1038/s41467-024-55326-3'; link='https://pmc-oa-opendata.s3.amazonaws.com/PMC11814113.1/41467_2024_55326_MOESM3_ESM.xlsx'
def filetab(f):return pd.read_csv(f,sep='\t')
def save(rows,name):
    d=pd.DataFrame(rows);d.to_csv(O/name,sep='\t',index=False,na_rep='NA');return d
def run(args,log):
    print('CMD',shlex.join([str(v) for v in args]),flush=True)
    with open(L/log,'w') as fd:subprocess.run(list(map(str,args)),stdout=fd,stderr=subprocess.STDOUT,check=True)
def unique(m):return list(dict.fromkeys(m))
wb=openpyxl.load_workbook(W/'A1_Stanaway.xlsx',read_only=True,data_only=True)
def hit(sheet,hd,field,allow):
    rows=wb[sheet].values;h=None
    for i,r in enumerate(rows,1):
        if i==hd:h=r
        if i<=hd:continue
        d=dict(zip(h,r))
        if str(d.get(field)) in allow:yield i,d
prior=[];refs={}
# Anchor the convention to the explicit phenotype, effect allele, OR and EAF in the published article:
# rs12533005: C, OR 0.96, EAF 0.39. The EUR A1 dose frequency is the upper reported meta stratum value.
anchor=next(hit('GWAS_sig_multi_ancestry',4,'rsid',{'rs12533005'}))[1]
anchor_eur=next(hit('GWAS_sig_EUR_ancestry',4,'rsid',{'rs12533005'}))[1]
assert anchor['a1']==anchor_eur['a1']=='C' and round(np.exp(anchor['effect']),2)==.96 and round(anchor['freq1'],2)==.39
assert round(anchor_eur['freq1'],4)==round(anchor['freqmax'],4) and anchor_eur['beta']<0
def record(sheet,num,row,ancestry,role,rs,phen='chronic back pain (MVP)',doi=doc,**kw):
    prior.append(dict(paper='Stanaway et al. (2025)' if doi==doc else 'UK Biobank neck/shoulder study (2025)',doi=doi,source=link if doi==doc else 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12026381/',supplement=num,sheet=sheet,row=row,phenotype=phen,ancestry=ancestry,role=role,rsid=rs,**kw))
for j,d in hit('GWAS_sig_EUR_ancestry',4,'rsid',{'rs599550','rs784256'}):
    record('GWAS_sig_EUR_ancestry',3,j,'European','MVP EUR association; signed effect reported for a1',d['rsid'],build='GRCh38',position=d['pos'],EA=d['a1'],OA=d['a2'],beta=d['beta'],SE=d['se'],P=d['p'],EAF=d['freq1'],context='GWAS',region_id=65)
for j,d in hit('Prior_bp_multi_ancestry_results',4,'rsid',{'rs596668'}):
    record('Prior_bp_multi_ancestry_results',12,j,'MVP multi-ancestry','MVP meta-analysis at a previously published marker (not original UKB effect)',d['rsid'],build='GRCh38',position=d['pos'],EA=d['a1'],OA=d['a2'],beta=d['effect'],SE=d['se'],P=d['p'],EAF=d['freq1'],gene=d['Loci_Genes'],context='GWAS')
for d in prior:refs[d['rsid']]=d
for j,d in hit('Prior_bp_GWAS_lead_vars',4,'Loci_Lead_SNPs',{'rs596668'}):
    record('Prior_bp_GWAS_lead_vars',11,j,'see original study','Prior study catalogued in Stanaway; not MVP lead',d['Loci_Lead_SNPs'],phen=d['Phenotype'],gene=d['Loci_Genes'],context='previously named genes',note='Tsepilov et al.; PMID 32587327; doi:10.1038/s42003-020-1051-9')
for j,d in hit('EUR_ancestry_FUMA_leadSNPs',5,'rsID',{'rs599550'}):
    record('EUR_ancestry_FUMA_leadSNPs',21,j,'European','FUMA risk-region lead',d['rsID'],build='GRCh37',position=d['pos'],gene=d['gene_in_near'],P=d['p'],region_id=d['GenomicLocus'],context='near gene',note='IndSigSNPs: '+d['IndSigSNPs'])
for j,d in hit('EUR_ancestry_FUMA_genes',5,'symbol',{'TXNL1','TCF4'}):
    record('EUR_ancestry_FUMA_genes',24,j,'European','gene mapping: IndSigSNPs is a locus/LD index, not necessarily the assayed eQTL',d['IndSigSNPs'],build='GRCh37',gene=d['symbol'],ensembl=d['ensg'],region_id=d['GenomicLocus'],context=d['eqtlMapts'],n_eqtl_map=d['eqtlMapSNPs'],min_eqtl_p=d['eqtlMapminP'],min_eqtl_q=d['eqtlMapminQ'],gene_mapping_minGWASP=d['minGwasP'],gene_mapping_direction_code=d['eqtlDirection'],note='Mapping gene interval '+str(d['start'])+'-'+str(d['end'])+'; gene-level summary; SNP-specific eQTL beta not reported.')
assert not list(hit('multi_ancestry_FUMA_genes',5,'symbol',{'TXNL1'}))
for j,d in hit('Bjorn_nom_replic_EUR_ancestry',5,'rsid',{'rs599550'}):
    record('Bjorn_nom_replic_EUR_ancestry',9,j,'European meta-analysis','Bjornsdottir comparator summary, not strict-sciatica replication',d['rsid'],phen='Dorsalgia',build='GRCh38',position=d['Pos'],EA=d['EA'],OA=d['OA'],OR=d['Meta-OR'],P=d['Meta-p'],EAF=d['EAF']/100,note='EAF source units percent; not MVP EUR discovery beta')
record('Table 2 (locus rank 4); section 3.4','main',4,'white-British','index variant near TCF4; TXNL1 is one of several chromatin interaction annotations','rs4608411',doi='10.1097/PR9.0000000000001267',phen='neck or shoulder pain',build='GRCh37 (confirmed below against genomic reference)',position=52824637,EA='C',OA='T',EAF=.67,beta=-.005,P=8.20e-9,gene='TCF4; TXNL1 (interaction annotation)',note='Does not assign the GWAS effect to TXNL1.')
refs['rs4608411']=prior[-1];save(prior,'Prior_TXNL1_evidence.tsv')
cl=filetab(P/'06_coloc/coloc_all.tsv');cs=filetab(P/'06_coloc/susie_coloc.tsv')
cc=cl[cl.gene_symbol=='TXNL1'];su=cs[cs.gene_symbol=='TXNL1']
roles=collections.defaultdict(list)
for s,x in refs.items():roles[s].append(x['role'])
for _,d in cc.iterrows():
    for v,k in [('lead_gwas','GWAS lead among harmonized cis SNPs'),('lead_qtl','QTL lead')]:
        roles[d[v]].append(d.context+' '+k)
for _,d in su.iterrows():
    for v in ['hit1','hit2']:
        if pd.notna(d[v]):roles[d[v]].append(d.context+' SuSiE '+v)
tw0=filetab(P/'05_twas/twas_all_results.tsv')
for _,d in tw0[(tw0.trait=='SCIATICA')&(tw0.gene_name=='TXNL1')&(tw0.tissue=='Muscle_Skeletal')].iterrows():
    for col,lab in [('BEST.GWAS.ID','top model-window GWAS SNP'),('EQTL.ID','model top eQTL')]:roles[d[col]].append('skeletal-muscle FUSION '+lab)
ids=sorted(roles); print('TARGETS',ids,flush=True)
fu=R/'work/software/phase3_twas/LDREF/1000G.EUR.18';ma=R/'work/software/phase3_magma/g1000_eur/g1000_eur'
mapping={};maps={}
for label,ref in [('FUSION_EUR',fu),('MAGMA_EUR',ma)]:
    m=collections.defaultdict(list)
    with open(str(ref)+'.bim','rb') as f:
        desired={v.encode() for v in ids}
        for ln in f:
            if not ln.startswith(b'18\t') and not ln.startswith(b'18 '):continue
            a=ln.split()
            if a[1] in desired:m[a[1].decode()].append([x.decode() for x in a])
    maps[label]=m
    for s,a in m.items():
        if len(a)==1:
            _,_,_,pos,a1,a2=a[0]
            if s in mapping:assert set(mapping[s][1:])=={a1,a2} and int(pos)==mapping[s][0]
            mapping[s]=(int(pos),a1,a2)
lo37=min(mapping[s][0] for s in ['rs4608411','rs599550','rs596668','rs784256','rs579636','rs582183'] if s in mapping)-250000
hi37=max(mapping[s][0] for s in ['rs4608411','rs599550','rs596668','rs784256','rs579636','rs582183'] if s in mapping)+250000
harm=filetab(R/'work/phase3_final/coloc/harmonized/TXNL1__QTD000021.tsv.gz')
sel={}; local={}
for trait in ['SCIATICA','LDH']:
    path=R/f'results/phase2/01_gwas_qc_rescue/{trait}_R13.gent_qc.tsv.gz';print('READ',path,flush=True)
    # Stream a bounded genomic window without loading the full endpoint into memory.
    cache=W/f'A1_{trait}_chr18_QCparent.tsv'
    with cache.open('w') as dest:
        z=subprocess.Popen(['gzip','-cd',path],stdout=subprocess.PIPE)
        x=subprocess.run(['awk','-F','\t','NR==1 || ($2==18 && $3>=53000000 && $3<=59000000)'],stdin=z.stdout,stdout=dest)
        z.stdout.close();assert z.wait()==x.returncode==0
    reg=filetab(cache);local[trait]=reg;sel[trait]=reg[reg.rsid.isin(ids)].copy()
    # Independently compare all exact records against the formal Phase 3 input. Search all chromosomes
    # for duplicates at the focal rsIDs, not just the window. EAF exists only in the QC parent.
    path3=R/f'work/phase3_final/gwas_formats/{trait}.metaxcan.tsv.gz'
    cache3=W/f'A1_{trait}_phase3_verified.tsv'
    expr='NR==1 || $2 ~ /^('+'|'.join(ids)+')$/'
    with cache3.open('w') as dest:
        z=subprocess.Popen(['gzip','-cd',path3],stdout=subprocess.PIPE)
        x=subprocess.run(['awk','-F','\t',expr],stdin=z.stdout,stdout=dest)
        z.stdout.close();assert z.wait()==x.returncode==0
    v3=filetab(cache3); sel3=sel[trait]
    assert sorted(sel3.rsid)==sorted(v3.rsid) and v3.rsid.is_unique
    check=sel3.merge(v3,on=['rsid','chr','position','ref','effect_allele'],validate='one_to_one',suffixes=('_qc','_phase3'))
    assert len(check)==len(sel3) and all(np.array_equal(check[k+'_qc'],check[k+'_phase3']) for k in ['beta','se','p'])
    print('FORMAL PHASE3',trait,len(check),'exact key/beta/se/P; EAF from documented upstream QC parent. Release symlink resolves:',(R/'raw/gwas'/('finngen_R13_M13_'+('SCIATICA' if trait=='SCIATICA' else 'LUMBAR_PROLAPSE')+'.gz')).is_file(),flush=True)
cross=[]
for s in ids:
    ri=dict(rsid=s,role='; '.join(roles[s]),position37=mapping[s][0] if s in mapping else None,finngen_source='phase3 metaxcan file checked against its endpoint-derived QC parent for key, beta, SE and P; ALT frequency from parent; original endpoint path unresolved')
    for b,dd in maps.items():
        a=dd.get(s,[]);ri[b+'_A1']=a[0][4] if len(a)==1 else None;ri[b+'_A2']=a[0][5] if len(a)==1 else None
    for trait in sel:
        rows=sel[trait][sel[trait].rsid==s];unique38=len(rows)==1
        if unique38:
            d=rows.iloc[0]
            if 'position38' in ri:assert ri['position38']==d.position and ri['ALT']==d.effect_allele and ri['REF']==d.ref
            ri.update(position38=d.position,ALT=d.effect_allele,REF=d.ref)
            for c in ['beta','se','p','EAF']:ri[trait+'_'+c]=d[c]
        ri[trait+'_qc_records']=len(rows)
    alleles={ri.get('REF'),ri.get('ALT')}
    pairmatch=(s in mapping and len(alleles)==2 and set(mapping[s][1:])==alleles)
    code='matched, biallelic nonpalindromic' if pairmatch and alleles not in [{'A','T'},{'C','G'}] else ('palindromic: no signed allele crosswalk' if pairmatch else 'missing or mismatched/unresolved reference')
    ri['alignment']=code
    if s in refs:
        a=refs[s];ri.update(external_study=a['paper'],external_phenotype=a['phenotype'],external_ancestry=a['ancestry'],external_effect_allele=a.get('EA'),external_other_allele=a.get('OA'),external_beta_reported=a.get('beta'),external_p=a.get('P'))
        posok=a.get('position')==ri.get('position38' if a['build']=='GRCh38' else 'position37')
        if posok and set([a.get('EA'),a.get('OA')])==alleles and code.startswith('matched') and a.get('beta') is not None:
            ri['external_beta_on_FinnGen_ALT']=float(a['beta'])*(1 if ri['ALT']==a['EA'] else -1);ri['external_alignment']='verified coordinate + pair; to FinnGen ALT'
        else:ri['external_alignment']='not uniquely reconciled'
    cross.append(ri)
cw=save(cross,'TXNL1_variant_crosswalk.tsv').set_index('rsid')
core=['rs4608411','rs599550','rs596668','rs784256','rs579636','rs582183']
lo38=int(cw.loc[core].position38.min()-250000);hi38=int(cw.loc[core].position38.max()+250000)
print('region',lo37,hi37,lo38,hi38,flush=True)
reg=local['SCIATICA'].query('@lo38<=position<=@hi38').sort_values('p')
print('lead (region, QC set)',reg.iloc[0].to_dict(),flush=True)
if reg.iloc[0].rsid not in ids:print('NB: full region lead differs from prespecified/harmonized targets',flush=True)
geneann=pd.read_csv(R/'work/software/phase3_magma/NCBI37.3/NCBI37.3.gene.loc',sep=r'\s+',names=['Entrez','chr','start','end','strand','gene'],dtype={'chr':str})
geneann=geneann.query('chr=="18" and start<=@hi37 and end>=@lo37')
mg=filetab(P/'03_magma/gene_results.tsv').query('analysis=="primary"')
tw=filetab(P/'05_twas/twas_all_results.tsv')
jo=filetab(P/'05_twas/conditional_joint_results.tsv')
# The annotation provides absolute build-37 spans; FUSION P0/P1 are not used as gene assembly coordinates.
syms=set(geneann.gene)
# FUSION coordinates correspond to GTEx v8: transcript model intervals. Set union if genuinely overlapping build 38.
model_tx=tw[(tw.gene_name=='TXNL1')].iloc[0]
print('FUSION TXNL1 P0/P1',model_tx.P0,model_tx.P1,flush=True)
# Cross-check both independent gene model anchors against their exact corresponding GRCh37 ends
# in the EUR FUMA supplement, projected by the directly observed shifted positions of local
# rsIDs on both sides of this span. Do NOT infer assembly from falling inside a wide window.
fanchors=[]
for j,d in hit('EUR_ancestry_FUMA_genes',5,'symbol',{'TXNL1','TCF4'}):
    end=d['end'];u=tw[tw.gene_name==d['symbol']]
    nearest=(cw.dropna(subset=['position37','position38']).assign(dist=lambda v:abs(v.position37-end)).sort_values('dist').head(3))
    offsets=nearest.position38-nearest.position37
    assert offsets.nunique()==1 and (u.P1==end+int(offsets.iloc[0])).all() and not(u.P1==end).any()
    fanchors.append(dict(gene=d['symbol'],FUMA_Data24_row=j,end37=end,model_P1=int(u.P1.iloc[0]),anchor_rsids=';'.join(nearest.index),offset=int(offsets.iloc[0]),assembly='GRCh38, exact mapped negative-strand TSS/end'))
save(fanchors,'A1_FUSION_build_anchors.tsv');fbuild=38
lb,hb=(lo37,hi37) if fbuild==37 else (lo38,hi38)
tlocal=tw[(tw.CHR.astype(str)=='18') & (tw.P0<=hb) & (tw.P1>=lb)]
syms.update(tlocal.gene_name.dropna())
grows=[]
for g in sorted(syms):
    for trait in ['SCIATICA','LDH']:
        def join(rows,col):return ';'.join(map(str,rows[col])) if len(rows) else None
        m=mg[(mg.gene_symbol==g)&(mg.trait==trait)];t=tw[(tw.gene_name==g)&(tw.trait==trait)].dropna(subset=['pvalue']).sort_values('pvalue')
        j=jo[(jo.trait==trait)&(jo.FILE.isin(t.FILE))];cm=cl[cl.gene_symbol==g] if trait=='SCIATICA' else cl.iloc[0:0];known=cm.dropna(subset=['PP4']).sort_values('PP4',ascending=False)
        ga=geneann[geneann.gene==g]
        grows.append(dict(gene_symbol=g,trait=trait,Entrez=join(ga,'Entrez'),gene_start37=join(ga,'start'),gene_end37=join(ga,'end'),MAGMA_p=m.p.min(),MAGMA_q=m.fdr.min(),FUSION_models=len(t),best_tissue=t.iloc[0].tissue if len(t) else None,FUSION_top_Z=t.iloc[0].zscore if len(t) else None,FUSION_top_p=t.iloc[0].pvalue if len(t) else None,FUSION_top_q=t.iloc[0].fdr if len(t) else None,joint_status=join(j,'joint_status') or 'not in joint table',prior_coloc_contracts=len(cm),prior_coloc_best_PP4=known.PP4.max(),prior_coloc_best_context=known.iloc[0].context if len(known) else None,coloc_status='tested; see context table' if len(known) else ('not tested in frozen target set' if not len(cm) else 'no usable context')))
save(grows,'TXNL1_regional_gene_evidence.tsv')
save(tw[tw.gene_name.isin(syms)][['trait','gene_name','ensembl_gene','tissue','zscore','pvalue','fdr','n_snps_used','MODEL']],'A1_regional_FUSION_models.tsv')
regplot=reg[~reg.rsid.duplicated(keep=False)].copy()
print('regional plot: excluded',len(reg)-len(regplot),'records with duplicate rsids; retain all other QC-parent variants.',flush=True)
plot=regplot[['rsid','position','ref','effect_allele','p']].rename(columns={'position':'position38','p':'sciatica_p'}).merge(harm[['rsid','position_gwas','ref_gwas','effect_allele','pvalue']].rename(columns={'position_gwas':'position38','pvalue':'monocyte_qtl_p','ref_gwas':'ref'}),on=['rsid','position38','ref','effect_allele'],how='left',validate='one_to_one').drop(columns=['ref','effect_allele'])
plot['plot_scope']='FinnGen DF13 common biallelic Phase 3 input parent; monocyte QTL only where harmonized'
save(plot,'A1_regional_plot_source.tsv.gz')
save([dict(build37_start=lo37,build37_end=hi37,build38_start=lo38,build38_end=hi38,rule='union of six prespecified/current/previous core markers plus 250 kb per end, inclusive',n_gwas_variants=len(reg),GWAS_regional_lead=reg.iloc[0].rsid,regional_lead_p=reg.iloc[0].p,n_genes=len(syms),fusion_model_coordinate_build=fbuild)],'A1_region_definition.tsv')
(W/'A1_rsids.txt').write_text('\n'.join(ids)+'\n')
panel=pd.read_csv(R/'raw/ld_reference/1000G_GRCh38_EUR/integrated_call_samples_v3.20130502.ALL.panel',sep='\t')
ldres=[]
for label,prefix,mapname,fin in [('FUSION_EUR',fu,'FUSION_EUR',False),('MAGMA_EUR',ma,'MAGMA_EUR',False),('MAGMA_FIN_nested',ma,'MAGMA_EUR',True)]:
    # Use marker order from the subset BED, not extraction-file order. Keep A1 fixed for signed r.
    mm=maps[mapname];eligible=[s for s in ids if len(mm.get(s,[]))==1]
    fam=pd.read_csv(str(prefix)+'.fam',sep=r'\s+',header=None,dtype=str); opts=[]
    if fin:
        fam=fam[fam[1].isin(panel.loc[panel['pop']=='FIN','sample'])]
        keep=W/'A1_FIN.keep';fam[[0,1]].to_csv(keep,sep='\t',index=False,header=False);opts=['--keep',keep]
    assert len(fam) and not (fam[2]!='0').any() and not(fam[3]!='0').any()
    rp=W/('A1_'+label);binary=os.environ.get('PLINK_BIN', 'plink')
    run([binary,'--bfile',prefix,'--chr','18','--extract',W/'A1_rsids.txt',*opts,'--keep-allele-order','--make-bed','--allow-no-sex','--threads','2','--memory','3500','--out',rp],f'A1_{label}_extract.log')
    run([binary,'--bfile',rp,'--keep-allele-order','--r','square','--allow-no-sex','--threads','2','--memory','1000','--out',str(rp)+'_ld'],f'A1_{label}_ld.log')
    b=pd.read_csv(str(rp)+'.bim',sep=r'\s+',header=None);rmat=np.loadtxt(str(rp)+'_ld.ld');by={v:i for i,v in enumerate(b[1])}
    assert len(b)==len(eligible) and rmat.shape==(len(b),len(b))
    for a,c in itertools.combinations(ids,2):
        status='measured' if a in by and c in by else 'absent from panel: '+','.join(s for s in [a,c] if s not in by)
        rr=float(rmat[by[a],by[c]]) if status=='measured' else np.nan
        oriented=np.nan
        if np.isfinite(rr) and all(str(cw.loc[q,'alignment']).startswith('matched') for q in [a,c]):
            oriented=rr*(1 if b.iloc[by[a],4]==cw.loc[a,'ALT'] else -1)*(1 if b.iloc[by[c],4]==cw.loc[c,'ALT'] else -1)
        ldres.append(dict(reference=label,n_reference_samples=len(fam),build='GRCh37',rsid1=a,rsid2=c,dosage_allele1=b.iloc[by[a],4] if a in by else None,dosage_allele2=b.iloc[by[c],4] if c in by else None,r_A1_dosages=rr,r2=rr**2,r_FinnGen_ALT_dosages=oriented,status=status if not(status=='measured' and not np.isfinite(rr)) else 'undefined (e.g. monomorphic subset)'))
ld=save(ldres,'TXNL1_pairwise_LD.tsv')
print(ld[(ld.rsid1.isin(core))&(ld.rsid2.isin(core))].to_string(index=False),flush=True)
used=[W/'A1_Stanaway.xlsx',P/'06_coloc/coloc_all.tsv',P/'06_coloc/susie_coloc.tsv',P/'05_twas/twas_all_results.tsv',P/'05_twas/conditional_joint_results.tsv',P/'03_magma/gene_results.tsv',R/'work/phase3_final/coloc/harmonized/TXNL1__QTD000021.tsv.gz',R/'work/software/phase3_magma/NCBI37.3/NCBI37.3.gene.loc',R/'raw/ld_reference/1000G_GRCh38_EUR/integrated_call_samples_v3.20130502.ALL.panel']+[R/f'results/phase2/01_gwas_qc_rescue/{t}_R13.gent_qc.tsv.gz' for t in sel]+[R/f'work/phase3_final/gwas_formats/{t}.metaxcan.tsv.gz' for t in sel]+[Path(str(r)+s) for r in [fu,ma] for s in ['.bed','.bim','.fam']]
def digest(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
pd.DataFrame([dict(path=str(p.relative_to(R)),size=p.stat().st_size,sha256=digest(p),provenance=link if p.name=='A1_Stanaway.xlsx' else 'production input') for p in used]).to_csv(I/'A1_inputs.tsv',sep='\t',index=False)
print('A1 finished.',flush=True)
