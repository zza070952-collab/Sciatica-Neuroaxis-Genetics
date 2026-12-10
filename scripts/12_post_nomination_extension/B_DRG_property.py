"""Reproduce only the exploratory DRG extension. Run prepare, then run in distinct processes."""
import os,sys,re,hashlib,json,subprocess,shlex,datetime
from pathlib import Path
import pandas as pd
import numpy as np
import scipy.sparse as ss
from scipy.stats import spearmanr
import anndata as ad
from statsmodels.stats.multitest import multipletests

ROOT=Path(sys.argv[1]).resolve()
EXT=Path(sys.argv[2]).resolve()
task=sys.argv[3]
assert EXT.parent==ROOT/'results' and EXT.name.startswith('JTM_TXNL1_DRG_extension_')
out=EXT/'results/drg'; work=EXT/'work/B'; logs=EXT/'logs'; ins=EXT/'inputs_manifest'
for d in [out,work,logs,ins]:d.mkdir(exist_ok=True,parents=True)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def wr(frame,name):frame.to_csv(out/name,sep='\t',index=False,na_rep='NA',float_format='%.12g')
def tab(f,**opts):return pd.read_csv(f,sep='\t',**opts)
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
raw=ROOT/'results/phase3_final/03_magma/raw'
gene_res=raw/'SCIATICA_10kb.genes.out'
graw={'primary':raw/'SCIATICA_10kb.genes.raw','noMHC':raw/'SCIATICA_10kb_noMHC.genes.raw','LDH_structural':raw/'LDH_10kb.genes.raw'}
ann=ROOT/'work/software/phase3_magma/NCBI37.3/NCBI37.3.gene.loc'
exe=ROOT/'work/software/phase3_magma/magma_v1.10/magma'
manual=exe.parent/'manual_v1.10.pdf'
original=ROOT/'raw/geo/GSE168243/unpacked'
h5=ROOT/'work/phase3_final/singlecell/GSE168243_phase3_descriptive.h5ad'
donortab=ROOT/'results/phase8_JTM_core_final/03_drg_recurrence_fix/DRG_preparation_level_detection.tsv'
markerfile=ROOT/'results/phase3_final/09_singlecell/DRG_cluster_marker_scores.tsv'
gene_audit=ROOT/'results/phase3_final/03_magma/gene_results.tsv'
rawfiles=sorted(original.glob('GSM*_prep*.csv.gz'))
lock=work/'B_QC_LOCK.json'
def inputs():
    roles={h5:'full retained H5AD',donortab:'corrected preparation/donor key',markerfile:'frozen annotation and confidence',gene_audit:'frozen linkage/trait audit',ann:'official MAGMA NCBI37.3 annotation',gene_res:'full MAGMA universe',exe:'MAGMA v1.10 executable',manual:'same-distribution MAGMA manual'}
    roles.update({f:'series count matrix' for f in rawfiles});roles.update({f:'production MAGMA internal gene results '+k for k,f in graw.items()})
    roles[EXT/'scripts/B_analysis_plan.yaml']='before-association protocol'
    pd.DataFrame([dict(path=str(f.relative_to(ROOT)),bytes=f.stat().st_size,role=r,sha256=sha(f)) for f,r in roles.items() if f.exists()]).to_csv(ins/'B_inputs.tsv',sep='\t',index=False)

def prepare():
    assert not lock.exists(),'already locked; create isolated new version for reanalysis'
    inputs()
    d=ad.read_h5ad(h5);obs=d.obs.copy();X=ss.csr_matrix(d.layers['counts'],dtype=np.float64)
    assert (X.data>=0).all() and (X.data==np.floor(X.data)).all() and d.obs_names.is_unique and d.var_names.is_unique
    print('H5',d.shape, 'vars',list(d.var.columns),'obs',list(d.obs.columns),flush=True)
    markers=tab(markerfile)[['cluster','assigned_cell_type','assignment_confidence','n_cells']].drop_duplicates()
    obs['cluster']=obs.cluster.astype(str); markers['cluster']=markers.cluster.astype(str)
    assert obs.set_index('cluster').cell_type.astype(str).eq(obs.cluster.map(markers.set_index('cluster').assigned_cell_type).set_axis(obs.cluster)).all()
    wr(markers,'DRG_inherited_cluster_labels.tsv')
    dm=tab(donortab)[['sample_preparation','unique_donor_key']].drop_duplicates()
    assert dm.sample_preparation.nunique()==len(dm)==6 and dm.unique_donor_key.nunique()==5
    pkey=dm.set_index('sample_preparation').unique_donor_key
    assert pkey['hDRG3']==pkey['hDRG5']
    obs['donor_key']=obs.donor.astype(str).map(pkey)
    assert not obs.donor_key.isna().any()
    # Exact-value verification on complete GEO rows/columns; recompute QC on full original features.
    assert len(rawfiles)==6
    qcs=[]; all_raw_ids=set()
    for f in rawfiles:
        gsm=f.name.split('_')[0]; df=pd.read_csv(f,index_col=0)
        assert df.index.is_unique and df.columns.is_unique and not (all_raw_ids&set(df.columns));all_raw_ids.update(df.columns)
        keepobs=obs.index[obs.gsm==gsm];lib=df.sum(axis=0);mt=df.index.str.upper().str.startswith('MT-')
        totals=(df>0).sum(axis=0); pctmt=100*df.loc[mt].sum(axis=0)/lib
        real=df.columns[(totals>=200)&(pctmt<=20)]
        assert set(keepobs)==set(real) and set(d.var_names).issubset(df.index),(gsm,len(keepobs),len(real))
        s=ss.csr_matrix(df.loc[d.var_names,keepobs].to_numpy().T)
        assert (s!=X[d.obs_names.get_indexer(keepobs)]).nnz==0,(gsm,'counts mismatch')
        qcs.append(dict(dataset='GSE168243',preparation=obs.loc[keepobs[0],'donor'],gsm=gsm,donor_key=obs.loc[keepobs[0],'donor_key'],raw_nuclei=df.shape[1],raw_features=df.shape[0],qc_nuclei=len(real),shared_h5ad_features=d.n_vars,integer_counts_reproduced=True,original_qc_reproduced=True))
    wr(pd.DataFrame(qcs),'DRG_dataset_qc.tsv')
    preps=sorted(set(obs.donor_key)); classes=sorted(set(obs.cell_type)); cells=pd.crosstab(obs.donor_key,obs.cell_type).reindex(index=preps,columns=classes,fill_value=0)
    ct=cells.rename_axis(index='donor_key',columns='celltype').stack().rename('n_cells').reset_index()
    ct['include_donor_in_class']=ct.n_cells>=20;ct['n_eligible_donors_in_class']=ct.groupby('celltype').include_donor_in_class.transform('sum');ct['class_eligible']=ct.n_eligible_donors_in_class>=3
    wr(ct,'DRG_donor_celltype_counts.tsv')
    eligible=[c for c in classes if (cells[c]>=20).sum()>=3]
    assert {'Nociceptor','Mechanoreceptor'}.issubset(eligible),'FALLBACK required: fewer than two sufficient sensory classes'
    genes=pd.read_csv(gene_res,sep=r'\s+',dtype={'GENE':str})
    assert genes.GENE.is_unique and len(genes)==18341 and set(genes.N)=={103976},'frozen MAGMA input mismatch'
    allg=tab(gene_audit,dtype={'gene':str})
    orig=allg[(allg.trait=='SCIATICA')&(allg.analysis=='primary')].set_index('gene')
    actual=genes.set_index('GENE').loc[orig.index];assert np.allclose(actual.P,orig.p,rtol=1e-9,atol=0)
    annot=pd.read_csv(ann,sep=r'\s+',header=None,names=['gene','chrom','start','stop','strand','symbol'],dtype=str)
    pairs=annot[['gene','symbol']].drop_duplicates()
    lookup=pairs.groupby('symbol').gene.apply(list);reverse=pairs.groupby('gene').symbol.nunique()
    # Align on explicit gene symbols from the same frozen MAGMA release. No alias substitution or significance screens.
    mapping=[];universe=set(genes.GENE)
    for sym in d.var_names:
        g=lookup.get(sym,[]);status='unmapped_symbol' if not g else 'ambiguous_symbol_or_ID' if (len(g)!=1 or reverse.get(g[0],0)!=1) else 'outside_full_MAGMA_universe' if g[0] not in universe else 'mapped'
        mapping.append([sym,';'.join(g) if g else None,status])
    ma=pd.DataFrame(mapping,columns=['source_symbol','entrez_gene','mapping_status'])
    take=ma.mapping_status=='mapped';inds=np.flatnonzero(take)
    lib=np.asarray(X.sum(1)).ravel(); assert np.all(lib>0)
    Y=ss.diags(1e4/lib)@X;Y.data=np.log1p(Y.data)
    prop={};detect={};outlier=[]; trigger=False
    for c in eligible:
        donors=[donor for donor in preps if cells.at[donor,c]>=20]
        prop[c]={};detect[c]={}
        for donor in donors:
            mask=(obs.donor_key==donor)&(obs.cell_type==c)
            yy=Y[np.asarray(mask)]
            prop[c][donor]=np.asarray(yy.mean(axis=0)).ravel()
            detect[c][donor]=np.asarray((yy>0).mean(axis=0)).ravel()
        for donor,profile in prop[c].items():
            rho=spearmanr(profile[inds],np.mean([v[inds] for k,v in prop[c].items() if k!=donor],axis=0)).statistic
            share=cells.at[donor,c]/cells.loc[donors,c].sum()
            flag=(rho<.80) or (share>.60);trigger=trigger or flag
            outlier.append(dict(celltype=c,donor=donor,profile_vs_others_spearman=rho,cell_share=share,trigger=flag))
    wr(pd.DataFrame(outlier),'DRG_donor_profile_diagnostics.tsv')
    def profile(x,omitted=None):
        return pd.DataFrame({c:np.mean([v for k,v in x[c].items() if k!=omitted],axis=0) for c in eligible})
    expressions=profile(prop);fracs=profile(detect)
    zero=(expressions==0).all(axis=1)
    constant=(expressions.max(axis=1)-expressions.min(axis=1))<=1e-14
    ma.loc[take&zero,'mapping_status']='all_eligible_classes_zero'
    ma.loc[take&~zero&constant,'mapping_status']='invariant_across_classes'
    ma.loc[ma.mapping_status=='mapped','mapping_status']='included'
    keep=ma.mapping_status=='included'
    wr(ma,'DRG_gene_mapping_detail.tsv.gz')
    gb=ma.groupby('mapping_status').size().rename('n_genes').reset_index()
    gb=pd.concat([gb,pd.DataFrame([('MAGMA_full_primary_universe',len(genes)),('GEO_H5AD_full_features',d.n_vars),('mapped_before_expression_filter',int(take.sum()))],columns=gb.columns)],ignore_index=True)
    wr(gb,'DRG_gene_mapping_audit.tsv');assert keep.sum()>=8000 and keep.sum()/len(genes)>=.60,'FALLBACK required: inadequate coverage'
    def covar(expressions):
        cov=expressions.loc[keep].rename(columns=lambda s:s.replace(' ','_')).copy();cov.insert(0,'GENE',ma.loc[keep,'entrez_gene'].to_numpy());cov['Average']=cov.iloc[:,1:].mean(axis=1);return cov
    cov=covar(expressions);wr(cov,'DRG_gene_covar.tsv.gz')
    wr(covar(fracs).drop(columns='Average'),'DRG_gene_detection_fraction.tsv.gz');wr(cov.drop(columns='GENE').corr().rename_axis('profile').reset_index(),'DRG_covar_correlations.tsv')
    for omitted in ([None]+preps if trigger else [None]):
        sub=covar(profile(prop,omitted)); sub.to_csv(work/('covar_'+(omitted or 'primary')+'.tsv'),sep='\t',index=False,float_format='%.14g')
    shared={'status':'QC_PASS_PRE_ASSOCIATION_LOCK','timestamp_utc':utc(),'dataset':'GSE168243','secondary_dataset_used':False,'class_names':classes,'eligible':eligible,'retained_nuclei':len(obs),'eligible_nuclei':int(ct.loc[ct.class_eligible&ct.include_donor_in_class,'n_cells'].sum()),'unique_donors':len(preps),'common_genes':int(keep.sum()),'full_magma_universe':len(genes),'lodo':preps if trigger else [],'plan_sha256':sha(EXT/'scripts/B_analysis_plan.yaml'),'primary_cov_sha256':sha(work/'covar_primary.tsv'),'annotation':'frozen broad marker-based classes; not author subtype'}
    lock.write_text(json.dumps(shared,indent=2)+'\n');(out/'B_QC_LOCK.json').write_bytes(lock.read_bytes())
    print(shared)

def run():
    p=json.loads(lock.read_text()); assert p['plan_sha256']==sha(EXT/'scripts/B_analysis_plan.yaml') and p['primary_cov_sha256']==sha(work/'covar_primary.tsv')
    ct=tab(out/'DRG_donor_celltype_counts.tsv'); results=[]; runs={}
    fams=[(k,v,None) for k,v in graw.items() if v.is_file()]+[('LODO_'+q,graw['primary'],q) for q in p['lodo']]
    existing=logs/'B_commands.tsv'
    cmdlog=pd.read_csv(existing,sep='\t').to_dict('records') if existing.exists() else []
    memo={r['command']:r for r in cmdlog}
    for name,f,leave in fams:
        cov=tab(work/('covar_'+(leave or 'primary')+'.tsv'),dtype={'GENE':str})
        rec=[]
        for cell in p['class_names']:
            stat={'dataset':'GSE168243','trait':'LDH' if name=='LDH_structural' else 'SCIATICA','analysis':name,'celltype':cell,'annotation_level':'broad marker-based','omitted_donor':leave or 'none'}
            cc=ct[(ct.celltype==cell)&(ct.n_cells>=20)&(ct.donor_key!=leave)];stat.update(N_donors=len(cc),N_cells=int(cc.n_cells.sum()))
            if cell not in p['eligible']:
                rec.append({**stat,'status':'NOT_TESTED: fewer than 3 donors with >=20 nuclei at baseline'});continue
            col=cell.replace(' ','_');fname=f'{name}_{col}';input_path=work/(fname+'.tsv');cov[['GENE',col,'Average']].to_csv(input_path,sep='\t',index=False,float_format='%.14g')
            prefix=out/f'B_{fname}';cmd=[str(exe),'--gene-results',str(f),'--gene-covar',str(input_path),'--model','direction-covar=greater','condition-hide=Average','--out',str(prefix)]
            line=shlex.join(cmd)
            lf=logs/('B_'+fname+'.log')
            if line in memo:
                assert lf.exists();code=int(memo[line]['exit']);report=lf.read_text()
            else:
                st=utc();z=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT);en=utc();lf.write_text(z.stdout)
                cmdlog.append(dict(start_utc=st,end_utc=en,exit=z.returncode,command=line))
                pd.DataFrame(cmdlog).to_csv(logs/'B_commands.tsv',sep='\t',index=False)
                code=z.returncode;report=z.stdout
            if code:
                if 'collinear with conditioned covariates' in report and leave is not None:
                    rec.append({**stat,'status':'NOT_ESTIMABLE: official MAGMA variable collinear with conditioned covariates'});continue
                raise RuntimeError(fname+': '+report[-850:])
            outfile=Path(str(prefix)+'.gsa.out');q=pd.read_csv(outfile,sep=r'\s+',comment='#')
            assert len(q)==1 and q.VARIABLE.iloc[0]==col,(q,cmd);row=q.iloc[0]
            stat.update(N_genes=int(row.NGENES),beta=row.BETA,beta_std=row.get('BETA_STD',np.nan),SE=row.SE,P=row.P,status='TESTED')
            rec.append(stat)
        r=pd.DataFrame(rec); ok=r.status=='TESTED'
        # For an LODO family with an unestimable planned test, retain the original family size.
        if ok.any():
            planned=np.r_[r.loc[ok,'P'].to_numpy(),np.ones(len(p['eligible'])-int(ok.sum()))]
            r.loc[ok,'BH_q']=multipletests(planned,method='fdr_bh')[1][:int(ok.sum())];r.loc[ok,'Bonferroni_P']=multipletests(planned,method='bonferroni')[1][:int(ok.sum())]
        results.append(r)
        wr(pd.concat(results,ignore_index=True),'DRG_MAGMA_gene_property_all.tsv')
    print(pd.concat(results).loc[lambda r:r.analysis.isin(['primary','noMHC','LDH_structural'])].to_string(index=False))
if __name__=='__main__':
    if task=='prepare':prepare()
    elif task=='run':run()
    else:raise ValueError(task)
