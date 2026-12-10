"""Standalone consistency check of immutable current tables. No association model is refitted."""
from pathlib import Path
import csv,gzip,collections,math
D=Path(__file__).resolve().parent;P=D.parent;C=P/'core/review';E=P/'external/review';S=D/'review'
def get(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else open(p,encoding='utf8')) as f:return list(csv.DictReader(f,delimiter='\t'))
def rel(p):return p.relative_to(P).as_posix()
checks=[]
def check(mod,fs,claim,value,ok):checks.append(dict(module=mod,source_tables=';'.join(rel(i) for i in fs),assertion=claim,observed=value,status='PASS' if ok else 'FAIL'))
fn=C/'candidate_rank_sensitivity.tsv';sr=C/'rank_source_metrics.tsv';rs=get(fn);raw=get(sr);R={r['scenario']:r for r in rs if r['gene']=='TXNL1'}
eligible=lambda x:x not in ('NA','','nan')
ncell=sum(eligible(r['cell']) for r in raw);ev=R['equal'];dw=R['double_genetics'];nor=list(sorted((float(r['score']),r['gene']) for r in rs if r['scenario']=='equal' and eligible(r['score'])))[::-1];known=[x[1] for x in nor[:3]]
check('M00',[fn,sr],'Frozen universe, available 3-domain equal weights and one common cell domain coverage',f'universe={len(raw)}; cell={ncell}; equal={ev["domains_used"]}; available={ev["rankable_n"]}; first three={known}',len(raw)==20 and ncell==19 and ev['rankable_n']=='18' and known==['FGFR3','MAPK3','TXNL1'] and ev['rank']=='3.0')
check('M00',[fn],'TXNL1 is not invariantly first; sensitivity uses original unrounded scores and no cell-domain imputation',','.join(k+':'+v['rank']+'/'+v['rankable_n'] for k,v in R.items()),dw['rank']=='4.0' and dw['rankable_n']=='18' and not eligible(R['omit_cell']['rank']))
ff=E/'focus_all_models.tsv';fc=E/'focus_credible_sets.tsv';fs=E/'all_tissue_positions_scan.tsv';cov=E/'model_coverage.tsv';fm=get(ff);fcs=get(fc);scan=get(fs);cv=get(cov);real=[r for r in fm if r['ens_gene_id']!='NULL.MODEL'];null=[r for r in fm if r['ens_gene_id']=='NULL.MODEL'];t=max(real,key=lambda x:float(x['pips_pop1']));sig={(r['mol_name'],r['tissue']) for r in real if r['in_cred_set_pop1']=='1'}
check('M03',[ff,fc,fs,cov],'Five tissue search, model output covers all screened eligible models, not ten; null is not a tissue model',f'scan_rows={len(scan)}; actual gene models={len(real)}, genes={len(set(r["ens_gene_id"] for r in real))}, null rows={len(null)}, 90% CS={len(sig)}',len(real)==18 and len({r['ens_gene_id'] for r in real})==9 and len(null)==1 and len(sig)==4 and sig=={(r['mol_name'],r['tissue']) for r in fcs} and {(r['mol_name'],r['tissue']) for r in real}=={(r['gene'],r['tissue']) for r in cv if r['model_available']=='True'})
check('M03',[ff],'Largest FOCUS PIP is the muscle expression model; null is separate',f'{t["mol_name"]}/{t["tissue"]}={t["pips_pop1"]}; null={null[0]["pips_pop1"]}',t['mol_name']=='TXNL1' and t['tissue']=='Muscle_Skeletal' and abs(float(t['pips_pop1'])-.999736546)<1e-7 and abs(float(null[0]['pips_pop1'])-.00020339721)<1e-9)
af=S/'regional_gene_context_complete.tsv';su=S/'susie_signal_pairs.tsv';a=get(af);ss=get(su);main=[x for x in a if x['status']=='ABF_COMPLETE' and float(x['p12'])==1e-5]
strong=[(x['gene'],x['context'],x['PP4']) for x in main if float(x['PP4'])>=.8];check('M04',[af],'All 48×7 gene/context rows accounted for; two strong primary pairs',f'{len({(x["gene_id"],x["dataset_id"]) for x in a})} possible; {len(main)} evaluable; {strong}',len(main)==69 and len(strong)==2 and set((x[0],x[1]) for x in strong)=={('TXNL1','monocyte_BLUEPRINT'),('WDR7','monocyte_BLUEPRINT')})
pair=[(r['gene'],r['PP.H4.abf']) for r in ss if r['gene'] in {'WDR7','TXNL1'} and r['dataset_id']=='QTD000021' and r['LD_population']=='EUR'];check('M04',[su],'Signed EUR SuSiE supports both candidates at same monocyte locus',';'.join(f'{x}:{v}' for x,v in pair),len(pair)==2 and all(float(v)>.95 for x,v in pair))
dr=S/'drg_coloc.tsv';full=S/'full_cis_reconstructed.tsv.gz';dq=S/'drg_model_QC.tsv';inst=S/'drg_instrument_eligibility.tsv';w=[r for r in get(full) if r['gene']=='TXNL1'];qr=min(w,key=lambda r:float(r['p_QTL']));dc=next(x for x in get(dr) if x['gene']=='TXNL1' and x['rsid_scope']=='ALL_VERIFIED_BIALLELIC' and float(x['p12'])==1e-5);ii=next(x for x in get(inst) if x['gene']=='TXNL1')
check('M05',[dr,full,dq,inst],'Raw aggregate results reconcile to the minimum DRG P, instrument gate and direction-invariant coloc',f'full={len(w)}, N={qr["sample_N"]}; top={qr["rsid"]} p={qr["p_QTL"]}; harmonized={dc["n_matched"]}; PP3={dc["PP3"]}; PP4={dc["PP4"]}; instrument={ii["signed_smr_status"]}',len(w)==3227 and qr['sample_N']=='213' and abs(float(qr['p_QTL'])-float(ii['top_QTL_P']))<1e-12 and int(dc['n_matched'])==2585 and abs(float(dc['PP4'])-.118181084)<1e-7 and ii['signed_smr_status']=='NO_STRONG_INSTRUMENT')
ij=S/'instrument_eligibility.tsv';sm=S/'smr_heidi_all_eligible.tsv';it=[r for r in get(ij) if r['gene']=='TXNL1'];ssm=get(sm)
check('M05',[ij,sm],'No eligible TXNL1 reference-tissue tools; three official non-DRG estimates all BH-null',f'TXNL1 eligible={sum(float(r["top_qtl_full_P"])<=5e-8 for r in it)}/7; SMR BH={[r["BH_within_tissue_all_submitted"] for r in ssm]}',len(it)==7 and not any(float(r['top_qtl_full_P'])<=5e-8 for r in it) and len(ssm)==3 and min(float(r['BH_within_tissue_all_submitted']) for r in ssm)>.05)
ft=C/'Txnl1_all_contrasts.tsv';fm=C/'cross_model_direction_matrix.tsv';fg=C/'all_gene_DE_each_contrast.tsv.gz';cases=get(ft);dirs=get(fm)
with gzip.open(fg,'rt') as f:
    fullrows={};ccd_family=[]
    for r in csv.DictReader(f,delimiter='\t'):
        if r['contrast']=='GSE145222' and r['method']=='limma_author_log2_sst_RMA' and eligible(r['p']):ccd_family.append(float(r['p']))
        if r['feature'] in {'TC1800001556.rn.2','MSTRG.13920','ENSRNOG00000018818'}:fullrows[(r['contrast'],r['method'],r['feature'])]=r
for r in cases:
    key=(r['contrast'],r['method'],r['feature']);raw=fullrows[key];tab=next(t for t in dirs if (t['contrast'],t['method'],t['feature'])==key)
    assert all(abs(float(r[k])-float(raw[k]))<1e-12 for k in ['effect','p','q']) and tab['direction']==('down' if float(r['effect'])<0 else 'up') and (tab['bh05']=='TRUE')==(float(r['q'])<.05)
up=sum(float(r['effect'])>0 for r in cases);sig=[r for r in cases if float(r['q'])<.05];ccd=next(r for r in cases if r['contrast']=='GSE145222')
ps=sorted(ccd_family);pos=ps.index(float(ccd['p']));q=min(1,min(ps[k]*len(ps)/(k+1) for k in range(pos,len(ps))))
check('M09',[ft,fg,fm],'Each displayed Txnl1 effect, P and BH matches the whole-gene source; only CCD significant and down',f'n result rows={len(cases)} (primary + sensitivity); signs up/down={up}/{len(cases)-up}; CCD 4 vs 5, effect={ccd["effect"]}, Q={ccd["q"]}, independently reconciled BH={q:.15g}, family={len(ps)}',len(sig)==1 and sig[0]['contrast']=='GSE145222' and float(ccd['effect'])<0 and math.isclose(q,float(ccd['q']),rel_tol=1e-10))
cc=next(r for r in cases if r['contrast']=='GSE212311');nm=[r for r in cases if r['contrast'].startswith('GSE246156') and r['method'].startswith('edgeR')]
check('M09',[ft,fm],'CCI not significant; eight primary GSE246156 tissue/day contrasts retain mixed directions, all BH-null',f'CCI effect={cc["effect"]}, q={cc["q"]}; GSE246156 n={len(nm)}, positive={sum(float(r["effect"])>0 for r in nm)}, BH range={min(float(r["q"]) for r in nm):.6g}–{max(float(r["q"]) for r in nm):.6g}',len(nm)==8 and float(cc['effect'])<0 and float(cc['q'])>.05 and all(float(r['q'])>.05 for r in nm) and 0<sum(float(r['effect'])>0 for r in nm)<len(nm))
with open(S/'independent_crosscheck.tsv','w',encoding='utf8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=checks[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(checks)
print([(k['module'],k['status']) for k in checks]);assert all(q['status']=='PASS' for q in checks)
