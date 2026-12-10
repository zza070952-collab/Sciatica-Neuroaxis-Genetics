"""Observed-data supplementary figure contracts: rank sensitivity, replication, regional alternatives,
cell-context tests and disease-model sensitivity. All are quantitative composites; units and multiplicity
are stated in page legends. Post-nomination results do not change the frozen nomination."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from prepare_tables import load,OUT,T
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'legend.fontsize':7,'xtick.labelsize':7,'ytick.labelsize':7})
teal='#22777C';rust='#AF563F';gold='#A57935';blue='#497898';gray='#9EADB3';ink='#223B48'
SD=OUT/'source_data'/'supplement_figures';SD.mkdir(parents=True,exist_ok=True);tmp=T/'plots';tmp.mkdir(exist_ok=True)
def save(f,i,parts):
 for label,df in parts.items():df.to_csv(SD/f'S{i}_{label}.tsv',sep='\t',index=False,na_rep='NA')
 f.savefig(tmp/f'S{i}.pdf',bbox_inches='tight',pad_inches=.09);f.savefig(SD/f'S{i}.svg',bbox_inches='tight',pad_inches=.09);plt.close(f)
def axlab(a,s):a.set_title(s,loc='left',fontweight='bold',color=ink,pad=7)
def gg(w=7.4,h=4.8):return plt.figure(figsize=(w,h),layout='constrained')
def axs(f,n=2,m=2):return f.subplots(n,m,squeeze=False)
def forest(a,x,lo,hi,labs,colors=None):
 for j,(e,l,h) in enumerate(zip(x,lo,hi)):
  col=(colors or [teal]*len(x))[j];a.plot([l,h],[j,j],color=col,lw=1.35);a.scatter(e,j,color=col,s=21,zorder=3)
 a.axvline(0,lw=.65,color='0.55',ls=':');a.set_yticks(range(len(x)),labs);a.invert_yaxis()
def run():
 r=load('core/candidate_rank_sensitivity.tsv');ms=load('core/rank_source_metrics.tsv')
 f=gg();a,b=axs(f,1,2)[0];ordg=['TXNL1','MAPK3','FGFR3','PDPR','GFPT1'];w=r[r.gene.isin(ordg)].pivot(index='gene',columns='scenario',values='rank').loc[ordg,['equal','double_genetics','omit_genetics','omit_regulation','omit_spatial','omit_cell']]
 im=a.imshow(w,cmap='Blues_r',vmin=1,vmax=r['rank'].max(),aspect='auto');a.set_yticks(range(len(w)),w.index);a.set_xticks(range(6),['Equal','2× genetics','No genetics','No regulation','No spatial','No cell'],rotation=48,ha='right')
 for i in range(len(w)):
  for j,v in enumerate(w.iloc[i]):a.text(j,i,'NE' if pd.isna(v) else f'{v:g}',ha='center',va='center',color='white' if not pd.isna(v) and v<9 else ink,fontsize=7)
 axlab(a,'A  Ranks under six post-nomination rules');s=ms.drop(columns='gene').notna().sum();b.barh(range(len(s)),s,color=[blue,teal,teal,gray,gray,rust]);b.set_yticks(range(len(s)),['MAGMA','Regulatory','Spatial','Spinal detection','DRG detection','Joint cell metric']);b.invert_yaxis();b.set_xlim(0,22);b.set_xlabel('Genes with measured values / 20');[b.text(v+.22,j,str(v),va='center') for j,v in enumerate(s)];axlab(b,'B  Coverage before ranking');save(f,9,{'A_ranks':r,'B_metrics':ms})
 ext=load('external/external_sentinels.tsv');focus=load('external/focus_all_models.tsv');pops=load('external/pops_chr18_competitors.tsv')
 f=gg(h=5.4);a,b,c,d=axs(f).flat
 sr=ext[ext.rsid=='rs582183'];logs=sr[sr.effect_scale.str.contains('log odds',case=False)].copy()
 lab=lambda d:'Self-reported sciatica' if 'categorical' in d else ('Sciatica phecode' if d.startswith('phecode') else 'Disc disease M51')
 forest(a,logs.beta_FinnGen_ALT,logs.CI95_lower,logs.CI95_upper,[lab(x) for x in logs.dataset]);a.set_xlabel('T-allele log odds (95% CI)');axlab(a,'A  UKB logistic models')
 rd=sr[~sr.effect_scale.str.contains('log odds',case=False)];forest(b,rd.beta_FinnGen_ALT,rd.CI95_lower,rd.CI95_upper,['GCST90038692']);b.ticklabel_format(axis='x',style='sci',scilimits=(-3,-3));b.set_xlabel('T-allele risk difference (95% CI)');axlab(b,'B  UKB linear model')
 mg=load('external/candidate_gene_replication.tsv');tw=load('external/external_FUSION_all_regional_models.tsv');mg=mg[mg.gene_symbol=='TXNL1'];tw=tw[(tw.gene=='TXNL1') & (tw.tissue=='Muscle_Skeletal')]
 yy=np.arange(len(mg));labd=[lab(k) for k in mg.dataset];c.scatter(-np.log10(mg.P),yy-.12,color=teal,label='MAGMA');tt=tw.set_index('dataset').reindex(mg.dataset);c.scatter(-np.log10(tt.p),yy+.12,marker='s',color=gold,label='Muscle FUSION');c.set_yticks(yy,labd);c.set_xlabel('−log10(nominal P)');c.axvline(-np.log10(.05),ls=':',lw=.7,color='gray');c.legend(loc='best');axlab(c,'C  External TXNL1 gene tests')
 pp=pops[pops.locus_rank_among_scored.notna()].sort_values('locus_rank_among_scored');d.barh(range(len(pp)),pp.PoPS_Score,color=[rust if k=='TXNL1' else gray for k in pp.gene]);d.set_yticks(range(len(pp)),pp.gene);d.invert_yaxis();d.set_xlabel('PoPS score');axlab(d,'D  Within-region PoPS ordering');save(f,19,{'AB_variant':sr,'C_MAGMA':mg,'C_TWAS':tw,'D_pops':pp})
 q=load('cis/regional_gene_context_complete.tsv');q1=q[q.p12==.00001];mat=q1.pivot(index='gene',columns='context',values='PP4').sort_index();f=gg(h=6.0);a,b,c,d=axs(f).flat
 cov=load('external/model_coverage.tsv');cnt=cov.groupby('tissue').model_available.sum().sort_values();short={'Brain_Spinal_cord_cervical_c-1':'Spinal cord','Cells_Cultured_fibroblasts':'Fibroblasts','Muscle_Skeletal':'Muscle','Nerve_Tibial':'Tibial nerve','Whole_Blood':'Blood'}
 a.barh(range(len(cnt)),cnt,color=teal);a.set_yticks(range(len(cnt)),[short.get(k,k) for k in cnt.index]);a.set_xlabel('Available models / 48 regional genes');axlab(a,'A  GTEx prediction coverage')
 focus=focus.fillna({'mol_name':'Null','tissue':'Null'});fp=focus[focus.in_cred_set_pop1==1].sort_values('pips_pop1');b.barh(range(len(fp)),fp.pips_pop1,color=[rust if k=='TXNL1' else blue for k in fp.mol_name]);b.set_yticks(range(len(fp)),[str(v.mol_name)+' / '+short.get(v.tissue,v.tissue) for _,v in fp.iterrows()]);b.set_xlim(0,1);b.set_xlabel('Model inclusion probability');axlab(b,'B  Native 90% FOCUS set')
 cmap=mpl.colormaps.get_cmap('Blues').copy() if hasattr(mpl,'colormaps') else plt.get_cmap('Blues').copy();cmap.set_bad('#E1E3E3')
 ims=c.imshow(mat,cmap=cmap,vmin=0,vmax=1,aspect='auto');c.set_yticks(range(len(mat)),mat.index);c.set_xticks(range(len(mat.columns)),[v.replace('brain_spinal_cord_cervical_c-1','spinal cord').replace('monocyte_BLUEPRINT','monocyte').replace('cells_cultured_','').replace('macrophage_naive','macrophage').replace('_',' ') for v in mat.columns],rotation=46,ha='right');axlab(c,'C  ABF PP4 at primary joint prior');f.colorbar(ims,ax=c,shrink=.65)
 qq=q[(q.gene.isin(['TXNL1','WDR7'])) & (q.dataset_id=='QTD000021')].sort_values('p12');xx=np.arange(3)
 for name,col,m in [('TXNL1',rust,'o'),('WDR7',blue,'s')]:
  s=qq[qq.gene==name];d.plot(xx,s.PP4,color=col,marker=m,label=name)
 d.set_xticks(xx,['1 × 10⁻⁶','5 × 10⁻⁶','1 × 10⁻⁵']);d.set_ylim(0,1.02);d.set_xlabel('Shared prior, p12');d.set_ylabel('Monocyte ABF PP4');d.legend();d.axhline(.8,ls=':',lw=.7,color='gray');axlab(d,'D  Regional competition by prior');save(f,20,{'A_coverage':cov,'B_FOCUS':focus,'C_full_eligibility':q,'D_prior':qq})
 sc=load('atlas/scdrs_group_results.tsv');sub=load('atlas/subtype_eligibility.tsv');mg=load('atlas/magma_type_primary.tsv');sl=load('atlas/cellect_ldsc_all_types.tsv');bk=load('atlas/backup_scdrs/scdrs_group_results.tsv')
 f=gg(h=6.0);a,b,c,d=axs(f).flat;su=sub[sub.primary==True].set_index('type').sort_index()
 a.imshow(su[['N2','N3','N4']],vmin=0,cmap='Blues',aspect='auto');a.set_xticks(range(3),['N2','N3','N4']);a.set_yticks(range(len(su)),su.index)
 for i,row in enumerate(su[['N2','N3','N4']].values):
  for j,v in enumerate(row):a.text(j,i,str(v),ha='center',va='center',color='white' if v>su[['N2','N3','N4']].values.max()*.6 else ink,fontsize=7)
 axlab(a,'A  Cells in each eligible subtype');ss=sc[sc.eligible_primary==True].pivot(index='type',columns='branch',values='assoc_mcp_BH').reindex(su.index)[['primary','minus_TXNL1','minus_chr18','omit_N2','omit_N3','omit_N4']]
 image=b.imshow(-np.log10(ss),vmin=0,vmax=2.4,aspect='auto',cmap='Blues');b.set_yticks(range(len(ss)),ss.index);b.set_xticks(range(6),['Primary','No TXNL1','No chr18','No N2','No N3','No N4'],rotation=48,ha='right')
 for i in range(len(ss)):
  for j,v in enumerate(ss.iloc[i]):
   if v<.05:b.text(j,i,'+',color='white',ha='center',va='center',fontsize=8)
 f.colorbar(image,ax=b,shrink=.6,label='−log10(q)');axlab(b,'B  scDRS group association')
 for j,(frame,field,col) in enumerate([(mg,'BH',teal),(sl,'BH',gold)]):
  x=frame.set_index('type').reindex(su.index)[field];c.scatter(-np.log10(x),np.arange(len(x))+.10*(-1 if j==0 else 1),marker=['o','s'][j],color=col,label=['MAGMA','CELLECT'][j])
 c.axvline(-np.log10(.05),ls=':',lw=.7,color='gray');c.set_yticks(range(len(su)),su.index);c.invert_yaxis();c.set_xlabel('−log10(q)');c.legend();axlab(c,'C  Conditional comparator tests')
 bb=bk[bk.eligible_primary==True].sort_values('assoc_mcp_BH');d.barh(range(len(bb)),-np.log10(bb.assoc_mcp_BH),color=[rust if v=='DRG Neuron' else gray for v in bb.type]);d.set_yticks(range(len(bb)),bb.type.str.replace('Pericyte/Smooth muscle','Pericyte / smooth m.',regex=False));d.invert_yaxis();d.set_xlabel('Adult broad classes: −log10(q)');d.axvline(-np.log10(.05),ls=':',lw=.7,color='gray');axlab(d,'D  Separate adult reference');save(f,21,{'A_types':sub,'B_scdRS':sc,'C_MAGMA':mg,'C_CELLECT':sl,'D_adult':bk})
 raw=load('core/CEL_RMA_LOO.tsv');author=load('core/limma_leave_one_pool.tsv');pool=load('new/pool_values.tsv');gsea=load('core/GSEA_family_summary.tsv');gs=load('core/GSEA_all_sets.tsv.gz')
 f=gg(h=5.4);a,b,c,d=axs(f).flat
 for ax,field,t in [(a,'raw_CEL_RMA','A  Matched-platform CEL RMA'),(b,'author_SST_RMA','B  Author SST-RMA matrix')]:
  for j,(key,col) in enumerate([('Sham',gray),('CCD',rust)]):
   vals=pool[pool.group==key][field];ax.scatter(np.linspace(-.09,.09,len(vals))+j,vals,color=col);ax.plot([j-.16,j+.16],[vals.mean()]*2,color=ink,lw=1.0)
  ax.set_xticks([0,1],['Sham pools','CCD pools']);ax.set_xlim(-.38,1.38);ax.set_ylabel('Log2 array intensity');axlab(ax,t)
 for dd,l,col,dy in [(raw,'CEL RMA',teal,-.12),(author,'Author matrix',rust,.12)]:
  dd=dd.sort_values('omit');y=np.arange(9)+dy;c.errorbar(dd.effect,y,xerr=[dd.effect-dd.lo,dd.hi-dd.effect],fmt='o',color=col,ms=3,lw=.8,label=l)
 c.set_yticks(range(9),[k.replace('GSM430','') for k in sorted(raw.omit)]);c.set_ylabel('Omitted pool: GSM430…');c.axvline(0,color='gray',ls=':',lw=.8);c.set_xlabel('CCD − sham (log2 intensity, 95% CI)');c.legend(fontsize=6.5);axlab(c,'C  Leave-one-pool-out estimates')
 select=gs[(gs.contrast.isin(['GSE145222_CEL','GSE246156_L5_DRGs_day7'])) & gs.pathway.isin(['GO:0034599','GO:0006119','GO:0070997'])]; lab=['Oxidative stress','Oxidative phosphorylation','Neuron death']
 for j,(k,cs,m) in enumerate([('GSE145222_CEL',rust,'o'),('GSE246156_L5_DRGs_day7',teal,'s')]):
  vals=select[select.contrast==k].set_index('pathway').reindex(['GO:0034599','GO:0006119','GO:0070997']);d.scatter(vals.NES,np.arange(3)+(.09 if j else -.09),color=cs,marker=m,label=['CCD CEL','L5 day 7'][j])
 d.axvline(0,lw=.65,color='gray');d.set_yticks(range(3),lab);d.set_xlabel('Normalized enrichment score');d.legend();axlab(d,'D  Exploratory GO term comparison');save(f,22,{'AB_pools':pool,'C_CEL_loo':raw,'C_author_loo':author,'D_GO':select})
if __name__=='__main__':run()
