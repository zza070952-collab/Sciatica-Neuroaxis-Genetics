"""Rebuild the publication plates and their English legends from compact, author-derived inputs."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.2,'axes.labelsize':7.5,
    'xtick.labelsize':7,'ytick.labelsize':7,'axes.linewidth':.6,'pdf.fonttype':42,'svg.fonttype':'none',
    'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','figure.dpi':110})
INK='#243440'; MID='#607481'; TEAL='#23697A'; OCH='#947134'; SOFT='#DCE4E8'; RED='#A4564D'; PALE='#F1F5F6'
def top(f,x,y,letter,title):
    f.text(x,y,letter,va='top',size=10.7,weight='bold',color=TEAL)
    f.text(x+.027,y-.001,title,va='top',size=8.8,weight='semibold',color=INK)
def axes(f,r,off=True):
    ax=f.add_axes(r)
    if off:ax.axis('off')
    return ax
def tx(ax,x,y,s,**k):
    kw={'size':7.25,'color':INK,'va':'center','ha':'left','transform':ax.transAxes,'clip_on':False}
    kw.update(k);return ax.text(x,y,str(s),**kw)
def rule(ax,y):
    ax.plot([0,1],[y,y],color=SOFT,lw=.55,transform=ax.transAxes,clip_on=False)
def head(ax,cols,y=.94):
    for x,n,al in cols:tx(ax,x,y,n,ha=al,weight='bold',color=MID,size=6.85)
    rule(ax,y-.09)
def rows(ax,y,cols):
    for x,val,al,col in cols:tx(ax,x,y,val,ha=al,color=col)
def qfmt(v):return 'NA' if pd.isna(v) else (f'{v:.2e}' if v<.001 else f'{v:.3f}')
def pname(v): return f'{v:.1e}' if v<.001 else f'{v:.3f}'
def save(fig,out,name):
    fig.savefig(out/(name+'.pdf'))
    fig.savefig(out/(name+'.svg'))
    fig.savefig(out/(name+'.tif'),dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(out/(name+'_preview.png'),dpi=170)
    plt.close(fig)
def frame_line(f,y):
    f.add_artist(plt.Line2D([.02,.98],[y,y],transform=f.transFigure,lw=.65,color=SOFT))
def fig21(d,out):
    region=d('S21_region').iloc[0]; marks=d('S21_markers')
    ld=d('S21_LD');genes=d('S21_genes').set_index('gene_symbol');qtl=d('S21_QTL').set_index('context')
    shared=d('S21_shared').iloc[0];cov=d('S21_context_coverage')
    f=plt.figure(figsize=(180/25.4,178/25.4))
    top(f,.025,.985,'A','Positions of six index markers')
    top(f,.524,.985,'B','LD with rs582183')
    ax=axes(f,[.025,.746,.452,.172]);head(ax,[(.0,'Marker','left'),(.47,'Position (Mb)','center'),(.985,'Sciatica P','right')],1.02)
    start,end=region.build38_start/1e6,region.build38_end/1e6
    for j,r in marks.sort_values('position38').reset_index(drop=True).iterrows():
        y=.835-j*.145; c=TEAL if r.rsid in ['rs579636','rs582183'] else MID
        tx(ax,0,y,r.rsid,color=c)
        xx=.33+.39*(r.position38/1e6-start)/(end-start)
        ax.plot([.33,.72],[y,y],color=SOFT,lw=.7,transform=ax.transAxes)
        ax.plot(xx,y,'D' if c==TEAL else 'o',color=c,ms=3.7,transform=ax.transAxes)
        tx(ax,.985,y,pname(r.SCIATICA_p),ha='right',color=c)
    for x,s in [(.33,f'{start:.2f}'),(.72,f'{end:.2f}')]:tx(ax,x,-.13,s,ha='center',color=MID,size=6.8)
    tx(ax,0,-.37,f'Chr 18, GRCh38   |   {int(region.n_gwas_variants):,} variants in full scan',color=MID,size=7.15)
    b=axes(f,[.524,.74,.45,.181]);panelids=['FUSION_EUR','MAGMA_EUR','MAGMA_FIN_nested']; names=['Sparse EUR','EUR','FIN subset']
    xs=[.425,.695,.995];header=[(0,'Partner','left')]+[(x,n,'right') for x,n in zip(xs,names)]
    head(b,header,1.005)
    for x,p in zip(xs,panelids):tx(b,x,.82,'n = '+str(int(ld[ld.reference==p].n_reference_samples.iloc[0])),ha='right',size=6.9,color=MID)
    partners=['rs579636','rs599550','rs784256','rs596668','rs4608411']
    for j,p in enumerate(partners):
        y=.65-j*.161;tx(b,0,y,p,color=TEAL if j==0 else INK)
        for x,ref in zip(xs,panelids):
            v=ld.loc[(ld.reference==ref)&(ld.partner==p),'r2'].iloc[0]
            tx(b,x,y,'NA' if pd.isna(v) else (f'{v:.1f}' if v==1 else (f'{v:.1e}' if v<.0001 else f'{v:.4f}')),ha='right',color=MID if pd.isna(v) else (TEAL if v==1 else INK))
    tx(b,0,-.34,'Measured r²; NA = marker absent from panel.',color=MID,size=7.15)
    frame_line(f,.659)
    top(f,.025,.636,'C','Genes within the comparison region')
    top(f,.524,.636,'D','TXNL1 across full-cis QTL contexts')
    c=axes(f,[.025,.401,.452,.164]);head(c,[(0,'Gene','left'),(.47,'MAGMA q','right'),(.72,'TWAS q','right'),(.993,'Coloc','right')],1.06)
    for j,g in enumerate(['TXNL1','WDR7','TCF4','CCDC68','LINC01415']):
        y=.85-j*.185;r=genes.loc[g];color=TEAL if g=='TXNL1' else INK
        rows(c,y,[(0,g,'left',color),(.47,qfmt(r.MAGMA_q),'right',TEAL if r.MAGMA_q<.05 else INK),
             (.72,qfmt(r.FUSION_top_q),'right',TEAL if r.FUSION_top_q<.05 else INK),
             (.993,'Tested' if r.coloc_status.startswith('tested;') else 'NT','right',color if g=='TXNL1' else MID)])
    tx(c,0,-.25,'TWAS: best available tissue. NT = not tested.',color=MID,size=7.15)
    dd=axes(f,[.524,.394,.45,.172]);head(dd,[(0,'QTL context','left'),(.52,'ABF PP4','right'),(.74,'Clean','right'),(.997,'SuSiE','right')],1.05)
    pairs=[('monocyte_BLUEPRINT','Monocyte'),('skeletal_muscle','Skeletal muscle'),('macrophage_naive','Macrophage'),('spinal_cord','Spinal cord'),('fibroblast','Fibroblast'),('tibial_nerve','Tibial nerve'),('whole_blood','Whole blood')]
    for j,(key,name) in enumerate(pairs):
        y=.87-j*.128;r=qtl.loc[key]
        sus=f'{r.susie_PP4:.3f}' if pd.notna(r.susie_PP4) else ('No pair' if 'NO_SIGNAL_PAIR' in r.susie_status else 'Not run')
        rows(dd,y,[(0,name,'left',TEAL if j==0 else INK),(.52,f'{r.abf_PP4:.5f}','right',INK),
             (.74,f'{r.clean_PP4:.5f}','right',INK),(.997,sus,'right',TEAL if j==0 else MID)])
    tx(dd,0,-.21,'Clean = ABF after ambiguous identities were removed.',size=6.85,color=MID)
    frame_line(f,.336)
    top(f,.025,.313,'E','What the shared signal resolves')
    top(f,.524,.313,'F','Usable and strong QTL contexts')
    e=axes(f,[.025,.048,.452,.20])
    m=qtl.loc['monocyte_BLUEPRINT']; ee=shared
    head(e,[(0,'Monocyte signal / rs582183-T','left'),(.99,'Estimate','right')],1.03)
    values=[('Shared signal-pair PP4',f'{m.susie_PP4:.4f}'),('SNP posterior given sharing',f'{ee.conditional_on_H4_SNP_PP:.4f}'),
        ('95% CS, GWAS / eQTL',f'{int(ee.GWAS_cs_n)} / {int(ee.QTL_cs_n)}'),('Marginal PIP, GWAS / eQTL',f'{ee.susie_gwas_marginal_PIP:.3f} / {ee.susie_qtl_marginal_PIP:.3f}'),
        ('GWAS effect (log OR)',f'{ee.gwas_beta:+.4f}'),('Monocyte eQTL effect',f'{ee.qtl_aligned_beta:+.4f}')]
    for j,(n,v) in enumerate(values):
        y=.84-j*.155;rows(e,y,[(0,n,'left',INK),(.99,v,'right',TEAL if j<2 else INK)])
    tx(e,0,-.145,'Effect allele T; other allele C. Effect units differ.',size=7.05,color=MID)
    ff=axes(f,[.621,.077,.305,.167],False);ff.spines['left'].set_visible(False)
    ff.barh(range(len(cov)),cov.tested,color=SOFT,height=.54)
    ff.barh(range(len(cov)),cov.strong,color=TEAL,height=.54)
    for i,r in cov.iterrows():ff.text(r.tested+.14,i,f'{r.strong}/{r.tested}',va='center',size=6.9,color=INK)
    ff.set_xlim(0,8.6);ff.set_xticks([0,2,4,6]);ff.set_xlabel('Number of contexts');ff.set_yticks(range(len(cov)),cov.gene)
    ff.invert_yaxis();ff.tick_params(axis='y',length=0,pad=3)
    f.text(.524,.256,'Dark: ABF PP4 ≥ 0.80     Light: all other usable contexts',size=6.9,color=MID)
    save(f,out,'FigureS21')
    return ('Supplementary Figure S21 | Regional markers and allele-aligned regulatory evidence at TXNL1. '
       '(A) Positions and FinnGen DF13 strict-sciatica P values for six selected markers, not a complete external association curve. Diamonds mark the current regional GWAS lead and the shared-signal representative; circles mark previously reported back- or neck/shoulder-pain variants. '
       '(B) Dosage r² with rs582183 for the observed allele pair in each reference. FIN is a subset of EUR; NA denotes an absent marker. Low LD between the compared markers is not a cross-study conditional test. '
       '(C) MAGMA and best five-tissue FUSION global q values for genes in the fixed region; NA denotes an unavailable test, and NT a gene outside the original targeted colocalization set. '
       '(D) Original and identity-filtered ABF PP4 across seven contexts. Muscle was fitted without a reportable SuSiE signal pair; five contexts were not fitted. '
       '(E) Monocyte shared signal-pair probability, SNP posterior conditional on that pair, separate marginal PIPs and 95% credible-set (CS) sizes. Effect estimates refer to the same allele on different scales. '
       '(F) Counts of strong and usable contexts in the original five-candidate display. Regional comparison and direction checks followed nomination. See Additional file 2, Tables S11–S12.')

def fig22(d,out):
    est=d('S22_estimates');cts=d('S22_counts');eligible=d('S22_eligibility').set_index('marker_program')
    sample=d('S22_sample').iloc[0];gm=d('S22_mapping').set_index('mapping_status').n_genes
    corr=d('S22_profile_correlations').set_index('profile')
    f=plt.figure(figsize=(180/25.4,169/25.4))
    top(f,.025,.981,'A','Eligibility by broad marker class')
    top(f,.538,.981,'B','Nuclei by independent donor')
    a=axes(f,[.025,.699,.476,.212])
    head(a,[(0,'Class','left'),(.726,'Assigned','right'),(.995,'Donors*','right')],1.02)
    names=['Mechanoreceptor','Nociceptor','Schwann cell','Proprioceptor','Satellite glial cell','Macrophage/immune cell','Vascular','Fibroblast']
    for i,key in enumerate(names):
        row=eligible.loc[key]; y=.85-i*.118; color=TEAL if row.eligibility=='TESTED' else MID
        rows(a,y,[(0,key,'left',color),(.726,f'{int(row.assigned_nuclei_total)}','right',color),(.995,f'{int(row.eligible_donors)}','right',color)])
    tx(a,0,-.17,'* ≥20 nuclei per donor; ≥3 donors needed for testing.',size=6.95,color=MID)
    b=axes(f,[.538,.699,.433,.212]); donor_order=['hDRG1','hDRG2','hDRG3/5','hDRG4','hDRG6']; classes=['Mechanoreceptor','Nociceptor','Schwann cell']
    head(b,[(0,'Donor','left'),(.49,'Mech.','right'),(.72,'Noci.','right'),(.996,'Schwann','right')],1.02)
    for i,donor in enumerate(donor_order):
        y=.82-i*.149;tx(b,0,y,donor)
        for k,cl in enumerate(classes):
            r=cts[(cts.celltype==cl)&(cts.donor==donor)].iloc[0]
            tx(b,[.49,.72,.996][k],y,int(r.n_cells),ha='right',color=TEAL if r.include_donor_in_class and r.class_eligible else MID)
    tx(b,0,-.034,f'{int(sample.QC_nuclei):,} nuclei  /  {int(sample.preparations)} preparations  /  {int(sample.donors)} donors',weight='bold',color=INK,size=7.1)
    tx(b,0,-.17,'hDRG3/5: two preparations from one donor.',size=6.95,color=MID)
    frame_line(f,.634)
    top(f,.025,.609,'C','Relative expression and genome-wide gene association')
    t=axes(f,[.026,.332,.944,.194]);head(t,[(.012,'Analysis','left'),(.284,'Class','left'),(.905,'P¹','right'),(.985,'BH q','right')],1.08)
    ax=axes(f,[.483,.332,.28,.194],False);ax.spines['left'].set_visible(False)
    ax.set_ylim(-.55,5.55);ax.set_xlim(-.49,.49);ax.set_xticks([-.4,0,.4]);ax.set_yticks([])
    ax.axvline(0,color=MID,lw=.7,ls=':');ax.set_xlabel('MAGMA coefficient (95% CI)',labelpad=2)
    ordered=[]
    for branch,display in [('primary','Sciatica'),('noMHC','Sciatica, no MHC'),('LDH_structural','LDH reference')]:
        for cl in classes[:2]:
            ordered.append((display,cl,est[(est.analysis==branch)&(est.celltype==cl)].iloc[0]))
    for j,(display,cl,r) in enumerate(ordered):
        pos=5-j; y=(pos+.55)/6.1
        if j%2==0:tx(t,.012,y,display,color=INK)
        tx(t,.284,y,cl,color=MID)
        ax.errorbar(r.beta,pos,xerr=1.96*r.SE,fmt='o' if cl==classes[0] else 's',ms=4,mfc=TEAL if cl==classes[0] else 'white',mec=TEAL,ecolor=TEAL,capsize=2,lw=1)
        tx(t,.905,y,f'{r.P:.3f}',ha='right');tx(t,.985,y,f'{r.BH_q:.3f}',ha='right')
    f.text(.034,.261,'¹ Positive one-sided test; correction within each phenotype and branch.',color=MID,size=7)
    frame_line(f,.238)
    top(f,.025,.212,'D','Leave-one-donor-out estimates')
    top(f,.538,.212,'E','Genes in the primary analysis')
    e=axes(f,[.025,.016,.475,.14]);head(e,[(0,'Omit','left'),(.72,'Mech. β','right'),(.99,'Noci. β','right')],1.03)
    for j,donor in enumerate(donor_order):
        y=.81-j*.18;tx(e,0,y,donor)
        for cl,x in zip(classes[:2],[.72,.99]):
            r=est[(est.analysis=='LODO')&(est.omitted_donor==donor)&(est.celltype==cl)].iloc[0]
            tx(e,x,y,'NE' if pd.isna(r.beta) else f'{r.beta:+.3f}',ha='right',color=MID if pd.isna(r.beta) else INK)
    g=axes(f,[.538,.016,.433,.14]);items=[('Original MAGMA genes',gm['MAGMA_full_primary_universe']),('One-to-one match',gm['mapped_before_expression_filter']),('Both classes unexpressed',gm['all_eligible_classes_zero']),('Genes tested',gm['included'])]
    for j,(s,n) in enumerate(items):
        y=.98-j*.211;tx(g,.0,y,s);tx(g,.99,y,f'{int(n):,}',ha='right',weight='bold' if j==3 else 'normal',color=TEAL if j==3 else INK)
    tx(g,0,.03,'Class-profile Pearson r',size=7.1,color=MID);tx(g,.99,.03,f'{corr.loc["Mechanoreceptor","Nociceptor"]:.3f}',ha='right',size=7.1,color=MID)
    save(f,out,'FigureS22')
    return ('Supplementary Figure S22 | Post-nomination DRG gene-property analysis. '
      '(A,B) GSE168243 nuclei and distinct donors by frozen broad marker-defined class. Zero assigned nuclei is a count, not a null association. '
      f'Only mechanoreceptors ({int(ordered[0][2].N_cells)} eligible nuclei) and nociceptors ({int(ordered[1][2].N_cells)}) met the threshold in four donors each. Teal counts in B contributed to the tested expression profiles; hDRG3 and hDRG5 were merged before eligibility assessment. '
      '(C) MAGMA coefficients and 95% Wald intervals (point ± 1.96 SE) for six tests. P values are for positive one-sided associations; BH q values were calculated across the two classes within each branch. LDH is a shared-control structural reference, not replication. Neither class showed a corrected association in strict sciatica. '
      '(D) Sciatica coefficients after donor omission, retaining the same conditioned model. NE denotes non-estimability due to collinearity, not zero: seven of ten estimates were available. '
      '(E) Gene overlap and expression coverage. Conditioning on the mean of the two eligible profiles tests relative expression across GWAS genes, not enrichment across all DRG populations or the regulation of TXNL1 in neurons. Additional file 2, Table S13 gives the full results.')

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--inputs',required=True,type=Path);a.add_argument('--out',required=True,type=Path);args=a.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    d=lambda n: pd.read_csv(args.inputs/(n+'.tsv'),sep='\t')
    for k,fn in [(21,fig21),(22,fig22)]:
        legend=fn(d,args.out);(args.out/f'FigureS{k}_legend.md').write_text(legend+'\n',encoding='utf-8')
