"""Rebuild the final computational plates from frozen tables. No model fitting."""
import os,sys,re,hashlib,shutil,json
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch,Rectangle
from matplotlib.colors import TwoSlopeNorm
import numpy as np,pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[2]; W=ROOT.parent
R=Path(os.environ.get("SCIATICA_RESULTS_ROOT",W/"revision_multimethod_20261210"))
P=Path(os.environ.get("SCIATICA_PANEL_ROOT",W/"phase8_work/source_data_input/main_figure_tsv"))
X=Path(os.environ.get("SCIATICA_20261128_FIG4",W/"publication_20261128/staging/fig4/outputs"))
T=ROOT/"source_data"/"figure_inputs"; S=ROOT/"source_data"/"main_figures"; OUT=Path(os.environ.get("SCIATICA_FIGURE_EXPORT_ROOT",ROOT));J=OUT/"journal_upload";V=OUT/"figure_previews"
PACKAGED=os.environ.get("SCIATICA_FIGURE_REPLAY_PACKAGED")=="1" or not (P/"Figure2"/"A_GWAS.tsv").exists()
for f in (S,J,V,ROOT/"audit",ROOT/"writing_handoff"):f.mkdir(exist_ok=True,parents=True)
SCI="#1F6F78";GOLD="#B9852B";TX="#B65346";BLUE="#3E78A8";NAVY="#19364D";GRAY="#697680";LIGHT="#D6E2E4";INK="#263740";VIOLET="#766B88"
GC={"TXNL1":TX,"MAPK3":BLUE,"FGFR3":"#D3A332","PDPR":VIOLET,"GFPT1":"#8B7E91","WDR7":"#826B98"}
TC={"Nerve_Tibial":("#0072B2","Nerve"),"Brain_Spinal_cord_cervical_c-1":("#CC79A7","Cord"),"Whole_Blood":("#D55E00","Blood"),"Muscle_Skeletal":("#009E73","Muscle"),"Cells_Cultured_fibroblasts":("#E69F00","Fib.")}
mpl.rcParams.update(json.loads(Path(__file__).with_name("style_config.json").read_text(encoding="utf8")))
def src(f):return pd.read_csv(f,sep="\t",keep_default_na=False,na_values=["","NA","nan"])
def pk(i,n):return src(S/f"Figure{i}"/(n+".tsv.gz"))
def old(i,n):
 if not PACKAGED:return src(P/f"Figure{i}"/(n+".tsv"))
 nm={(4,"B_candidate_heatmap"):"B_tissue_Z",(4,"D_joint"):"C_joint",(6,"A_UMAP"):"A_spinal_display",(6,"D_celltype_association"):"B_spatial_association"}.get((i,n),n)
 t=pk(i,nm)
 if (i,n)==(4,"D_joint"):t["FILE"]=t.tissue
 return t
def rev(branch,n):
 if not PACKAGED:return src(R/branch/"review"/n)
 mappings={"phenotype_qc_baseline.tsv":(1,"phenotype_qc"),"focus_all_models.tsv":(4,"F_FOCUS_all"),"results/subtype_eligibility.tsv":(6,"D_coverage"),"results/backup_scdrs/gene_set_coverage.tsv":(1,"backup_coverage"),"regional_gene_context_complete.tsv":(1,"regional_contracts_replay"),"results/cell_qc.tsv":(1,"somata_plot_qc"),"susie_signal_pairs.tsv":(4,"E_SuSiE"),"results/scdrs_group_results.tsv":(6,"E_association"),"results/backup_scdrs/scdrs_group_results.tsv":(6,"G_external"),"Txnl1_all_contrasts.tsv":(7,"A_C_contrasts"),"GSEA_all_sets.tsv.gz":(7,"E_GO"),"CEL_RMA_LOO.tsv":(7,"D_CEL_LOO"),"limma_leave_one_pool.tsv":(7,"D_author_LOO")}
 return pk(*mappings[n])
def save_data(i,n,t):
 if PACKAGED:return
 d=S/f"Figure{i}";d.mkdir(exist_ok=True);t.to_csv(d/(n+".tsv.gz"),sep="\t",index=False,compression={"method":"gzip","mtime":0},na_rep="NA")
def head(f,x,y,letter,title):
 f.text(x,y,letter,fontsize=10.5,color=NAVY,weight="bold",va="center")
 f.text(x+.036,y,title,fontsize=8.1,color=INK,weight="semibold",va="center")
def ax(f,pos):
 a=f.add_axes(pos);a.tick_params(length=2,pad=2,width=.55);return a
def chrticks(a,x,ch):
 m=pd.DataFrame({"x":x,"ch":ch}).groupby("ch").x.agg(["min","max"]).mean(axis=1)
 a.set_xticks(m,[str(c) if c<12 or c%2 else "" for c in m.index]);a.set_xlabel("Chromosome",labelpad=8.5)
 for c in m.index:
  if c>=12 and not c%2:a.annotate(str(c),(m[c],0),xycoords=a.get_xaxis_transform(),xytext=(0,-10),textcoords="offset points",ha="center",va="top",size=6.0)
def fig(h):return plt.figure(figsize=(180/25.4,h/25.4),facecolor="white")
def export(f,i):
 f.savefig(V/f"Figure{i}.pdf",dpi=400);f.savefig(V/f"Figure{i}.svg",dpi=400);f.savefig(V/f"Figure{i}.png",dpi=200)
 f.savefig(J/f"Figure{i}.tif",dpi=600,pil_kwargs={"compression":"tiff_lzw"});plt.close(f)
def hlineplot(a,y,v,col):a.hlines(y,0,v,color=LIGHT,lw=1.4);a.scatter(v,y,s=14,c=col,zorder=3,edgecolors="none")
neg=lambda x:-np.log10(np.asarray(x,dtype=float))
def lab(a,x,y,txt,off=(4,4),col=INK):a.annotate(txt,(x,y),xytext=off,textcoords="offset points",fontsize=6.6,color=col,arrowprops=dict(arrowstyle="-",color=col,lw=.48),ha="right" if off[0]<0 else "left")
def bbox(a):a.set_axis_off()
def F1():
 f=fig(169); a=f.add_axes([0,0,1,1]);a.set_axis_off()
 qc=rev("core","phenotype_qc_baseline.tsv").set_index("trait");focus=rev("external","focus_all_models.tsv");elig=rev("atlas","results/subtype_eligibility.tsv");dd=rev("atlas","results/backup_scdrs/gene_set_coverage.tsv").iloc[0]
 nsc=old(5,"F_donor");fs=old(4,"A_FUSION");jd=old(4,"D_joint");reg=rev("cis","regional_gene_context_complete.tsv");c=reg[reg.p12.eq(1e-5)&reg.PP4.notna()];cell=rev("atlas","results/cell_qc.tsv");animal=src(T/"pool_values.tsv");gene=old(3,"D_E_gene_classes")
 save_data(1,"phenotype_qc",qc.reset_index());save_data(1,"backup_coverage",dd.to_frame().T)
 save_data(1,"regional_contracts_replay",reg[["gene_id","gene","dataset_id","p12","PP4"]])
 save_data(1,"somata_plot_qc",cell[["kept","type","cell","TXNL1_reads","reads"]])
 design=pd.DataFrame([("Discovery / discovery phenotype","FinnGen DF13 strict sciatica",f"{qc.loc['SCIATICA','n_case']:,} cases  /  {qc.loc['SCIATICA','n_control']:,} controls","LDSC  ·  common-variant association"),
 ("Comparator / shared controls","Lumbar disc prolapse",f"{qc.loc['LDH','n_case']:,} cases  /  same control set","Related phenotype; not replication"),
 ("Gene-level signal","Gene and pathway association",f"{gene.fdr_SCIATICA.notna().sum():,} genes  /  {(gene.fdr_SCIATICA<.05).sum()} at FDR < 0.05","MAGMA  ·  MHC sensitivity"),
 ("Predicted expression","Five prespecified tissues",f"{len(fs):,} models  /  {len(jd)} joint-retained","Genetics-only candidate set fixed first"),
 ("Regional competition","cis regulation and FOCUS",f"{len(c)} eligible ABF pairs  /  {len(focus)-1} FOCUS models","TXNL1 and WDR7 compared within locus"),
 ("Human spatial context","Adult lumbar spinal cord",f"{nsc.n_sections.sum()} sections  /  {len(nsc)} donors  /  {nsc.n_spots.sum():,} spots","gsMap per section → donor → across donors"),
 ("Human cellular context","Spinal nuclei and deep DRG",f"{cell.kept.sum():,} somata  /  {int(elig.primary.sum())} eligible DRG subtypes",f"Second atlas: {int(dd.n_donors)} adult donors; broad classes"),
 ("Disease context","Public rat DRG transcriptomes",f"CCD: {sum(animal.group=='CCD')} pools  /  sham: {sum(animal.group=='Sham')} pools","Other injury models as comparators"),
 ("Perturbation readout","Human sensory neurons","3 siRNAs  /  coding-sequence rescue","Transcript-specific qPCR and CCK-8")],columns=["role","subject","key","boundary"]);save_data(1,"study_layers",design)
 tiers=[(.94,"01   DISCOVERY","FinnGen DF13",SCI),(.68,"02   GENE AND REGULATORY EVIDENCE","Discovery + post-nomination regional tests",SCI),(.415,"03   EVIDENCE IN TISSUE AND CELLS","Independent tissue references, not independent discovery GWAS",BLUE),(.155,"04   EXPERIMENTAL FOLLOW-UP","Rank preserved: TXNL1 → MAPK3 → FGFR3",TX)]
 def strip(y,s,t,col):
  a.add_patch(Rectangle((.035,y),.93,.042,color="#EDF2F3",ec="none"));a.add_patch(Rectangle((.035,y),.009,.042,color=col,ec="none"));a.text(.054,y+.020,s,va="center",size=8,color=col,weight="bold");a.text(.945,y+.020,t,ha="right",va="center",size=6.55,color=GRAY)
 for y,s,t,col in tiers:strip(y,s,t,col)
 def card(x,y,w,h,row,col,compact=False):
  a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.003,rounding_size=.008",facecolor="#F7F9FA",edgecolor=LIGHT,lw=.65))
  a.text(x+.014,y+h-.023,row.role.upper(),color=col,size=6.15,weight="bold",va="center")
  a.text(x+.014,y+h-.060,row.subject,size=7.6,weight="bold",va="center")
  a.text(x+.014,y+h-.099,row.key,size=6.7,va="center")
  a.text(x+.014,y+.025,row.boundary,size=6.12,color=GRAY,va="center")
 for i in range(2):card(.04+.47*i,.745,.448,.168,design.iloc[i],SCI)
 for j,i in enumerate([2,3,4]):card(.04+j*.312,.486,.294,.165,design.iloc[i],SCI)
 for j,i in enumerate([5,6,7]):card(.04+j*.312,.225,.294,.164,design.iloc[i],BLUE)
 gw=old(2,"A_GWAS");sm=gw.groupby("chr",as_index=False).agg(max_neglog10p=("neglog10p","max"));save_data(1,"discovery_chromosome_peaks",sm)
 for xx,tt,values,col in [(.362,"Peak by chr",sm.max_neglog10p,SCI),(.829,"Cases",qc.loc[["SCIATICA","LDH"],"n_case"],GOLD)]:
  m=f.add_axes([xx,.802,.096,.063]);m.bar(np.arange(len(values)),values,color=([SCI,GOLD] if len(values)==2 else col),width=.74,linewidth=0);m.set_title(tt,fontsize=6.0,pad=1.5,color=GRAY)
  m.set_yticks([]);m.set_xticks([]);m.spines["left"].set_visible(False)
  if len(values)==2:m.set_xticks([0,1],["SCI","LDH"],fontsize=6.0);m.tick_params(length=0,pad=.5)
 a.add_patch(FancyBboxPatch((.04,.024),.918,.105,boxstyle="round,pad=.003,rounding_size=.008",fc="#FBF5F3",ec="#E4D4CF",lw=.7))
 for x,sub,txt in [(.058,"Prioritized gene","TXNL1"),(.290,"Human sensory neurons","Three siRNAs  ·  CDS rescue"),(.652,"Retained readouts","Transcript qPCR  ·  CCK-8")]:
  a.text(x,.098,sub.upper(),size=6.5,color=TX,weight="bold");a.text(x,.053,txt,size=8.1,weight="bold")
 export(f,1)
def F2():
 names=["A_GWAS","B_loci","C_QQ","D_E_LDSC","F_rg"];g,l,q,h,r=[old(2,k) for k in names]
 for n,t in zip(names,[g,l,q,h,r]):save_data(2,n,t.drop(columns=["evidence_log"],errors="ignore"))
 f=fig(148)
 for x,y,le,ti in [(.025,.966,"A","Strict sciatica GWAS"),(.653,.966,"B","Descriptive clusters"),(.025,.426,"C","Quantile–quantile"),(.280,.426,"D","Observed h²"),(.526,.426,"E","Liability h²"),(.765,.426,"F","Genetic sharing")]:head(f,x,y,le,ti)
 a=ax(f,[.075,.595,.535,.30]);z=g[g.chr==6];off=(z.cum_x-z.position).median();a.axvspan((off+25e6)/1e9,(off+34e6)/1e9,color="#ECECEF")
 for ch,t in g.groupby("chr"):a.scatter(t.cum_x/1e9,t.neglog10p,s=.7,c=SCI if ch%2 else "#91B7BA",lw=0,rasterized=True)
 a.axhline(neg(5e-8),ls="--",lw=.7,color=TX);chrticks(a,g.cum_x/1e9,g.chr);a.set_ylabel("−log₁₀(P)");a.set_ylim(0,13);a.margins(x=.008)
 for n,ch,pos in [("FGFR3",4,1800000),("MAPK3",16,30100000),("TXNL1",18,56500000)]:
  z=g[(g.chr==ch)&(abs(g.position-pos)<1.2e6)];t=z.nsmallest(1,"p").iloc[0];lab(a,t.cum_x/1e9,t.neglog10p,n,(-8,10) if n=="MAPK3" else (1,13),GC[n])
 a=ax(f,[.772,.563,.192,.35]);l=l.sort_values("lead_p",ascending=False);hlineplot(a,np.arange(len(l)),neg(l.lead_p),SCI);a.set_yticks(range(len(l)),[f"{int(ch)} · {s}" for ch,s in zip(l.chr,l.lead_rsid)],size=6.0);a.set_xlabel("Lead −log₁₀(P)");a.set_xlim(0,13)
 a=ax(f,[.075,.115,.157,.222]);a.plot(q.expected_neglog10p,q.observed_neglog10p,color=SCI,lw=1.15);v=q.expected_neglog10p.max();a.plot([0,v],[0,v],"--",color=GRAY,lw=.65);a.set(xlabel="Expected",ylabel="Observed −log₁₀(P)")
 a=ax(f,[.331,.115,.146,.222]);z=h[h.scale.eq("observed")].set_index("trait").loc[["SCIATICA","LDH"]];a.errorbar([0,1],z.h2,yerr=1.96*z.se,fmt="none",ecolor=GRAY,capsize=3);a.scatter([0,1],z.h2,c=[SCI,GOLD],s=24);a.set(xlim=(-.6,1.6),ylim=(0,.061),ylabel="SNP h²");a.set_xticks([0,1],["Sciatica","LDH"],rotation=22)
 a=ax(f,[.584,.115,.128,.222]);z=h[h.scale.eq("liability_sensitivity")&h.trait.eq("SCIATICA")];a.errorbar(z.population_prevalence_assumption*100,z.h2,yerr=1.96*z.se,fmt="o-",lw=1,ms=3,color=SCI,capsize=2);a.set(xlabel="Prevalence (%)",ylabel="SNP h²",xticks=[5,10],xlim=(3.5,11.5))
 a=ax(f,[.786,.163,.177,.15]);t=r.iloc[0];a.errorbar(t.rg,0,xerr=1.96*t.se,fmt="o",c=TX,ms=4,capsize=3);a.set(yticks=[],xlabel="Genetic correlation",xlim=(.75,1.03),ylim=(-1,1));a.axvline(1,color=GRAY,ls=":",lw=.65)
 f.text(.785,.078,"Same release and shared controls",size=6.2,color=GRAY)
 a.text(.5,.97,f"r$_g$ = {t.rg:.4f}",transform=a.transAxes,ha="center",va="top",fontsize=6.8)
 export(f,2)
def F3():
 ns=["A_MAGMA","B_top_genes","C_pathways","D_E_gene_classes","F_MHC_sensitivity"];g,b,p,t,m=[old(3,k) for k in ns]
 for n,z in zip(ns,[g,b,p,t,m]):save_data(3,n,z)
 f=fig(159)
 for x,y,le,ti in [(.025,.962,"A","Gene-level association"),(.665,.962,"B","Leading non-MHC genes"),(.025,.532,"C","Pathway ranks"),(.499,.532,"D","Sciatica and LDH"),(.025,.242,"E","Threshold categories"),(.499,.242,"F","MHC sensitivity")]:head(f,x,y,le,ti)
 a=ax(f,[.075,.669,.52,.23]);
 for ch,z in g.groupby("chr_num"):a.scatter(z.x/1e9,z.neglog10p,s=1.2,color=SCI if int(ch)%2 else "#8EB3B7",lw=0,rasterized=True)
 a.axhline(neg(g.bonferroni_threshold.iloc[0]),ls="--",lw=.7,color=TX);chrticks(a,g.x/1e9,g.chr_num.astype(int));a.set_ylabel("−log₁₀(P)")
 for j,(gn,off) in enumerate(zip(["TXNL1","FGFR3","MAPK3","PDPR","GFPT1"],[(8,10),(-8,10),(-10,14),(4,16),(7,12)])):
  z=g[g.gene_symbol==gn].iloc[0];lab(a,z.x/1e9,z.neglog10p,gn,off,GC[gn])
 b=b.nsmallest(10,"p").sort_values("p",ascending=False);a=ax(f,[.756,.625,.2,.282]);hlineplot(a,range(len(b)),neg(b.p),[GC.get(k,SCI) for k in b.gene_symbol]);a.set_yticks(range(len(b)),b.gene_symbol);a.set_xlabel("−log₁₀(P)")
 a=ax(f,[.076,.339,.346,.140]);a.scatter(p["rank"],p.nlp,c=LIGHT,s=1,lw=0,rasterized=True);z=p[p.fdr<.05];a.scatter(z["rank"],z.nlp,c=TX,s=15);a.text(.19,.84,"Positive regulation of\nchondrocyte differentiation",transform=a.transAxes,size=6.25,va="center");a.set(xlabel="Pathway rank by nominal P",ylabel="−log₁₀(P)")
 a.set_xticks([0,4000,8000,12000],["0","4,000","8,000","12,000"])
 pal={"Neither":"#C7D1D4","LDH-dominant":GOLD,"Sciatica-first":SCI,"Shared":VIOLET};a=ax(f,[.565,.342,.39,.139])
 for k,col in pal.items():
  z=t[t["class"]==k];a.scatter(neg(z.p_LDH),neg(z.p_SCIATICA),s=1.9 if k=="Neither" else 4,c=col,lw=0,rasterized=True)
 a.set(xlabel="LDH −log₁₀(P)",ylabel="Sciatica −log₁₀(P)")
 a=ax(f,[.17,.071,.216,.125]);counts=t["class"].value_counts();ks=["Neither","LDH-dominant","Shared","Sciatica-first"];zz=np.arange(4);a.barh(zz,np.log10(counts[ks]),color=[pal[k] for k in ks]);a.set_yticks(zz,["Neither","LDH only","Both","Sciatica only"]);a.set_xlabel("log₁₀(gene count)");a.set_xlim(0,5.7)
 for y,k in zip(zz,ks):a.text(np.log10(counts[k])+.07,y,f"{counts[k]:,}",va="center",size=6.2)
 a=ax(f,[.57,.071,.385,.129]);a.scatter(neg(m.p_primary),neg(m.p_no_mhc),c=SCI,s=16);mm=max(neg(m.p_primary).max(),neg(m.p_no_mhc).max());a.plot([0,mm],[0,mm],"--",color=GRAY,lw=.6);a.set(xlabel="Primary −log₁₀(P)",ylabel="No MHC −log₁₀(P)")
 export(f,3)
def F4():
 fu=old(4,"A_FUSION");heat=old(4,"B_candidate_heatmap").set_index("gene_name");joint=old(4,"D_joint");locus=src(T/"regional_monocyte.tsv")
 fo=rev("external","focus_all_models.tsv").sort_values("pips_pop1",ascending=True,ignore_index=True)
 ab=rev("cis","regional_gene_context_complete.tsv");ab=ab[ab.gene.isin(["TXNL1","WDR7"]) & ab.dataset_id.eq("QTD000021") & ab.p12.eq(1e-5)].copy()
 su=rev("cis","susie_signal_pairs.tsv");su=su[su.gene.isin(["TXNL1","WDR7"]) & su.dataset_id.eq("QTD000021")&su.idx1.eq(1)&su.idx2.eq(1)&su.p12.eq(5e-6)].copy()
 ld=pk(4,"G_LD") if PACKAGED else src(X/"Figure4G_display.tsv");al=pk(4,"H_T_aligned_effects") if PACKAGED else src(X/"Figure4H_display.tsv")
 assert len(fo)==19 and fo.in_cred_set_pop1.sum()==4 and len(su)==4 and len(ab)==2 and len(joint)==11 and len(fu)==40437
 for n,t in [("A_FUSION",fu),("B_tissue_Z",heat.reset_index()),("C_joint",joint.drop(columns="FILE").assign(tissue=[next(k for k in TC if k in s) for s in joint.FILE])),("D_matched_locus_GRCh38",locus),("E_ABF",ab),("E_SuSiE",su),("F_FOCUS_all",fo),("G_LD",ld),("H_T_aligned_effects",al)]:save_data(4,n,t)
 f=fig(219)
 for x,y,le,ti in [(.023,.978,"A","Five-tissue FUSION landscape"),(.63,.978,"B","Candidate × tissue Z"),(.023,.764,"C","Conditionally retained models"),(.517,.764,"D","Monocyte cis-region associations"),(.023,.433,"E","Monocyte colocalization"),(.515,.433,"F","Regional FOCUS model PIPs"),(.023,.229,"G","LD with rs582183"),(.023,.108,"H","Aligned T-allele effects")]:head(f,x,y,le,ti)
 a=ax(f,[.075,.827,.503,.097])
 for k,(col,short) in TC.items():
  t=fu[fu.tissue==k];a.scatter(t.x/1e9,t.neglog10p,s=.75,c=col,lw=0,rasterized=True,label=short)
 a.legend(loc="lower left",bbox_to_anchor=(-.025,1.0),ncol=5,columnspacing=.5,handletextpad=.1,markerscale=2.6);a.axhline(neg(.05/len(fu)),color=TX,ls="--",lw=.6);chrticks(a,fu.x/1e9,fu.CHR.astype(int));a.set_ylabel("−log₁₀(P)")
 a=ax(f,[.747,.826,.219,.111]);genes=list(GC)[:5];z=heat.loc[genes,list(TC)].to_numpy();cm=plt.get_cmap("RdBu_r").copy();cm.set_bad("#EAEFF0");a.imshow(np.ma.masked_invalid(z),aspect="auto",cmap=cm,vmin=-6,vmax=6)
 for i,j in np.ndindex(z.shape):a.text(j,i,"×" if not np.isfinite(z[i,j]) else f"{z[i,j]:.1f}",ha="center",va="center",size=6,c="white" if abs(z[i,j])>3.5 else INK)
 a.set_yticks(range(5),genes);a.set_xticks(range(5),[v[1] for v in TC.values()],rotation=34,ha="right");a.tick_params(length=0)
 a=ax(f,[.180,.511,.262,.21]);joint=joint.sort_values("JOINT.Z");hlineplot(a,range(len(joint)),joint["JOINT.Z"],[GC.get(k,SCI) for k in joint.gene_name]);a.axvline(0,lw=.5,c=GRAY);a.set_yticks(range(len(joint)),[k+" · "+next(v[1] for t,v in TC.items() if t in s) for k,s in zip(joint.gene_name,joint.FILE)],size=6.2);a.set_xlabel("Joint Z")
 rng=(locus.position.min()/1e6,locus.position.max()/1e6)
 for i,(t,v,c,s) in enumerate([(locus.drop_duplicates("rsid"),"g_p",SCI,"Sciatica GWAS"),(locus[locus.gene=="TXNL1"],"q_p",TX,"TXNL1 eQTL"),(locus[locus.gene=="WDR7"],"q_p",VIOLET,"WDR7 eQTL")]):
  a=ax(f,[.588,.665-i*.091,.372,.066]);a.scatter(t.position/1e6,neg(t[v]),s=1.3,lw=0,c=c,alpha=.7,rasterized=True);a.axvline(locus[locus.rsid=="rs582183"].position.iloc[0]/1e6,c=GRAY,ls=":",lw=.6)
  a.text(.015,.83,s,transform=a.transAxes,fontsize=6.6,color=c);a.set_xlim(*rng);a.set_ylim(0,max(neg(t[v]))*1.12)
  if i!=2:a.tick_params(labelbottom=False)
  else:a.set_xlabel("Chromosome 18, GRCh38 (Mb)",labelpad=1.2)
  if i==1:a.set_ylabel("−log₁₀(P)")
 a=ax(f,[.1,.298,.328,.091]);z=ab.set_index("gene").loc[["TXNL1","WDR7"]]
 for i,g in enumerate(z.index):
  vs=[z.loc[g,"PP4"]]+[su[(su.gene==g)&(su.LD_population==pop)]["PP.H4.abf"].iloc[0] for pop in ["EUR","FIN"]]
  a.plot(np.arange(3)+(-.045 if i==0 else .045),vs,color=GC[g],marker="o" if i==0 else "s",lw=.9,ms=3.7,label=g)
 a.set(xlim=(-.3,2.3),ylim=(.79,1.0),ylabel="PP4");a.set_xticks(range(3),["ABF","SuSiE EUR","SuSiE FIN"],size=6.3);a.axhline(.8,color=GRAY,ls=":",lw=.5);a.legend(ncol=2,loc="lower left",bbox_to_anchor=(-.02,-.04),fontsize=6)
 a=ax(f,[.722,.066,.239,.328]);fo["label"]=[("Null model" if g=="NULL" else g+" · "+TC[t][1]) for g,t in zip(fo.mol_name,fo.tissue)]
 for j,s in fo.iterrows():
  c=GC.get(s.mol_name,SCI) if s.in_cred_set_pop1 else GRAY;a.hlines(j,.0001,s.pips_pop1,color=LIGHT,lw=1.1);a.scatter(s.pips_pop1,j,marker="D" if s.in_cred_set_pop1 else "o",s=15,facecolor=c if s.in_cred_set_pop1 else "white",edgecolor=c,lw=.7)
 a.set_yticks(range(len(fo)),fo.label,fontsize=6);a.set_xscale("log");a.set_xlim(.0001,1.3);a.set_xlabel("Model PIP (log scale)");a.text(-.04,1.03,"◆  native 90% set     ○  other",transform=a.transAxes,color=GRAY,size=6.1)
 a=ax(f,[.122,.169,.324,.039]);z=ld[ld.marker!="rs579636"]
 for j,(ref,t) in enumerate(z.groupby("reference")):a.scatter(t.r2,np.arange(len(t))+j*.18,s=11,c=BLUE if j==0 else GOLD,marker="o" if j==0 else "^")
 a.set_yticks(range(4),z[z.reference=="MAGMA_EUR"].marker,fontsize=5.9);a.set(xlabel="r² to prior pain markers",xlim=(-.0003,.0062));a.xaxis.label.set_size(6.4);a.tick_params(pad=.6)
 for j,row in al.iterrows():
  a=ax(f,[.127+j*.185,.043,.133,.031]);a.errorbar(row.beta_T,0,xerr=1.96*row.SE,fmt="o",c=SCI if j==0 else TX,capsize=2,ms=3);a.set_yticks([]);a.axvline(0,c=GRAY,lw=.5);a.set_xlabel("GWAS log OR" if j==0 else "eQTL beta",size=6.1,labelpad=1);a.set_ylim(-1,1)
 export(f,4)
def F5():
 ns=["B_E_maps","F_donor","H_LODO","I_concordance","J_controls","K_TXNL1"];maps,ds,loo,cor,ctrl,sp=[old(5,n) for n in ns]
 for n,t in zip(ns,[maps,ds,loo,cor,ctrl,sp]):save_data(5,n,t)
 pv=ds.p_acat_sections.to_numpy();acat=lambda p:.5-np.arctan(np.mean(np.tan((.5-np.asarray(p))*np.pi)))/np.pi
 meta=pd.DataFrame({"method":["ACAT","Fisher"],"p":[acat(pv),stats.combine_pvalues(pv)[1]],"trait":"SCIATICA"});assert abs(meta.p.iloc[0]-.0060137)<1e-6 and np.isclose(meta.p.iloc[1],3.4193e-6,rtol=1e-4)
 save_data(5,"F_checked_aggregation",meta); assert np.allclose([acat(ds.loc[ds.donor.ne(k),"p_acat_sections"]) for k in loo.left_out_donor],loo.p_acat,rtol=1e-8)
 f=fig(173);norm=TwoSlopeNorm(vcenter=0,vmin=-3,vmax=3);cm=mpl.colors.LinearSegmentedColormap.from_list("space",["#40528F","#97C3CF","#F7F7F4","#E8BA87","#A34235"])
 for i,d in enumerate(ds.donor):
  x=.028+.243*i;t=maps[maps.donor==d];head(f,x,.960,chr(65+i),d.replace("Donor","Donor "));f.text(x+.036,.929,t["sample"].iloc[0],size=6.2,c=GRAY)
  a=ax(f,[x,.66,.215,.241]);a.scatter(t.spatial_x,t.spatial_y,c=t.z,cmap=cm,norm=norm,lw=0,s=1.27,rasterized=True);a.set_aspect("equal");a.invert_yaxis();bbox(a)
 cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=f.add_axes([.355,.637,.29,.012]),orientation="horizontal",extend="both");cb.set_label("gsMap Z  ·  common scale",size=6.9,labelpad=1)
 for x,y,le,ti in [(.025,.545,"E","Within donors"),(.28,.545,"F","Across donors"),(.522,.545,"G","Donor omission"),(.765,.545,"H","Sciatica–LDH"),(.025,.279,"I","Sensitivity and calibration"),(.526,.279,"J","TXNL1 spatial coherence")]:head(f,x,y,le,ti)
 for j,(z,vals,labx) in enumerate([(ds,ds.p_acat_sections,[k.replace("Donor","D") for k in ds.donor]),(meta,meta.p,meta.method),(loo,loo.p_acat,[k.replace("Donor","D") for k in loo.left_out_donor]),(cor,cor.spearman_z,[k.replace("Donor","D") for k in cor.donor])]):
  a=ax(f,[.075+j*.245,.370,.135,.131]);yv=neg(vals) if j<3 else vals;a.scatter(range(len(z)),yv,c=SCI if j<3 else GOLD,s=22,marker="D" if j==1 else "o");a.set_xticks(range(len(z)),labx,rotation=32,ha="right",fontsize=6.1);a.margins(x=.24)
  if j<3:a.set_ylim(0,max(2.5,max(yv)*1.13));a.axhline(neg(.05),color=GRAY,ls=":",lw=.7);a.set_ylabel("−log₁₀(P)",size=6.6)
  else:a.axhline(np.median(vals),ls=":",lw=.7,c=GOLD);a.set_ylabel("Median ρ",size=6.6)
 a=ax(f,[.065,.059,.39,.171]);bbox(a);fields=[("MHC exclusion",f"max |ΔZ| = {ctrl[ctrl.source.eq('MHC') & ctrl.trait.eq('SCIATICA')].max_abs_z_delta.iloc[0]:g}"),("Height calibration",f"−log₁₀(P) = {neg(ctrl[ctrl.source.eq('height')].global_p_cauchy.iloc[0]):.2f}"),("Common SNP run","Not available separately")]
 for j,(h,b) in enumerate(fields):
  y=.87-j*.32;a.text(.01,y,h,weight="bold",size=7.15,va="center",transform=a.transAxes);a.text(.52,y,b,size=6.65,va="center",transform=a.transAxes);a.plot([.01,.97],[y-.13,y-.13],color=LIGHT,lw=.6,transform=a.transAxes)
 a=ax(f,[.625,.087,.326,.137])
 for j,(d,t) in enumerate(sp.groupby("donor")):a.scatter(t.fraction_expressing,t.spearman_rho,s=15,marker=["o","s","^","D"][j],c=[SCI,GOLD,BLUE,VIOLET][j],label=d.replace("Donor","D"))
 a.axhline(0,c=GRAY,lw=.6,ls=":");a.set(xlabel="TXNL1 fraction detected",ylabel="Section-level ρ");a.legend(ncol=4,fontsize=6,loc="upper center",bbox_to_anchor=(.5,1.32),columnspacing=.4,handletextpad=.1)
 export(f,5)
def F6():
 spinal=old(6,"A_UMAP");assoc=old(6,"D_celltype_association");qc=rev("atlas","results/cell_qc.tsv");qc=qc[qc.kept].copy()
 u=src(T/"DRG_UMAP.tsv");eg=rev("atlas","results/subtype_eligibility.tsv");g=rev("atlas","results/scdrs_group_results.tsv");back=rev("atlas","results/backup_scdrs/scdrs_group_results.tsv");e=eg[eg.primary].copy();br=back[back.eligible_primary].sort_values("assoc_mcp_BH",ascending=False)
 types=list(eg.type);ids={s:str(i+1) for i,s in enumerate(types)}; order=list(e.type)
 qc["normalized_TXNL1"]=np.log1p(qc.TXNL1_reads*1e4/qc.reads);qc["detected"]=qc.TXNL1_reads>0
 exp=qc.groupby("type").agg(n=("cell","size"),detected=("detected","sum"),fraction=("detected","mean"),mean_ln1p_TP10k=("normalized_TXNL1","mean")).reset_index()
 tests=g[g.eligible_primary].copy();mat=tests.pivot(index="type",columns="branch",values="assoc_mcp_BH").loc[order,["primary","minus_TXNL1","minus_chr18","omit_N2","omit_N3","omit_N4"]]
 assert len(u)==1066 and len(types)==16 and sum(qc.detected)==1052 and mat.shape==(9,6) and len(br)==8
 for n,t in [("A_spinal_display",spinal),("B_spatial_association",assoc),("C_DRG_UMAP",u),("D_coverage",eg),("D_TXNL1",exp),("E_association",g),("F_branches",mat.reset_index()),("G_external",back)]:save_data(6,n,t)
 f=fig(213)
 for x,y,le,ti in [(.024,.972,"A","Spinal-cord nuclear atlas"),(.514,.972,"B","Spinal neighborhood association"),(.024,.714,"C","Deep DRG soma atlas"),(.516,.714,"D","Donor coverage and TXNL1"),(.024,.365,"E","DRG subtype association"),(.530,.365,"F","Robustness across branches"),(.024,.138,"G","Independent adult reference")]:head(f,x,y,le,ti)
 palette={"Excitatory neuron":"#4C78A8","Inhibitory neuron":"#72B7B2","Astrocyte":"#C99B35","Microglia":"#BD6A5F","Oligodendrocyte":"#98799C","OPC":"#D7A9A8","Vascular":"#8A9D76","Schwann":"#858BB3","Meningeal/fibroblast-like":"#C1ACA1","Ambiguous broad identity":"#C2C5C7","Immune_non-microglia":"#A59A85","Motor/cholinergic neuron":"#7F8D98"}
 a=ax(f,[.037,.775,.247,.151])
 for k,t in spinal.groupby("cell_type"):a.scatter(t.UMAP1,t.UMAP2,s=.30,c=palette[k],lw=0,rasterized=True)
 bbox(a);a.set_aspect("equal")
 keys=list(palette);short=["Excitatory neuron","Inhibitory neuron","Astrocyte","Microglia","Oligodendrocyte","OPC","Vascular","Schwann","Meningeal / fibroblast","Ambiguous","Other immune","Motor / cholinergic"]
 for j,k in enumerate(keys):f.text(.286,.936-j*.0143,"●",color=palette[k],size=6.25);f.text(.306,.936-j*.0143,short[j],size=6.12)
 a=ax(f,[.705,.774,.247,.163]);ss=assoc.groupby("cell_type").spearman_rho.agg(["median",lambda x:x.quantile(.25),lambda x:x.quantile(.75)]).sort_values("median")
 for j,(k,s) in enumerate(ss.iterrows()):a.plot(s.iloc[[1,2]],[j,j],color=GRAY,lw=.8);a.scatter(s.iloc[0],j,c=palette.get(k,GRAY),s=16)
 a.set_yticks(range(len(ss)),[k.replace("Meningeal fibroblast-like","Meningeal").replace("Immune non-microglia","Other immune").replace(" neuron","") for k in ss.index],size=6);a.axvline(0,ls=":",c=GRAY,lw=.6);a.set_xlabel("Section Spearman ρ (median, IQR)")
 a=ax(f,[.035,.449,.295,.219]);cp=list(plt.cm.tab20.colors)
 for j,(k,t) in enumerate(u.groupby("type",sort=True)):
  a.scatter(t.UMAP1,t.UMAP2,s=4.1,c=[cp[(j*7)%20]],lw=0,rasterized=True)
  cx,cy=t[["UMAP1","UMAP2"]].median();off={"hATF3":(-7,7),"hTRPM8":(5,-4),"hNP2":(-6,6),"hNP1":(5,-4),"hPEP.0":(-5,3),"hPEP.KIT":(1,5),"hPEP.NTRK3":(-4,-4),"hPEP.PIEZOh":(4,4),"hAd.LTMR":(-3,-4),"hPropr":(0,3)}.get(k,(0,0))
  a.annotate(ids[k],(cx,cy),xytext=off,textcoords="offset points",ha="center",va="center",color=INK,size=6.0,weight="bold",bbox=dict(fc="white",ec="none",alpha=.82,pad=.25),arrowprops=dict(arrowstyle="-",color=GRAY,lw=.42) if off!=(0,0) else None)
 a.set_aspect("equal");bbox(a)
 for j,k in enumerate(types):
  f.text(.333,.674-j*.0171,ids[k],size=6.0,ha="right",color=GRAY)
  f.text(.342,.674-j*.0171,k.replace("hPEP.","").replace("hAb.","hAβ.").replace("hAd.","hAδ."),color=INK,size=6.25)
 a=ax(f,[.561,.42,.168,.259]);ct=eg.set_index("type").loc[types,["N2","N3","N4"]];a.imshow(ct,cmap="Blues",aspect="auto",vmin=0,vmax=70);a.set_yticks(range(16),[ids[i] for i in types],size=6.15);a.set_xticks(range(3),ct.columns);a.tick_params(length=0);a.set_ylabel("Atlas subtype number")
 for i,j in np.ndindex(ct.shape):a.text(j,i,str(ct.iloc[i,j]),ha="center",va="center",size=5.9,c="white" if ct.iloc[i,j]>42 else INK)
 a=ax(f,[.79,.42,.146,.259]);ex=exp.set_index("type").loc[types]
 a.scatter(ex.mean_ln1p_TP10k,range(16),s=ex.fraction*27,c=SCI,lw=.4,edgecolor=INK);a.set_yticks([]);a.set_ylim(15.5,-.5);a.set_xlabel("Mean log expression",size=6.3);a.text(.5,1.025,"Area: fraction detected",ha="center",transform=a.transAxes,size=6.2)
 a=ax(f,[.193,.195,.245,.13]);y=np.arange(len(order));hlineplot(a,y,neg(mat.primary),[TX if v<.05 else GRAY for v in mat.primary]);a.set_yticks(y,order,size=6.1);a.invert_yaxis();a.axvline(neg(.05),c=GRAY,ls="--",lw=.7);a.set_xlabel("scDRS association −log₁₀(q)")
 a=ax(f,[.622,.197,.33,.130]);v=neg(mat);v=v.reshape(mat.shape);a.imshow(v,cmap="BuGn",vmin=0,vmax=2.5,aspect="auto");a.set_yticks(y,[ids[k] for k in order],size=6.1);a.set_xticks(range(6),["Primary","−TXNL1","−chr18","−N2","−N3","−N4"],rotation=28,ha="right",size=6.1);a.tick_params(length=0);a.set_ylabel("Subtype no.")
 for i,j in np.ndindex(v.shape):
  if mat.iloc[i,j]<.05:a.text(j,i,"●",ha="center",va="center",size=6.0,color="white" if v[i,j]>1.7 else INK)
 bs=br.sort_values("assoc_mcp_BH");bs["short"]=bs.type.replace({"Pericyte/Smooth muscle":"Pericyte / smooth muscle","Myelinating Schwann cell":"Myelinating Schwann"})
 for j in range(2):
  a=ax(f,[.215+j*.485,.049,.245,.054]);sub=bs.iloc[j*4:j*4+4];a.scatter(neg(sub.assoc_mcp_BH),np.arange(4),s=14,c=[TX if i=="DRG Neuron" else GRAY for i in sub.type]);a.set_yticks(range(4),sub.short,size=6.2);a.axvline(neg(.05),c=GRAY,ls=":",lw=.6);a.set_xlim(-.08,2.35);a.set_ylim(3.5,-.5);a.set_xlabel("Association −log₁₀(q)",size=6.3)
 export(f,6)
def F7():
 pools=src(T/"pool_values.tsv");con=rev("core","Txnl1_all_contrasts.tsv");gsea=rev("core","GSEA_all_sets.tsv.gz");lo=rev("core","CEL_RMA_LOO.tsv");loo=rev("core","limma_leave_one_pool.tsv")
 key=["GO:0034599","GO:0006119","GO:0070997"];cs=["GSE145222_CEL","GSE246156_L5_DRGs_day7"];d=gsea[gsea.pathway.isin(key)&gsea.contrast.isin(cs)&gsea.family.eq("GO_BP")]
 rank=src(T/"GSEA_rank_hits.tsv");enrich=[]
 for k in key[:2]:
  hit=rank[k].to_numpy(dtype=bool);weights=np.abs(rank.stat.to_numpy());running=np.cumsum(np.where(hit,weights/weights[hit].sum(),-1/(~hit).sum()));reference=d[(d.contrast==cs[0])&(d.pathway==k)].iloc[0];es=running[np.argmax(abs(running))];assert sum(hit)==reference["size"] and abs(es-reference.ES)<1e-6 and len(rank)==reference.ranked_n;enrich.append(running);rank[k+"_ES"]=running
 for n,t in [("A_C_contrasts",con),("B_pools",pools),("D_CEL_LOO",lo),("D_author_LOO",loo),("E_GO",d),("F_all_ranks_ES",rank)]:save_data(7,n,t)
 f=fig(190)
 for x,y,le,ti in [(.025,.972,"A","Public rat DRG injury studies"),(.026,.788,"B","Txnl1 in individual CCD and sham pools"),(.528,.788,"C","Model-specific effects"),(.024,.514,"D","Leave one pool out"),(.522,.514,"E","Pathway responses in compression"),(.024,.277,"F","Running enrichment in CCD (CEL RMA)")]:head(f,x,y,le,ti)
 cells=[("GSE145222","Chronic DRG compression","Day 7  ·  4 CCD / 5 sham pools","2 rats per pool; one array per pool"),("GSE246156","L5 DRG compression","L5 DRG, day 7  ·  3 + 3 libraries","Other levels and times in supplement"),("GSE212311","Chronic constriction injury","DRG  ·  3 CCI / 3 sham animals","Separate injury; not a pooled estimate")]
 for j,(h1,h2,h3,h4) in enumerate(cells):
  x=.043+j*.315;f.add_artist(Rectangle((x,.836),.297,.095,transform=f.transFigure,fc="#F0F4F4",ec="none"));f.text(x+.010,.910,h1,weight="bold",color=SCI,size=7.5);f.text(x+.01,.884,h2,weight="semibold",size=7);f.text(x+.01,.861,h3,size=6.35);f.text(x+.01,.841,h4,size=6.0,color=GRAY)
 for j,(c,st) in enumerate([("raw_CEL_RMA","Raw CEL RMA"),("author_SST_RMA","Author SST-RMA")]):
  a=ax(f,[.09+j*.225,.598,.15,.137]);a.set_title(st,fontsize=6.9,pad=4)
  for k,grp in enumerate(["Sham","CCD"]):
   vv=pools.loc[pools.group==grp,c];xx=k+np.linspace(-.09,.09,len(vv));a.scatter(xx,vv,color=GRAY if k==0 else TX,s=17,zorder=3);a.plot([k-.22,k+.22],[vv.mean()]*2,color=INK,lw=.9)
  a.set_xticks([0,1],["Sham","CCD"]);a.set_xlim(-.45,1.45);a.ticklabel_format(useOffset=False,axis="y");a.set_ylabel("log₂ expression" if j==0 else "",size=6.5)
 a=ax(f,[.712,.598,.145,.145]);sel=con[(con.contrast.isin([cs[0],"GSE145222","GSE212311",cs[1]]))&(~con.method.str.contains("DESeq"))].set_index("contrast").loc[[cs[0],"GSE145222",cs[1],"GSE212311"]].reset_index()
 for j,r in sel.iterrows():
  a.scatter(r.effect,j,s=19,c=TX if j==0 else (GOLD if j==1 else GRAY));
  if np.isfinite(r.lo):a.plot([r.lo,r.hi],[j,j],color=INK,lw=.85)
  a.text(1.09,j,f"{r.q:.3f}",transform=a.get_yaxis_transform(),va="center",size=6.2)
 a.text(1.09,1.03,"BH q",transform=a.transAxes,size=6.2);a.set_yticks(range(4),["CCD: raw CEL","CCD: author","L5: day 7","CCI"],size=6.3);a.set_ylim(3.5,-.5);a.axvline(0,c=GRAY,ls=":",lw=.7);a.set_xlabel("Injury − sham (log₂)")
 a=ax(f,[.083,.363,.356,.104]);j=np.arange(9)
 for off,t,col,la in [(-.09,lo,SCI,"Raw CEL"),(.09,loo,GOLD,"Author")]:
  a.scatter(j+off,t.effect,facecolor=[col if q<.05 else "white" for q in t.q],edgecolor=col,s=14,linewidth=.75,label=la);a.plot(j+off,t.effect,color=col,lw=.45)
 a.axhline(0,c=GRAY,ls=":",lw=.6);a.set_xticks(j,[str(i) for i in range(1,10)]);a.set(xlabel="Omitted pool (GSM order)",ylabel="Difference (log₂)");a.legend(ncol=2,loc="upper right",bbox_to_anchor=(1,1.02),fontsize=6.1,handletextpad=.1,columnspacing=.6)
 a=ax(f,[.717,.364,.222,.096]);nm=["Oxidative stress","Oxidative phosphorylation","Neuron death"];a.set_yticks(range(3),nm,size=6.1);a.invert_yaxis();a.axvline(0,c=GRAY,ls=":",lw=.7)
 for j,(co,cl,marker) in enumerate(zip(cs,[SCI,GOLD],["o","^"])):
  sub=d[d.contrast==co].set_index("pathway").loc[key];a.scatter(sub.NES,np.arange(3)+(j-.5)*.2,c=cl,marker=marker,s=20,label=["CCD CEL","L5 day 7"][j])
 a.set_xlim(-2.5,2.5);a.set_xlabel("Normalized enrichment score");a.legend(ncol=2,fontsize=5.9,loc="lower center",bbox_to_anchor=(.47,1.03),handletextpad=.1,columnspacing=.4)
 f.text(.56,.305,"BH q (CCD / L5)",size=6.1,color=GRAY)
 q=d.pivot(index="pathway",columns="contrast",values="padj")
 f.text(.70,.305,"   ·   ".join(f"{q.loc[k,cs[0]]:.1g}/{q.loc[k,cs[1]]:.1g}" for k in key),size=6.1)
 for j,k in enumerate(key[:2]):
  x=.085+j*.489; a=ax(f,[x,.129,.372,.088]);t=d[(d.pathway==k)&(d.contrast==cs[0])].iloc[0];c=SCI if j==0 else TX
  a.plot(rank["rank"],enrich[j],c=c,lw=1);a.axhline(0,c=GRAY,lw=.5);a.set_title(f"{nm[j]}  ·  NES {t.NES:.2f}, q={t.padj:.2g}",size=6.7,pad=3);a.set_xlim(1,len(rank));a.set_xticks([]);a.set_ylabel("Running ES",size=6.5)
  b=ax(f,[x,.107,.372,.015]);hits=rank.loc[rank[k].eq(1),"rank"];b.vlines(hits,0,1,lw=.28,color=c);b.set_xlim(1,len(rank));bbox(b)
  b=ax(f,[x,.065,.372,.034]);b.fill_between(rank["rank"].to_numpy(),rank.stat.to_numpy(),0,color="#9BA8AE",lw=0);b.set_xlim(1,len(rank));b.set_xticks([1,8000,len(rank)],["1","8,000",f"{len(rank):,}"]);b.set_yticks([]);b.set_xlabel("Genes ranked by moderated t",size=6.35)
 export(f,7)
if __name__=="__main__":
 for i in map(int,sys.argv[1:] or list(range(1,8))):print("Drawing",i,flush=True);globals()[f"F{i}"]()
