"""Regenerate Figure 4 from frozen study tables, without rerunning association models.

See --help. The per-SNP authorized cis table is required locally and is not redistributed.
"""
from argparse import ArgumentParser
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.text import Text
import numpy as np
import pandas as pd
from PIL import Image


TISSUE = {"Nerve_Tibial": ("Tibial nerve", "Nerve", "#0072B2"),
          "Brain_Spinal_cord_cervical_c-1": ("Spinal cord", "Cord", "#CC79A7"),
          "Whole_Blood": ("Whole blood", "Blood", "#D55E00"),
          "Muscle_Skeletal": ("Skeletal muscle", "Muscle", "#009E73"),
          "Cells_Cultured_fibroblasts": ("Fibroblast", "Fib.", "#E69F00")}
GENE = {"TXNL1":"#B65346","MAPK3":"#3E78A8","FGFR3":"#D3A332","PDPR":"#766B88","GFPT1":"#8B7E91"}
SCI, TX, DARK, GREY, LIGHT = "#1F6F78", GENE["TXNL1"], "#263740", "#596970", "#DFE7EA"
PAIRS = ["rs579636","rs599550","rs784256","rs596668","rs4608411"]
REFS = ["MAGMA_EUR","MAGMA_FIN_nested"]
def read(f): return pd.read_csv(f, sep="\t")
def sha(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def neat(x):
    x.spines[["top","right"]].set_visible(False)
    x.tick_params(length=2.2, width=.5, pad=2.0)
    x.set_axisbelow(True)
def pointleg(label, color, marker="o", open_=False):
    return Line2D([],[], ls="none", marker=marker, ms=3.5, mec=color, mfc="white" if open_ else color, label=label, mew=.85)

def main():
    pa=ArgumentParser(description=__doc__)
    pa.add_argument("--project",type=Path,required=True)
    pa.add_argument("--panel-dir",type=Path,help="Override directory of approved staged Figure 4 A..G TSVs")
    pa.add_argument("--locus-dir",type=Path,help="Override A1/A2 extension results/locus")
    pa.add_argument("--harmonized",type=Path,help="Override authorized harmonized TXNL1__QTD000021.tsv.gz")
    pa.add_argument("--out",type=Path,required=True,help="New dedicated output directory")
    args=pa.parse_args()
    panel=args.panel_dir or args.project/"results/phase7C_layout_polish/revision3_targeted_fix/09_source_data/Figure4"
    locus=args.locus_dir or args.project/"results/JTM_TXNL1_DRG_extension_20261128/results/locus"
    harm=args.harmonized or args.project/"work/phase3_final/coloc/harmonized/TXNL1__QTD000021.tsv.gz"
    args.out.mkdir(exist_ok=True,parents=True)
    out=args.out
    names=["A_FUSION","B_candidate_heatmap","C_top_multisnp","D_joint","E_TXNL1_locus","F_coloc","G_context_coverage"]
    A,B,C,D,Eold,F,Gcov=[read(panel/(n+".tsv")) for n in names]
    E=read(harm).sort_values("rsid").reset_index(drop=True)
    Eold=Eold.sort_values("rsid").reset_index(drop=True)
    assert E.rsid.is_unique and E.rsid.equals(Eold.rsid) and len(E)==4408
    for c in ["p","pvalue","position_gwas","position_qtl","beta_gwas","se_gwas","beta_qtl","se_qtl"]:
        np.testing.assert_allclose(E[c], Eold[c], rtol=1e-10, atol=1e-16)
    assert (E.position_qtl==E.position_gwas).all() and (E.p>0).all() and (E.pvalue>0).all()
    assert len(A)==40437 and set(A.CHR)==set(range(1,23)) and set(A.tissue)==set(TISSUE)
    np.testing.assert_allclose(A.neglog10p,-np.log10(A.pvalue),rtol=1e-12,atol=2.e-15)
    assert (A.fdr<.05).sum()==398 and len(C)==12 and len(D)==11
    assert set(C.index)==set(range(12)) and not C.one_snp_model.any()
    np.testing.assert_allclose(np.sort(C.pvalue),np.sort(A.loc[~A.one_snp_model,"pvalue"].nsmallest(12)))
    assert D.joint_status.eq("INCLUDED").all() and np.isclose(D.loc[D.gene_name=="TXNL1","JOINT.Z"].iloc[0],5.2)
    B=B.set_index("gene_name").loc[list(GENE),list(TISSUE)]
    expected=A[A.gene_name.isin(GENE)].pivot_table(index="gene_name",columns="tissue",values="zscore",aggfunc="first")
    np.testing.assert_allclose(B,expected.reindex_like(B),equal_nan=True)
    F=F.set_index("gene").loc[list(GENE)]
    assert np.isnan(F.loc["GFPT1","SuSiE_max_PP4"])
    files=["TXNL1_pairwise_LD","TXNL1_aligned_effects","TXNL1_signal_pair_summary","TXNL1_variant_crosswalk"]
    LD,Effects,Signals,Cross=[read(locus/(n+".tsv")) for n in files]
    lead="rs579636"; sig="rs582183"
    assert E.loc[E.p.idxmin(),"rsid"]==lead and Signals.loc[Signals.dataset_id.eq("QTD000021"),"hit1"].iloc[0]==sig
    h=Effects.loc[(Effects.dataset_id=="QTD000021") & (Effects.rsid==sig)].squeeze()
    assert (h.aligned_effect,h.aligned_other,h.direction_QC)==("T","C","PASS")
    for a,b in [("gwas_beta","beta_gwas"),("gwas_SE","se_gwas"),("gwas_P","p"),
                ("qtl_aligned_beta","beta_qtl"),("qtl_SE","se_qtl"),("qtl_P","pvalue")]:
        np.testing.assert_allclose(h[a],E.set_index("rsid").loc[sig,b],rtol=1e-10)
    ld=LD.loc[LD.rsid1.eq(sig)|LD.rsid2.eq(sig)].copy()
    ld["marker"]=np.where(ld.rsid1==sig,ld.rsid2,ld.rsid1)
    ld=ld.loc[ld.marker.isin(PAIRS)&ld.reference.isin(REFS)].set_index(["marker","reference"]).reindex(pd.MultiIndex.from_product([PAIRS,REFS],names=["marker","reference"]))
    assert len(ld)==10 and ld.r2.between(0,1).all()
    assert ld.loc[lead].r2.eq(1).all() and ld.loc[PAIRS[1:]].r2.max()<.006
    counts=ld.n_reference_samples.groupby("reference").first().astype(int)
    assert tuple(counts[k] for k in REFS)==(503,99)
    bon=-np.log10(.05/len(A))
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["DejaVu Sans","Arial"],
      "font.size":7,"axes.labelsize":7,"xtick.labelsize":6.3,"ytick.labelsize":6.4,
      "pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"sciatica-figure4-frozen",
      "font.weight":"normal","axes.edgecolor":GREY,"axes.linewidth":.58,"text.color":DARK,
      "axes.labelcolor":DARK,"xtick.color":DARK,"ytick.color":DARK,
      "legend.frameon":False,"legend.handlelength":1,"legend.handletextpad":.28})
    fig=plt.figure(figsize=(180/25.4,198/25.4),dpi=150,facecolor="white")
    def ax(x,y,w,h):
        a=fig.add_axes([x,y,w,h]); neat(a); return a
    def header(letter,title,x,y):
        fig.text(x,y,letter,ha="left",va="center",weight="bold",size=10.5,c="#19364D")
        fig.text(x+.035,y,title,ha="left",va="center",weight="bold",size=8)
    # A & B. Keep the inherited cumulative FUSION positions and the full five-tissue panel.
    header("A","Five-tissue FUSION landscape",.025,.978)
    header("B","Candidate × tissue Z",.670,.978)
    a=ax(.075,.802,.534,.118)
    for t,(_,__,col) in TISSUE.items():
        sub=A[A.tissue==t]
        a.scatter(sub.x/1e9,sub.neglog10p,s=.65,lw=0,alpha=.68,c=col,rasterized=True)
    a.axhline(bon,color=TX,ls="--",lw=.7,zorder=2)
    a.set_ylabel("−log₁₀(P)"); a.set_ylim(0,max(9.1,A.neglog10p.max()+.2))
    a.legend(handles=[pointleg(TISSUE[t][0],TISSUE[t][2]) for t in TISSUE],loc="lower left",
             bbox_to_anchor=(-.012,1.01),ncol=3,fontsize=6.0,columnspacing=.62,handlelength=.8,borderaxespad=0)
    mids=A.groupby("CHR").x.median()/1e9
    a.set_xlim(-.015,A.x.max()/1e9+.015); a.set_xticks(mids,[""]*len(mids))
    for chrom,x in mids.items():
        y=-.055 if chrom<14 or chrom%2 else -.152
        a.text(x,y,str(chrom),transform=a.get_xaxis_transform(),ha="center",va="top",fontsize=6.0)
    fig.text(.34,.764,"Chromosome",ha="center",size=7)
    b=ax(.754,.800,.215,.135); b.tick_params(length=0,pad=2)
    norm=TwoSlopeNorm(vcenter=0,vmin=np.nanmin(B),vmax=np.nanmax(B)); cm=plt.get_cmap("RdBu_r").copy(); cm.set_bad("#F0F3F3")
    b.imshow(np.ma.masked_invalid(B.to_numpy()),cmap=cm,norm=norm,aspect="auto")
    b.set_xticks(range(5),[TISSUE[t][1] for t in TISSUE],rotation=37,ha="right",rotation_mode="anchor")
    b.set_yticks(range(5),list(B.index))
    for i,gene in enumerate(B.index):
        for j,t in enumerate(B.columns):
            v=B.iloc[i,j]; b.text(j,i,f"{v:.1f}" if np.isfinite(v) else "×",fontsize=6.4,
              c=("white" if abs(v)>3.1 else DARK) if pd.notna(v) else GREY,ha="center",va="center")
    for sp in b.spines.values(): sp.set_visible(False)
    # C & D. Compact tissue suffixes distinguish repeated genes; archived joint precision is unchanged.
    header("C","Top multi-SNP models",.025,.718); header("D","Joint-retained models",.555,.718)
    def signed(a,tab,vals,labels,cols):
        yy=np.arange(len(tab)); a.hlines(yy,0,vals,color=LIGHT,lw=2.2)
        a.axvline(0,color=GREY,lw=.5); a.scatter(vals,yy,color=cols,s=13,zorder=3,lw=.2,edgecolor="white")
        a.set_yticks(yy,labels,fontsize=6.1); a.tick_params(axis="y",length=0,pad=3)
        a.set_xlim(-6.5,6.5); a.set_ylim(-.6,len(tab)-.4); a.set_xticks([-6,-3,0,3,6]); a.spines["left"].set_visible(False)
    c=ax(.188,.528,.290,.160); C=C.sort_values("zscore",kind="stable").reset_index(drop=True)
    signed(c,C,C.zscore,[f"{g} · {TISSUE[t][1]}" for g,t in zip(C.gene_name,C.tissue)],
           [GENE.get(g,TISSUE[t][2]) for g,t in zip(C.gene_name,C.tissue)]); c.set_xlabel("FUSION Z",labelpad=1)
    d=ax(.706,.528,.263,.160); D=D.sort_values("JOINT.Z",kind="stable").reset_index(drop=True)
    dt=[next(t for t in TISSUE if "/"+t+"/" in path.replace("\\","/")) for path in D.FILE]
    signed(d,D,D["JOINT.Z"],[f"{g} · {TISSUE[t][1]}" for g,t in zip(D.gene_name,dt)],
           [GENE.get(g,SCI) for g in D.gene_name]); d.set_xlabel("Joint Z",labelpad=1)
    # E: two full point clouds (not binned); distinct callouts refer to directly observed variants.
    header("E","TXNL1 full-cis association",.025,.465); header("F","ABF versus SuSiE",.620,.465)
    fig.text(.083,.440,f"Monocyte PP4: ABF {F.loc['TXNL1','ABF_max_PP4']:.3f}  ·  SuSiE {F.loc['TXNL1','SuSiE_max_PP4']:.3f}",fontsize=6.2,color=GREY)
    e0=ax(.083,.363,.458,.069); e1=ax(.083,.276,.458,.069)
    for e,val,col,who,role,variant,dx in [(e0,"p",SCI,"Sciatica","Regional lead",lead,-39),
                                (e1,"pvalue",TX,"Monocyte eQTL","SuSiE representative",sig,31)]:
        xp=E.position_gwas/1e6; yp=-np.log10(E[val]); e.scatter(xp,yp,s=1.25,c=col,alpha=.53,lw=0,rasterized=True)
        row=E[E.rsid==variant].iloc[0]; px=row.position_gwas/1e6; py=-np.log10(row[val]); e.scatter(px,py,marker="D",s=11,c="white",edgecolor=col,lw=.8,zorder=3)
        align="right" if dx<0 else "left"
        e.annotate(variant,(px,py),xytext=(dx,-3),textcoords="offset points",ha=align,va="center",size=6.15,color=DARK,
                   arrowprops=dict(arrowstyle="-",shrinkA=1,shrinkB=2,lw=.48,color=GREY))
        e.set_xlim(xp.min()-.02,xp.max()+.02); e.set_yticks([0,4,8] if val=="p" else [0,3,6]); e.set_ylim(0,max(yp.max()*1.19,6.5 if val=="pvalue" else 8.5))
        e.text(.012,.92,who,transform=e.transAxes,va="top",ha="left",color=col,fontsize=6.2,weight="bold")
    e0.tick_params(axis="x",labelbottom=False,length=0); e1.set_xlabel("Chromosome 18 position (Mb, GRCh38)",labelpad=1)
    fig.text(.026,.354,"−log₁₀(P)",rotation=90,va="center",size=7)
    fax=ax(.725,.293,.244,.130); yy=np.arange(len(F))
    for i,(_,r) in enumerate(F.iterrows()):
        if np.isfinite(r.SuSiE_max_PP4):
            fax.hlines(i,r.ABF_max_PP4,r.SuSiE_max_PP4,color=LIGHT,lw=2); fax.scatter(r.SuSiE_max_PP4,i,marker="D",s=15,facecolor="white",edgecolor=TX,lw=.9,zorder=3)
        fax.scatter(r.ABF_max_PP4,i,s=15,c=SCI,zorder=3,edgecolor="white",lw=.25)
    fax.axvline(.8,c=GREY,lw=.6,ls="--"); fax.set(xlim=(.765,1.011),ylim=(4.55,-.55),xlabel="Maximum PP4"); fax.set_yticks(yy,[g+("†" if pd.isna(F.loc[g,"SuSiE_max_PP4"]) else "") for g in F.index])
    fax.set_xticks([.8,.9,1],["0.8","0.9","1.0"]); fax.legend(handles=[pointleg("ABF",SCI),pointleg("SuSiE",TX,"D",True)],
                        loc="lower left",bbox_to_anchor=(-.08,1.0),fontsize=6.3,ncol=2,columnspacing=.6)
    # G: compact values with a restrained sequential fill. Separate visual/analysis domains from discovery.
    header("G","LD (r²) with rs582183",.025,.205); header("H","Effects of rs582183-T versus C",.555,.205)
    g=ax(.226,.035,.246,.132); g.tick_params(length=0,pad=3)
    u=ld.r2.unstack().reindex(index=PAIRS,columns=REFS); raw=u.to_numpy()
    grad=plt.matplotlib.colors.LinearSegmentedColormap.from_list("panel_ld",["#F0F4F4",SCI])
    g.imshow(raw,aspect="auto",cmap=grad,vmin=0,vmax=1)
    g.set_yticks(range(5),[x+(" *" if x==lead else "") for x in PAIRS],fontsize=6.7)
    g.set_xticks(range(2),[f"EUR ({counts[REFS[0]]})",f"FIN ({counts[REFS[1]]})"],fontsize=6.3)
    g.xaxis.tick_top(); g.tick_params(axis="x",pad=2)
    for i in range(5):
        for j in range(2):
            v=raw[i,j]; label="1.000" if v==1 else (f"{v:.1e}" if v<.0001 else f"{v:.4f}")
            g.text(j,i,label,va="center",ha="center",size=6.7,color="white" if v>.65 else DARK)
    for sp in g.spines.values(): sp.set_visible(False)
    fig.text(.226,.015,"* Current lead; other rows: prior markers.",size=6.0,color=GREY)
    # H: independent x scales; exact beta and conventional Wald CI use the measured T effect and SE.
    estimates=[]
    for y,label,unit,coef,se,col,lim,ticks in [
        (.135,"Sciatica GWAS","Log odds ratio / T allele","gwas_beta","gwas_SE",SCI,(-.007,.118),[0,.05,.10]),
        (.045,"Monocyte eQTL","Expression β / T allele","qtl_aligned_beta","qtl_SE",TX,(-.05,.88),[0,.4,.8])]:
        beta=float(h[coef]); lo=beta-1.96*float(h[se]); hi=beta+1.96*float(h[se])
        estimates.append((label,beta,float(h[se]),lo,hi))
        axh=ax(.607,y,.35,.043); axh.spines["left"].set_visible(False); axh.set_yticks([])
        axh.axvline(0,color=GREY,ls=":",lw=.7); axh.errorbar([beta],[0],xerr=[[beta-lo],[hi-beta]],color=col,marker="o",ms=4,lw=1.15,capsize=2)
        axh.set_xlim(*lim); axh.set_ylim(-.9,1.2); axh.set_xticks(ticks)
        axh.text(0,1.00,label,transform=axh.transAxes,ha="left",va="bottom",color=col,size=6.5,weight="bold")
        axh.text(1,1.00,f"{beta:.3f} [{lo:.3f}, {hi:.3f}]",transform=axh.transAxes,ha="right",va="bottom",size=6.2)
        axh.set_xlabel(unit,labelpad=.5,fontsize=6.2)
    # Built-in numerics & file checks contain no individual-level or full regional statistics.
    source=[(n+".tsv",sha(panel/(n+".tsv"))) for n in names]
    source += [(harm.name,sha(harm))]+[(n+".tsv",sha(locus/(n+".tsv"))) for n in files]
    pd.DataFrame(source,columns=["source_file","sha256"]).to_csv(out/"Figure4_input_hashes.tsv",sep="\t",index=False)
    pd.DataFrame(estimates,columns=["assay","beta_T","SE","CI95_lower","CI95_upper"]).to_csv(out/"Figure4H_display.tsv",sep="\t",index=False)
    ld[["r2","n_reference_samples","dosage_allele1","dosage_allele2","status"]].to_csv(out/"Figure4G_display.tsv",sep="\t")
    Gcov.to_csv(out/"Figure4_previous_G_for_S21.tsv",sep="\t",index=False)
    summary=dict(fusion_models=len(A),bonferroni_p=.05/len(A),bonferroni_neglog10p=bon,abf_PP4=F.loc["TXNL1","ABF_max_PP4"],
                 susie_PP4=F.loc["TXNL1","SuSiE_max_PP4"],full_cis_unique_snps=len(E),regional_lead=lead,susie_hit=sig,
                 n_multisnp_display=len(C),n_joint=len(D),shared_alleles=f"{h.aligned_effect}/{h.aligned_other}",
                 missing_heatmap_cells=int(B.isna().to_numpy().sum()),unavailable_SuSiE=F.index[F.SuSiE_max_PP4.isna()].tolist(),
                 matplotlib=matplotlib.__version__,pandas=pd.__version__,numpy=np.__version__,python=sys.version.split()[0])
    fig.canvas.draw(); ren=fig.canvas.get_renderer(); region=fig.bbox; bounds=[]; collisions=[]
    for i,t in enumerate(fig.findobj(Text)):
        if not t.get_visible() or not t.get_text().strip(): continue
        bb=t.get_window_extent(ren)
        if bb.width<=.1 or bb.height<=.1: continue
        if bb.x0<region.x0 or bb.y0<region.y0 or bb.x1>region.x1 or bb.y1>region.y1: bounds.append(t.get_text())
    visible=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip() and t.get_window_extent(ren).width>.1]
    for i,t in enumerate(visible):
        bb=t.get_window_extent(ren)
        for o in visible[i+1:]:
            bb2=o.get_window_extent(ren); inter=matplotlib.transforms.Bbox.intersection(bb,bb2)
            if inter is not None and inter.width*inter.height>1.2:
                collisions.append([t.get_text(),o.get_text(),round(inter.width*inter.height,2)])
    summary["text_outside"]=bounds; summary["text_bbox_intersections_px2_gt_1.2_at_150dpi"]=collisions
    (out/"Figure4_plot_QC.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    fig.savefig(out/"Figure4_updated.pdf",dpi=430,metadata={"Creator":"Matplotlib","Title":"Figure 4"})
    fig.savefig(out/"Figure4_updated.svg",dpi=430)
    fig.savefig(out/"Figure4_updated.tif",dpi=600,pil_kwargs={"compression":"tiff_lzw"})
    fig.savefig(out/"Figure4_updated_preview.png",dpi=200)
    plt.close(fig)
    with Image.open(out/"Figure4_updated.tif") as im:
        assert im.tag_v2[259]==5 and min(im.info["dpi"])>=599 and im.size[0]>=4250
    print(json.dumps(summary,indent=2))

if __name__=="__main__": main()
