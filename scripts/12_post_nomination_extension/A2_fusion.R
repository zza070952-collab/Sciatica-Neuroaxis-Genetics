#!/usr/bin/env Rscript
# Independent rescue of the archived, not refitted, FUSION statistic using the
# signed GWAS Z / actual weight matrix / archived .bed A1 dosage and SNP order.
a<-commandArgs(TRUE);root<-normalizePath(a[1]);ext<-normalizePath(a[2]); setwd(root)
library(data.table);setDTthreads(2L); twroot<-"work/software/phase3_twas";fr<-file.path(twroot,"fusion_twas")
readT<-function(f)if(grepl("[.]gz$",f)) fread(cmd=paste("gzip -cd",shQuote(f))) else fread(f)
writeT<-function(x,n) fwrite(x,file.path(ext,"results/locus",n),sep="\t",na="NA")
se<-c("Muscle_Skeletal","Nerve_Tibial","Brain_Spinal_cord_cervical_c-1","Whole_Blood","Cells_Cultured_fibroblasts")
repo<-readT("results/phase3_final/05_twas/twas_all_results.tsv")[gene_name=="TXNL1"]
joint<-readT("results/phase3_final/05_twas/conditional_joint_results.tsv")[ID=="ENSG00000091164.12"]
source(file.path(fr,"utils/plink_utils.R")); gen<-read_plink(file.path(twroot,"LDREF/1000G.EUR.18"),"avg")
locg<-readT("work/phase3_final/coloc/inputs/TXNL1__SCIATICA.tsv.gz")
comp<-function(x) chartr("ACGT","TGCA",x)
orient<-function(aa,bb,a1,a2) fifelse(aa==a1&bb==a2,1L,fifelse(aa==a2&bb==a1,-1L,fifelse(comp(aa)==a1&comp(bb)==a2,1L,fifelse(comp(aa)==a2&comp(bb)==a1,-1L,NA_integer_))))
res<-list();for(tissue in se){
 dw<-file.path(twroot,"FUSION_WEIGHTS_EUR/extracted",tissue); pos<-readT(file.path(dw,paste0("GTExv8.EUR.",tissue,".pos"))); px<-pos[grepl("^ENSG00000091164([.]|$)",ID)]
 if(!nrow(px)){
  res[[length(res)+1]]<-data.table(trait="SCIATICA",tissue=tissue,status="NO_TXNL1_WEIGHT_IN_RELEASED_SIGNIFICANT_MODEL_POS",source_pos=file.path(dw,paste0("GTExv8.EUR.",tissue,".pos")))
  next
 }
 stopifnot(nrow(px)==1);load(file.path(dw,px$WGT))
 m<-match(snps[,2],gen$bim[,2]); ok<-!is.na(m);b<-gen$bim[m[ok],]; v<-snps[ok,]; W<-as.matrix(wgt.matrix[ok,,drop=FALSE])
 ztab<-readT("work/phase3_final/gwas_formats/SCIATICA.fusion.sumstats.gz")
 t<-ztab[match(b[,2],SNP)]; pal<-b[,5]==comp(b[,6]);rawG<-t$A1; rawO<-t$A2;kept<-!pal
 b<-b[kept,];v<-v[kept,]; W<-W[kept,,drop=FALSE];m<-m[ok][kept];t<-t[kept]
 wm<-orient(v[,5],v[,6],b[,5],b[,6]); zm<-orient(t$A1,t$A2,b[,5],b[,6]); stopifnot(!anyNA(wm),!anyNA(zm[!is.na(t$Z)]))
 # FUSION uses minimum stored cross-validation P over model columns.
 cv<-grep("pval",rownames(cv.performance)); best<-which.min(apply(cv.performance[cv,,drop=FALSE],2,min,na.rm=TRUE));model<-colnames(W)[best]
 ww<-W[,best]*wm;ww[is.na(ww)]<-0; z<-t$Z*zm
 X<-scale(gen$bed[,m]); ld<-crossprod(X)/(nrow(X)-1);miss<-is.na(z)
 if(any(miss)){
  imp<-ld[miss,!miss,drop=FALSE]%*%solve(ld[!miss,!miss,drop=FALSE]+0.1*diag(sum(!miss)))
  z[miss]<-as.numeric(imp%*%z[!miss])/sqrt(diag(imp%*%ld[!miss,!miss,drop=FALSE]%*%t(imp)))
 }
 rebuilt<-as.numeric(crossprod(ww,z)/sqrt(crossprod(ww,ld%*%ww)))
 raw<-locg[match(b[,2],rsid)]; gm<-orient(raw$effect_allele,raw$ref,b[,5],b[,6]); dl<-abs(raw$z*gm-z)
 det<-data.table(rsid=b[,2],weight_effect=v[,5],weight_other=v[,6],bim_A1=b[,5],bim_A2=b[,6],weight_flip_to_A1=wm==-1L,gwas_raw_A1=t$A1,gwas_raw_A2=t$A2,gwas_flip_to_A1=zm==-1L,weight_on_A1=ww,Z_on_A1=z,Z_imputed=miss,fullcis_ALT_Z_on_A1=raw$z*gm,abs_diff_exact_vs_FUSION_rounded=dl)
 fwrite(det,file.path(ext,"work/A2","FUSION_weight_direction_detail.tsv"),sep="\t",na="NA")
 target_tissue<-tissue;got<-repo[tissue==target_tissue & trait=="SCIATICA"];oo<-repo[tissue==target_tissue & trait=="LDH"]
 stopifnot(nrow(got)==1,abs(rebuilt-got$zscore)<5.1e-5)
 res[[length(res)+1]]<-data.table(trait="SCIATICA",tissue=tissue,status="RECOMPUTED_WITH_ARCHIVED_WEIGHTS_BED_AND_GWAS_Z",model=model,training_sample_n=px$N,trained_weight_rows=nrow(snps),n_overlap=nrow(det),n_nonzero_weights=sum(ww!=0),n_gwas_imputed=sum(miss),n_reference=nrow(X),weight_to_A1_flips=sum(wm==-1L),observed_gwas_to_A1_flips=sum(zm==-1L,na.rm=TRUE),n_compare_to_independent_fullcis_z=sum(is.finite(dl)&!miss),max_abs_Z_diff_rounded_vs_fullcis=max(dl[is.finite(dl)&!miss]),marginal_Z_archived=got$zscore,marginal_Z_recomputed=rebuilt,p=got$pvalue,global_fdr=got$fdr,joint_status=joint$joint_status,joint_Z_reported=joint$JOINT.Z,joint_P_reported=joint$JOINT.P,ldh_anchor_Z=oo$zscore,ldh_anchor_P=oo$pvalue,source_pos=file.path(dw,paste0("GTExv8.EUR.",tissue,".pos")))
}; writeT(rbindlist(res,fill=TRUE),"TXNL1_TWAS_direction.tsv")
