#!/usr/bin/env Rscript
# Run under coloc 5.2.3 / susieR 0.14.2. Only write into caller's isolated run.
args<-commandArgs(TRUE); root<-normalizePath(args[1]); ext<-normalizePath(args[2]); setwd(root)
suppressPackageStartupMessages({library(coloc);library(susieR);library(data.table)})
setDTthreads(2L)
stopifnot(as.character(packageVersion("coloc"))=="5.2.3",as.character(packageVersion("susieR"))=="0.14.2")
print(sessionInfo()); print(formals(coloc.bf_bf)); print(formals(runsusie))
writeT<-function(d,n) fwrite(d,file.path(ext,"results/locus",n),sep="\t",na="NA")
readT<-function(f) if(grepl("[.]gz$",f)) fread(cmd=paste("gzip -cd",shQuote(f)),showProgress=FALSE) else fread(f,showProgress=FALSE)
wr<-file.path(ext,"work/A2");dir.create(wr,recursive=TRUE,showWarnings=FALSE)
m<-readT("results/phase3_final/06_coloc/susie_ld_manifest.tsv")[gene_symbol=="TXNL1"]; stopifnot(nrow(m)==2)
orig<-readT("results/phase3_final/06_coloc/susie_coloc.tsv")[gene_symbol=="TXNL1"]
source("work/software/phase3_twas/fusion_twas/utils/plink_utils.R")
qa<-list(); sels<-list(); posts<-list(); signals<-list()
for(i in seq_len(nrow(m))){
 x<-m[i];id<-x$dataset_id; pref<-x$plink_prefix; h<-readT(x$harmonized_file); ref<-read_plink(pref,"none"); b<-as.data.table(ref$bim);setnames(b,c("chr","rsid","cm","bp","a1","a2"))
 ld<-as.matrix(readT_nh<-fread(cmd=paste("gzip -cd",shQuote(paste0(pref,".ld.gz"))),header=FALSE)); stopifnot(nrow(ld)==nrow(b),ncol(ld)==nrow(b),!anyDuplicated(b$rsid),!anyDuplicated(h$rsid))
 calc<-cor(ref$bed,use="pairwise.complete.obs"); dLD<-max(abs(calc-ld)); stopifnot(dLD<0.0001)
 a<-h[match(b$rsid,h$rsid)];stopifnot(identical(a$rsid,b$rsid))
 same<-a$effect_allele==b$a1 & a$ref_gwas==b$a2; flip<-a$effect_allele==b$a2 & a$ref_gwas==b$a1
 keep<-same|flip; pass<-sum(keep);stopifnot(all(keep))
 stopifnot(all(a$position_gwas==a$position_qtl));a[flip,`:=`(beta_gwas=-beta_gwas,beta_qtl=-beta_qtl)]
 dimnames(ld)<-list(a$rsid,a$rsid);o<-orig[dataset_id==id]
 d1<-list(beta=a$beta_gwas,varbeta=a$se_gwas^2,snp=a$rsid,position=a$position_gwas,type="cc",s=28094/(28094+347768),N=375862,MAF=a$maf_gwas,LD=ld)
 d2<-list(beta=a$beta_qtl,varbeta=a$se_qtl^2,snp=a$rsid,position=a$position_qtl,type="quant",N=x$qtl_sample_size,MAF=a$maf,LD=ld)
 s1<-runsusie(d1,maxit=100);s2<-runsusie(d2,maxit=100);cs<-coloc.susie(s1,s2)
 saveRDS(list(gwas=s1,qtl=s2,coloc_susie=cs,aligned_to="PLINK .bim A1",rsid=a$rsid,reference="archived FUSION 1000G EUR",priors=cs$priors),file.path(wr,paste0(id,"_fits.rds")))
 print(cs$summary);print(names(cs));print(names(cs$results));print(cs$priors)
 qa[[i]]<-data.table(dataset_id=id,context=x$context,n_reference_snps=nrow(b),n_reference_subjects=nrow(ref$bed),both_bim_alleles_verified=pass,flip_to_bim_A1=sum(flip),max_abs_bed_vs_signed_ld=dLD,max_abs_asymmetry=max(abs(ld-t(ld))),max_abs_diag_minus_one=max(abs(diag(ld)-1)),min_eigen=min(eigen(ld,symmetric=TRUE,only.values=TRUE)$values),gwas_converged=s1$converged,qtl_converged=s2$converged,gwas_n_cs=length(s1$sets$cs),qtl_n_cs=length(s2$sets$cs),coloc_version=as.character(packageVersion("coloc")),susieR_version=as.character(packageVersion("susieR")))
 qa[[i]][,`:=`(bed_missing_genotype_calls=sum(is.na(ref$bed)),min_eigen_direct_bed_cor=min(eigen(calc,symmetric=TRUE,only.values=TRUE)$values))]
 for(lab in c("GWAS","QTL")){
  ss<-if(lab=="GWAS")s1 else s2
  for(k in seq_along(ss$sets$cs)){
   ix<-ss$sets$cs[[k]]; comp<-ss$sets$cs_index[k]
   sels[[length(sels)+1]]<-data.table(dataset_id=id,context=x$context,trait=lab,credible_set=names(ss$sets$cs)[k],component=comp,rsid=a$rsid[ix],CS_size=length(ix),component_alpha=ss$alpha[comp,ix],marginal_PIP=ss$pip[ix],LD_counted_allele=b$a1[ix],LD_other_allele=b$a2[ix])
  }
 }
 sm<-as.data.table(cs$summary)
 if(!nrow(sm)){signals[[i]]<-data.table(dataset_id=id,context=x$context,status="COMPLETED_NO_SIGNAL_PAIR",original_status=o$status,n_ld=nrow(a)); next}
 sm[, `:=`(dataset_id=id,context=x$context,status="COMPLETED",original_status=o$status,n_ld=nrow(a),original_PP4=o$PP.H4.abf,PP4_difference=PP.H4.abf-o$PP.H4.abf)]
 signals[[i]]<-sm
 mat<-as.data.table(cs$results); print(head(mat)); cols<-grep("^SNP.PP.H4",names(mat),value=TRUE);stopifnot(length(cols)==nrow(sm))
 for(k in seq_along(cols)){ px<-mat[[cols[k]]]; posts[[length(posts)+1]]<-data.table(dataset_id=id,context=x$context,hit_gwas=sm$hit1[k],hit_qtl=sm$hit2[k],gwas_component=sm$idx1[k],qtl_component=sm$idx2[k],rsid=mat$snp,conditional_on_H4_SNP_PP=px);stopifnot(abs(sum(px,na.rm=TRUE)-1)<1e-5)}
}
writeT(rbindlist(qa,fill=TRUE),"TXNL1_LD_matrix_audit.tsv")
writeT(rbindlist(signals,fill=TRUE),"TXNL1_signal_pair_summary.tsv")
writeT(rbindlist(sels,fill=TRUE),"TXNL1_credible_set_members.tsv")
writeT(rbindlist(posts,fill=TRUE),"TXNL1_susie_shared_posterior.tsv")
