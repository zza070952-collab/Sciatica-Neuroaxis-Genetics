#!/usr/bin/env Rscript
options(warn=1)
a<-commandArgs(TRUE);root<-normalizePath(a[1]);ext<-normalizePath(a[2]);setwd(root)
suppressPackageStartupMessages({library(coloc);library(data.table)});setDTthreads(2L)
stopifnot(as.character(packageVersion("coloc"))=="5.2.3")
out<-file.path(ext,"results/locus"); seqout<-file.path(ext,"work/A2")
readT<-function(f) if(grepl("[.]gz$",f)) fread(cmd=paste("gzip -cd",shQuote(f)),showProgress=FALSE) else fread(f,showProgress=FALSE)
export<-function(x,n) fwrite(x,file.path(out,n),sep="\t",na="NA")
old<-"results/phase3_final/06_coloc"; inv<-readT(file.path(old,"coloc_input_inventory.tsv"))[gene_symbol=="TXNL1"]; orig<-readT(file.path(old,"coloc_all.tsv"))[gene_symbol=="TXNL1"]
sig<-readT(file.path(out,"TXNL1_signal_pair_summary.tsv"));cs<-readT(file.path(out,"TXNL1_credible_set_members.tsv"));post<-readT(file.path(out,"TXNL1_susie_shared_posterior.tsv"))
stopifnot(nrow(inv)==7,all(inv$status=="AVAILABLE"))
ctx<-list(); selected<-list();ver<-list();weighted<-list();cleanres<-list()
prior_ids<-c("rs579636","rs582183","rs784256","rs599550","rs596668","rs681176")
countdup<-function(v) duplicated(v)|duplicated(v,fromLast=TRUE)
for(i in seq_len(nrow(inv))){
 item<-inv[i]; id<-item$dataset_id; rawq<-readT(item$qtl_file); rawg<-readT(item$gwas_file); hpath<-file.path("work/phase3_final/coloc/harmonized",paste0("TXNL1__",id,".tsv.gz"));h<-readT(hpath)
 og<-orig[dataset_id==id];sg<-sig[dataset_id==id];cg<-cs[dataset_id==id];pg<-post[dataset_id==id]
 setorder(rawq,pvalue);setorder(rawg,p)
 ambidg<-unique(rawg$rsid[countdup(rawg$rsid)]); ambidq<-unique(rawq$rsid[countdup(rawq$rsid)])
 mq<-rawq[,.(n=uniqueN(paste(ref,alt))),by=position][n>1,position];mg<-rawg[,.(n=uniqueN(paste(ref,effect_allele))),by=position][n>1,position]
 q<-rawq[match(h$rsid,rawq$rsid)];g<-rawg[match(h$rsid,rawg$rsid)]
 stopifnot(!anyDuplicated(h$rsid),identical(h$rsid,q$rsid),identical(h$rsid,g$rsid))
 direct<-g$ref==q$ref & g$effect_allele==q$alt; swap<-g$ref==q$alt & g$effect_allele==q$ref
 stopifnot(all(direct|swap))
 qbeta<-ifelse(swap,-q$beta,q$beta); gdelta<-abs(g$beta-h$beta_gwas); qdelta<-abs(qbeta-h$beta_qtl)
 stopifnot(all(gdelta<1e-12),all(qdelta<1e-12),all(abs(q$se-h$se_qtl)<1e-12),all(abs(g$se-h$se_gwas)<1e-12))
 samepos<-g$chr==q$chromosome&g$position==q$position; pairkey<-paste(g$chr,g$position,g$ref,g$effect_allele)
 nonunique_variant<-countdup(pairkey); multi<-g$position%in%union(mq,mg); ambiguous_id<-g$rsid%in%union(ambidg,ambidq)
 pal<-paste0(g$ref,g$effect_allele)%chin%c("AT","TA","CG","GC")
 ok<-samepos & !multi & !nonunique_variant & !ambiguous_id & (!pal|direct) & is.finite(g$beta+qbeta)
 aft<-q$ac/q$an; qea<-ifelse(swap,1-aft,aft); zg<-g$beta/g$se; zq<-q$beta/q$se
 pglog<-(-log(2)-pnorm(-abs(zg),log.p=TRUE))/log(10);pqlog<-(-log(2)-pnorm(-abs(zq),log.p=TRUE))/log(10)
 qct<-fcase(!samepos,"DIFFERENT_POSITION",multi,"MULTIALLELIC_SITE",nonunique_variant,"DUPLICATE_GENOMIC_VARIANT",ambiguous_id,"AMBIGUOUS_RSID",pal&!direct,"PALINDROMIC_REVERSED_WITHOUT_FORWARD_REFERENCE",pal,"PASS_PALINDROMIC_SAME_GRCH38_REF_ALT",default="PASS")
 et<-data.table(gene="TXNL1",dataset_id=id,context=item$context,rsid=h$rsid,chr=g$chr,GRCh38_position=g$position,gwas_raw_effect=g$effect_allele,gwas_raw_other=g$ref,gwas_raw_beta=g$beta,qtl_raw_effect=q$alt,qtl_raw_other=q$ref,qtl_raw_beta=q$beta,aligned_effect=g$effect_allele,aligned_other=g$ref,allele_action=fifelse(swap,"flip QTL once","direct"),gwas_beta=g$beta,gwas_SE=g$se,gwas_P=g$p,gwas_EAF=g$EAF,qtl_aligned_beta=qbeta,qtl_SE=q$se,qtl_P=q$pvalue,qtl_MAF=q$maf,qtl_ALT_AF_from_AC_AN=aft,qtl_aligned_EAF=qea,qtl_AN=q$an,gwas_abs_delta_neglog10P_Wald=abs(pglog+log10(g$p)),qtl_abs_delta_neglog10P_Wald=abs(pqlog+log10(q$pvalue)),same_sign=ifelse(ok,sign(g$beta)==sign(qbeta),NA),direction_QC=qct,abf_gwas_lead=h$rsid==og$lead_gwas,abf_qtl_lead=h$rsid==og$lead_qtl,susie_hit=h$rsid%in%unique(c(sg$hit1,sg$hit2)),in_gwas_CS=h$rsid%in%cg[trait=="GWAS",rsid],in_qtl_CS=h$rsid%in%cg[trait=="QTL",rsid],susie_gwas_marginal_PIP=cg[trait=="GWAS"]$marginal_PIP[match(h$rsid,cg[trait=="GWAS",rsid])],susie_qtl_marginal_PIP=cg[trait=="QTL"]$marginal_PIP[match(h$rsid,cg[trait=="QTL",rsid])],conditional_on_H4_SNP_PP=pg$conditional_on_H4_SNP_PP[match(h$rsid,pg$rsid)],source_gwas=item$gwas_file,source_qtl=item$qtl_file)
 lead<-et[abf_gwas_lead==TRUE]; stopifnot(nrow(lead)==1)
 dsp<-list(beta=h$beta_gwas,varbeta=h$se_gwas^2,snp=h$rsid,position=h$position_gwas,type="cc",s=28094/375862,N=375862,MAF=h$maf_gwas)
 dsq<-list(beta=h$beta_qtl,varbeta=h$se_qtl^2,snp=h$rsid,position=h$position_qtl,type="quant",N=item$qtl_sample_size,MAF=h$maf)
 ab<-coloc.abf(dsp,dsq,p1=1e-4,p2=1e-4,p12=1e-5)
 dd<-unname(unlist(og[,.(PP0,PP1,PP2,PP3,PP4)]))-unname(ab$summary[paste0("PP.H",0:4,".abf")]);stopifnot(max(abs(dd))<1e-8)
 filter_d<-function(d){for(n in c("beta","varbeta","snp","position","MAF"))d[[n]]<-d[[n]][ok];d}
 abclean<-coloc.abf(filter_d(dsp),filter_d(dsq),p1=1e-4,p2=1e-4,p12=1e-5)
 cp<-unname(abclean$summary[paste0("PP.H",0:4,".abf")]); cleanres[[i]]<-data.table(dataset_id=id,context=item$context,n_archived=nrow(h),n_direction_clean=sum(ok),n_removed=sum(!ok),archived_PP4=og$PP4,clean_PP0=cp[1],clean_PP1=cp[2],clean_PP2=cp[3],clean_PP3=cp[4],clean_PP4=cp[5],clean_minus_archived_PP4=cp[5]-og$PP4,p1=1e-4,p2=1e-4,p12=1e-5)
 ctx[[i]]<-data.table(gene="TXNL1",dataset_id=id,context=item$context,gwas_N=375862,qtl_nominal_N=item$qtl_sample_size,qtl_observed_AN_over2_min=min(q$an,na.rm=T)/2,qtl_observed_AN_over2_max=max(q$an,na.rm=T)/2,n_common_ABF=nrow(h),n_direction_QC=sum(ok),n_original_swaps=sum(swap),excluded_multiallelic_sites=sum(multi),excluded_duplicate_variant_rows=sum(nonunique_variant),excluded_ambiguous_rsids=sum(ambiguous_id),max_abs_difference_checked_betas=max(gdelta,qdelta),abf_status=og$status,abf_PP0=og$PP0,abf_PP1=og$PP1,abf_PP2=og$PP2,abf_PP3=og$PP3,abf_PP4=og$PP4,abf_recompute_max_abs_diff=max(abs(dd)),lead_gwas=og$lead_gwas,lead_qtl=og$lead_qtl,original_gwas_lead_direction=og$lead_shared_direction,checked_gwas_lead_direction=ifelse(lead$same_sign,"concordant","discordant"),susie_status=if(nrow(sg))sg$status else "NOT_RUN_ORIGINAL_SELECTION",susie_PP0=if(nrow(sg))sg$PP.H0.abf else NA_real_,susie_PP1=if(nrow(sg))sg$PP.H1.abf else NA_real_,susie_PP2=if(nrow(sg))sg$PP.H2.abf else NA_real_,susie_PP3=if(nrow(sg))sg$PP.H3.abf else NA_real_,susie_PP4=if(nrow(sg))sg$PP.H4.abf else NA_real_,susie_n_snps=if(nrow(sg))sg$n_ld else NA_integer_,source_inventory="results/phase3_final/06_coloc/coloc_input_inventory.tsv")
 sel<-et[abf_gwas_lead|abf_qtl_lead|susie_hit|in_gwas_CS|in_qtl_CS|rsid%chin%prior_ids|conditional_on_H4_SNP_PP>=0.01]
 selected[[i]]<-sel
 imp<-et[is.finite(conditional_on_H4_SNP_PP)]
 if(nrow(imp))weighted[[length(weighted)+1]]<-imp[,.(dataset_id=id,context=item$context,observed_h4_posterior_mass=sum(conditional_on_H4_SNP_PP),mass_same_sign=sum(conditional_on_H4_SNP_PP[same_sign%in%TRUE]),mass_opposite_sign=sum(conditional_on_H4_SNP_PP[same_sign%in%FALSE]),mass_not_resolved=sum(conditional_on_H4_SNP_PP[is.na(same_sign)]),n_verified=sum(!is.na(same_sign)),n_all=.N)]
 fwrite(et,file.path(seqout,paste0("aligned_full_",id,".tsv.gz")),sep="\t",na="NA",compress="gzip")
 ver[[i]]<-data.table(dataset_id=id,n=length(zg),max_abs_gwas_wald_logp_difference=max(et$gwas_abs_delta_neglog10P_Wald),max_abs_qtl_wald_logp_difference=max(et$qtl_abs_delta_neglog10P_Wald),median_abs_gwas_delta=median(et$gwas_abs_delta_neglog10P_Wald),median_abs_qtl_delta=median(et$qtl_abs_delta_neglog10P_Wald),max_abs_halfAN_MAF_difference=max(abs(pmin(aft,1-aft)-q$maf)),n_pal_same_ref=sum(pal&direct),n_same_position=sum(samepos),n_ambiguous_pal=sum(pal&!direct),n_multiallelic=sum(multi),n_rsid_ambiguous=sum(ambiguous_id),selected_z_vs_p_note="QTL nominal regression P is not necessarily Gaussian Wald P; FinnGen reported P retained")
}
export(rbindlist(ctx,fill=TRUE),"TXNL1_QTL_context_audit.tsv");export(rbindlist(selected,fill=TRUE),"TXNL1_aligned_effects.tsv");export(rbindlist(ver,fill=TRUE),"TXNL1_variant_QC_by_context.tsv");export(rbindlist(weighted,fill=TRUE),"TXNL1_H4_weighted_direction.tsv")
export(rbindlist(cleanres),"TXNL1_QC_clean_ABF_sensitivity.tsv")
