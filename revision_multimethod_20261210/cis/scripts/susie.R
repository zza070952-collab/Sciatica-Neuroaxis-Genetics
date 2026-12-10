suppressPackageStartupMessages({library(data.table);library(coloc);library(susieR)})
set.seed(20261210);setDTthreads(1);print(sessionInfo())
source("../../work/software/phase3_twas/fusion_twas/utils/plink_utils.R")
ref=read_plink("inputs/LD_region","none");b=as.data.table(ref$bim);setnames(b,c("chr","rsid","cm","bp37","a1","a2"));b[,idx:=.I]
lin=fread("inputs/LD_build_map.tsv");b=merge(b,lin,by=c("rsid","bp37","a1","a2"));b=b[!duplicated(rsid)&!duplicated(rsid,fromLast=T)]
eth=commandArgs(TRUE);pop=if(length(eth))eth[[1]] else 'EUR'; sub=seq_len(nrow(ref$bed))
if(pop=="FIN"){p=read.delim("inputs/1000genomes.panel",header=TRUE,fill=TRUE,check.names=FALSE);f=fread("inputs/LD_region.fam",header=F);sub=which(f$V2%chin%p[[1]][p[[2]]=="FIN"]);if(length(sub)<50)stop("fewer than 50 verified FIN donors")}
tab=rbindlist(lapply(list.files("results",pattern="_ABF.tsv$",full.names=T),fread),fill=T)
targets=tab[p12==1e-5&susie_preLD_eligible==TRUE]
dir.create("fits",showWarnings=F);dir.create("results/susie_parts",showWarnings=F)
for(i in seq_len(nrow(targets))){g=targets[i];key=paste(g$gene_id,g$dataset_id,pop,sep="__");base=file.path("results/susie_parts",key);if(file.exists(paste0(base,"_qc.tsv")))next
  qa=g[,.(gene_id,gene,dataset_id,qtl_N,min_gwas_P,min_qtl_P,n_aligned)];qa[,':='(LD_population=pop,N_ref=length(sub),L=10L,maxit=100L,min_abs_corr=.5)]
  fit=tryCatch({
    h=fread(cmd=paste("gzip -cd",file.path("harmonized",paste0(g$gene_id,"__",g$dataset_id,".tsv.gz"))));a=merge(h,b,by="rsid");qa[,n_id_in_LD:=nrow(a)]
    a=a[position==pos38 & ((alt==a1 & ref==a2)|(alt==a2 & ref==a1))];qa[,n_build_allele_match:=nrow(a)]
    if(nrow(a)<100)stop("UNDER_100_LD_VARIANTS");setorder(a,position)
    X=ref$bed[sub,a$idx,drop=F];for(j in seq_len(ncol(X))){v=X[,j];if(anyNA(v))X[is.na(v),j]=mean(v,na.rm=T)}
    ok=apply(X,2,sd)>0;ok[is.na(ok)]=F;a=a[ok];X=X[,ok,drop=F];if(nrow(a)<100)stop("UNDER_100_POLYMORPHIC_LD_VARIANTS")
    M=cor(X);dimnames(M)=list(a$rsid,a$rsid);qa[,':='(n_LD=nrow(a),n_flip=sum(a$alt!=a$a1),max_asymmetry=max(abs(M-t(M))),max_diag_error=max(abs(diag(M)-1)),min_eigen=min(eigen(M,only.values=T,symmetric=T)$values))]
    if(qa$max_asymmetry>1e-5||qa$max_diag_error>1e-5||qa$min_eigen<(-1e-4))stop("LD_DIAGNOSTIC_FAIL")
    s=ifelse(a$alt==a$a1,1,-1)
    d1=list(type="cc",N=375862,s=28094/375862,snp=a$rsid,position=a$position,MAF=pmin(a$EAF,1-a$EAF),beta=s*a$g_b,varbeta=a$g_se^2,LD=M)
    d2=list(type="quant",N=g$qtl_N,snp=a$rsid,position=a$position,MAF=a$q_maf,beta=s*a$q_b,varbeta=a$q_se^2,LD=M)
    ss=list(GWAS=runsusie(d1,maxit=100,repeat_until_convergence=FALSE,L=10,min_abs_corr=.5),QTL=runsusie(d2,maxit=100,repeat_until_convergence=FALSE,L=10,min_abs_corr=.5))
    qa[,':='(GWAS_converged=ss$GWAS$converged,QTL_converged=ss$QTL$converged,GWAS_CS=length(ss$GWAS$sets$cs),QTL_CS=length(ss$QTL$sets$cs))]
    if(!isTRUE(qa$GWAS_converged)||!isTRUE(qa$QTL_converged))stop("NOT_CONVERGED_AT_100")
    cs=list()
    for(t in names(ss)){z=ss[[t]];for(j in seq_along(z$sets$cs)){ix=z$sets$cs[[j]];co=z$sets$cs_index[j];pu=z$sets$purity
       cs[[length(cs)+1]]=data.table(gene=g$gene,gene_id=g$gene_id,dataset_id=g$dataset_id,LD_population=pop,trait=t,credible_set=names(z$sets$cs)[j],component=co,rsid=a$rsid[ix],component_alpha=z$alpha[co,ix],variant_marginal_PIP=z$pip[ix],min_abs_corr=if(!is.null(pu))pu[j,1] else NA,position_grch38=a$position[ix],effect_allele=a$a1[ix])
    }}
    if(length(cs))fwrite(rbindlist(cs),paste0(base,"_cs.tsv"),sep="\t")
    if(qa$GWAS_CS>0&qa$QTL_CS>0){
       co=coloc.susie(ss$GWAS,ss$QTL,p1=1e-4,p2=1e-4,p12=5e-6);pairs=as.data.table(co$summary)
       if(nrow(pairs)){pairs[,':='(gene=g$gene,gene_id=g$gene_id,dataset_id=g$dataset_id,LD_population=pop,p12=5e-6)];fwrite(pairs,paste0(base,"_pairs.tsv"),sep="\t")}
       qa[,status:=if(nrow(pairs))"COMPLETED" else "NO_SIGNAL_PAIRS"]
    }else qa[,status:="NO_CREDIBLE_SET_FOR_BOTH_TRAITS"]
    NULL},error=function(e)conditionMessage(e))
  if(!is.null(fit))qa[,status:=paste("INCONCLUSIVE",fit,sep=": ")]
  fwrite(qa,paste0(base,"_qc.tsv"),sep="\t",na="NA");cat(key,qa$status,"\n")
}
