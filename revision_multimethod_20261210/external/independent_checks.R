args <- commandArgs(trailingOnly=TRUE)
directory <- normalizePath(args[1])
tab <- function(p) read.delim(file.path(directory,p),check.names=FALSE,na.strings=c("NA",""))
out <- list()
chk <- function(id,value){
 stopifnot(isTRUE(value))
 out[[length(out)+1L]] <<- data.frame(check=id,status="PASS")
}
sent <- tab("all_markers.tsv")
for(id in unique(sent$dataset)){
 d <- sent[sent$dataset==id,]
 chk(paste("R Holm 6 original focal tests",id),max(abs(p.adjust(d$P,"holm")-d$holm_p),na.rm=TRUE)<1e-10)
 chk(paste("signed 95% CI",id),max(abs(d$CI95_lower-d$beta_FinnGen_ALT+qnorm(.975)*d$SE),na.rm=TRUE)<1e-9)
}
tw <- tab("external_FUSION_all_regional_models.tsv")
for(id in unique(tw$dataset)){
 d <- tw[tw$dataset==id,]
 chk(paste("R native Holm/BH all FUSION models",id),max(abs(p.adjust(d$p,"holm")-d$Holm_p_all_regional_models))<1e-10 && max(abs(p.adjust(d$p,"BH")-d$BH_q_all_regional_models))<1e-10)
}
mg <- tab("candidate_gene_replication.tsv")
for(id in unique(mg$dataset))for(fam in unique(mg$family)){
 d <- mg[mg$dataset==id & mg$family==fam,]
 chk(paste("R Holm prespecified MAGMA family",id,fam),max(abs(p.adjust(d$P,"holm",n=nrow(d))-d$family_holm),na.rm=TRUE)<1e-10)
}
for(p in list.files(directory,pattern="\\.genomewide\\.tsv\\.gz$",full.names=TRUE)){
 d <- read.delim(gzfile(p),check.names=FALSE);chk(paste("R BH all tested MAGMA genes",basename(p)),max(abs(p.adjust(d$P,"BH")-d$global_q))<1e-10)
}
cor <- as.matrix(read.delim(file.path(directory,"regional_model_correlation.tsv"),row.names=1,check.names=FALSE))
chk("FOCUS model correlation positive semidefinite",all(eigen(cor,symmetric=TRUE,only.values=TRUE)$values> -1e-8))
ff <- tab("focus_all_models.tsv")
chk("FOCUS posterior bounds, 1 null model",all(ff$pips_pop1>=0 & ff$pips_pop1<=1) && sum(ff$ens_gene_id=="NULL.MODEL")==1)
write.table(do.call(rbind,out),file.path(directory,"independent_R_validation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
