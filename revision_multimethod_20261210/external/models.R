args <- commandArgs(trailingOnly=TRUE)
r <- normalizePath(args[1]); pr <- normalizePath(file.path(r,"../..")); o <- file.path(r,"M03_full_region");dir.create(o,showWarnings=FALSE)
base <- file.path(pr,"work/software/phase3_twas")
basew <- file.path(base,"FUSION_WEIGHTS_EUR/extracted")
prev <- read.delim(file.path(pr,"results/JTM_TXNL1_DRG_extension_20261128/results/locus/A1_regional_FUSION_models.tsv"),check.names=FALSE)
prev <- subset(prev,trait=="SCIATICA")
all_positions <- read.delim(file.path(r,"all_FUSION_positions_build_scan.tsv"),check.names=FALSE)
models <- list(); meta <- list(); tab <- c()
for (t in c("Nerve_Tibial","Brain_Spinal_cord_cervical_c-1","Whole_Blood","Muscle_Skeletal","Cells_Cultured_fibroblasts")){
 dd <- file.path(basew,t)
 pos <- read.delim(file.path(dd,paste0("GTExv8.EUR.",t,".pos")),check.names=FALSE)
 pos$ens <- sub("\\..*","",pos$ID)
 selected <- subset(all_positions, tissue==t & eligible==1)
 pos <- subset(pos,CHR==18 & ID %in% selected$modelID)
 pos$DIR <- rep(dd,nrow(pos)); pos$gene <- selected$gene[match(pos$ID,selected$modelID)]
 if(!nrow(pos))next
 write.table(pos,file.path(o,paste0(t,".pos")),quote=FALSE,sep="\t",row.names=FALSE)
 for(i in seq_len(nrow(pos))){
  v <- pos[i,]; ee <- new.env(); load(file.path(dd,v$WGT),envir=ee)
  sn <- ee$snps; cv <- ee$cv.performance; wg <- ee$wgt.matrix
  stopifnot(identical(colnames(cv),colnames(wg)),nrow(sn)==nrow(wg))
  good <- colSums(is.na(wg))==0 & !is.na(cv["rsq",]); gm <- which(good & colnames(wg)!="top1")
  idx <- if(length(gm)) gm[which.max(cv["rsq",gm])] else which(colnames(wg)=="top1")[1]
  idxf <- which.min(apply(cv[grep("pval",rownames(cv)),,drop=FALSE],2,min,na.rm=TRUE))
  g <- paste(v$ens,t,sep=":")
  b <- as.numeric(wg[,idx]); nz <- abs(b)>1e-8
  models[[g]] <- data.frame(gene=v$gene,ens=v$ens,tissue=t,model=colnames(wg)[idx],snp=as.character(sn[nz,2]),chrom=as.character(sn[nz,1]),pos_source=as.integer(sn[nz,4]),a1=as.character(sn[nz,5]),a0=as.character(sn[nz,6]),weight=b[nz],stringsAsFactors=FALSE)
  meta[[g]] <- data.frame(gene=v$gene,ens=v$ens,tissue=t,model=colnames(wg)[idx],fusion_model=colnames(wg)[idxf],modelID=v$ID,P0=v$P0,P1=v$P1,cv_r2=cv["rsq",idx],cv_p=cv["pval",idx],all_SNP=nrow(sn),nonzero=sum(nz),snp_min=min(sn[,4]),snp_max=max(sn[,4]),source_path=file.path(dd,v$WGT))
 }
}
write.table(do.call(rbind,models),file.path(o,"weights_for_import.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,meta),file.path(o,"model_meta.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
