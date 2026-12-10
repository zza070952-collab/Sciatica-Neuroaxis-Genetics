options(stringsAsFactors=FALSE,mc.cores=1);set.seed(20261210)
suppressPackageStartupMessages({library(edgeR);library(limma);library(DESeq2)})
O='M09';T=file.path(O,'prepared');D=file.path(O,'formal');dir.create(D,showWarnings=FALSE)
writeT=function(x,n){p=file.path(D,n);con=if(grepl('gz$',n))gzfile(p,'wt') else file(p,'wt');on.exit(close(con));write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}
rd=function(p)read.delim(p,check.names=FALSE)
lim=function(x,g){
 design=model.matrix(~g);fit=eBayes(lmFit(x,design));b=fit$coefficients[,2];se=fit$stdev.unscaled[,2]*sqrt(fit$s2.post);q=qt(.975,fit$df.total);p=fit$p.value[,2]
 data.frame(feature=rownames(x),effect=b,se=se,lo=b-q*se,hi=b+q*se,p=p,q=p.adjust(p,'BH'),stat=fit$t[,2],mean_expression=rowMeans(x))
}
run=function(k){
 print(k);x=rd(file.path(T,paste0(k,'_expression.tsv.gz')));rownames(x)=x$feature;x$feature=NULL;x=as.matrix(x);de=rd(file.path(T,paste0(k,'_design.tsv')));stopifnot(identical(colnames(x),de$sample));g=as.integer(tolower(de$case)=='true');stopifnot(sum(g)>1,sum(1-g)>1);tg=de$target[1];design=model.matrix(~g)
 if(k=='GSE145222'){
  x=x[apply(x,1,var)>0,,drop=FALSE];z=lim(x,g);method='limma_author_log2_sst_RMA';mat=x;ld=lapply(seq_along(g),function(i){v=lim(x[apply(x[,-i],1,var)>0,-i],g[-i]);cbind(omit=de$sample[i],v[v$feature==tg,])});writeT(do.call(rbind,ld),'limma_leave_one_pool.tsv')
 }else{
  y=DGEList(counts=x);keep=filterByExpr(y,design=design);y=y[keep,,keep.lib.sizes=FALSE];y=calcNormFactors(y);y=estimateDisp(y,design,robust=TRUE);fit=glmQLFit(y,design,robust=TRUE);v=glmQLFTest(fit,coef=2)$table
  z=data.frame(feature=rownames(v),effect=v$logFC,se=NA_real_,lo=NA_real_,hi=NA_real_,p=v$PValue,q=p.adjust(v$PValue,'BH'),stat=sign(v$logFC)*sqrt(v$F),mean_expression=v$logCPM);method='edgeR_robust_QL_TMM';mat=cpm(y,log=TRUE);writeT(data.frame(sample=colnames(y),raw_library_sum=colSums(x),y$samples),paste0(k,'_libraries.tsv'))
 }
 z$contrast=k;z$method=method;z$n_case=sum(g);z$n_control=sum(1-g);writeT(z,paste0(k,'_DE.tsv.gz'))
 if(grepl('GSE246156',k)){
  res=tryCatch({cd=data.frame(g=factor(g),row.names=colnames(x));ds=DESeqDataSetFromMatrix(round(x[z$feature,,drop=FALSE]),cd,~g);ds=DESeq(ds,quiet=TRUE);rr=as.data.frame(results(ds,contrast=c('g','1','0'),independentFiltering=FALSE));se=rr$lfcSE;b=rr$log2FoldChange
   data.frame(feature=rownames(rr),effect=b,se=se,lo=b-qnorm(.975)*se,hi=b+qnorm(.975)*se,p=rr$pvalue,q=p.adjust(rr$pvalue,'BH'),stat=rr$stat,mean_expression=rr$baseMean,contrast=k,method='DESeq2_same_gene_set',n_case=sum(g),n_control=sum(1-g))},error=function(e){message('DESeq2: ',conditionMessage(e));NULL})
  if(!is.null(res))writeT(res,paste0(k,'_DESeq2.tsv.gz'))
 }
 pc=prcomp(t(mat),scale.=FALSE)$x[,1:2,drop=FALSE];writeT(data.frame(sample=rownames(pc),case=g,pc),paste0(k,'_PCA.tsv'));writeT(data.frame(sample=colnames(mat),cor(mat),check.names=FALSE),paste0(k,'_cor.tsv'))
 print(z[z$feature==tg,]);invisible(1)
}
files=list.files(T,pattern='_design.tsv$');arg=commandArgs(TRUE);if(length(arg))files=files[sub('_design.tsv$','',files)%in%arg];err=list()
for(k in sub('_design.tsv$','',files))tryCatch(run(k),error=function(e){err[[k]]<<-conditionMessage(e);message('BRANCH ERROR ',k,': ',conditionMessage(e))})
writeT(data.frame(branch=names(unlist(err)),message=unname(unlist(err))),'formal_errors.tsv')
files=list.files(D,pattern='_(DE|DESeq2).tsv.gz$',full.names=TRUE);if(length(files)){
 full=do.call(rbind,lapply(files,rd));writeT(full,'all_gene_DE_each_contrast.tsv.gz');targets=c('TC1800001556.rn.2','MSTRG.13920','ENSRNOG00000018818');v=full[full$feature%in%targets,];writeT(v,'Txnl1_all_contrasts.tsv');writeT(transform(v,direction=ifelse(effect>0,'up','down'),bh05=q<.05),'cross_model_direction_matrix.tsv')
}
capture.output(sessionInfo(),file=file.path(D,'R_sessionInfo.txt'))
