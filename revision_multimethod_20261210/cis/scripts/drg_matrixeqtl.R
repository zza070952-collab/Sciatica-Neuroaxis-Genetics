.libPaths(c(normalizePath("rlib"),.libPaths()));suppressPackageStartupMessages({library(MatrixEQTL);library(data.table);library(coloc)})
setDTthreads(1);set.seed(20261210);print(sessionInfo());W="inputs/private_drg/model";rr="results"
readm=function(f){a=fread(file.path(W,f),na.strings=c("NA","NaN"),showProgress=F);m=as.matrix(a[,-1]);rownames(m)=a[[1]];storage.mode(m)="double";m}
X=readm("geno.tsv");Y=readm("phenotypes.tsv");C=readm("cov.tsv");stopifnot(identical(colnames(X),colnames(Y)),identical(colnames(X),colnames(C)))
meta=fread(file.path(rr,"drg_public_variant_mapping.tsv"));genes=fread(file.path(rr,"drg_model_probes.tsv"));N=ncol(X);df=N-nrow(C)-2L
make=function(m){s=SlicedData$new();s$CreateFromMatrix(m);s}
qs=list();dqc=list()
for(j in seq_len(nrow(genes))){
   g=genes[j];ok=meta[abs(pos37-g$tss37)<=1e6];m=X[ok$variant_key,,drop=F]; y=Y[g$probe,,drop=F]
   sink_local=file.path(W,paste0(g$probe,".tmp"));a=Matrix_eQTL_main(snps=make(m),gene=make(y),cvrt=make(C),output_file_name=sink_local,pvOutputThreshold=1,useModel=modelLINEAR,errorCovariance=numeric(),pvalue.hist=FALSE,verbose=FALSE,noFDRsaveMemory=TRUE)
   q=fread(sink_local,showProgress=F);print(names(q));stopifnot(nrow(q)==nrow(ok));names(q)[1:5]=c("variant_key","probe","beta_unoriented","t_stat","p_QTL")
   q=q[,.(variant_key,probe,beta_unoriented,t_stat,p_QTL)];q[,SE:=abs(beta_unoriented/t_stat)];q=merge(q,ok,by="variant_key");q[,':='(gene=g$gene,gene_id=g$gene_id,sample_N=N,degrees_of_freedom=df,TSS_GRCh37=g$tss37,expression_sd=g$sdY)]
   # Independent OLS on true donor records: mean-impute missing genotypes as Matrix eQTL does; compare ALL computed betas.
   for(k in seq_len(nrow(m))){na=is.na(m[k,]);if(any(na))m[k,na]=mean(m[k,!na])}
   Z=qr(cbind(1,t(C)));res_y=as.numeric(qr.resid(Z,as.numeric(y)));res_x=qr.resid(Z,t(m));sx=colSums(res_x^2);bd=as.numeric(crossprod(res_y,res_x))/sx;ed=sqrt((sum(res_y^2)-bd^2*sx)/(df*sx));ix=match(q$variant_key,rownames(m));q[!is.finite(SE),SE:=ed[ix][!is.finite(SE)]]
   diffb=max(abs(q$beta_unoriented-bd[ix]));diffs=max(abs(q$SE-ed[ix]));stopifnot(diffb<5e-5,diffs<5e-5)
   dqc[[j]]=data.table(gene=g$gene,n=nrow(q),matrixEQTL_OLS_max_beta_diff=diffb,matrixEQTL_OLS_max_SE_diff=diffs,top_QTL_P=min(q$p_QTL),top_rsid=q$rsid[which.min(q$p_QTL)])
   qs[[j]]=q
}
all=rbindlist(qs);setorder(all,gene,pos37);fwrite(all,file.path(rr,"full_cis_reconstructed.tsv.gz"),sep="\t",compress="gzip",na="NA");fwrite(rbindlist(dqc),file.path(rr,"drg_model_QC.tsv"),sep="\t")
