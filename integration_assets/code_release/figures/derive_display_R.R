# Run from the previous review's core directory; display extraction only.
options(mc.cores=1)
.libPaths(c(normalizePath("Rlib_offline"), .libPaths()))
suppressPackageStartupMessages({library(oligo);library(org.Rn.eg.db);library(AnnotationDbi)})
report=function(name,x){cat("\nTABLE_START ",name,"\n",sep="");write.table(x,stdout(),row.names=FALSE,quote=FALSE,sep="\t");cat("TABLE_END\n")}
f=list.files("M09/CEL",pattern="[.]CEL([.]gz)?$",full.names=TRUE,ignore.case=TRUE)
stopifnot(length(f)==9)
e=exprs(oligo::rma(read.celfiles(f,pkgname="pd.clariom.s.rat")))
id="TC1800001556.rn.2";gsm=sub("^(GSM[0-9]+).*","\\1",basename(f))
d=read.delim("M09/prepared/GSE145222_design.tsv");d=d[match(gsm,d$sample),]
a=read.delim("M09/prepared/GSE145222_expression.tsv.gz",check.names=FALSE)
x=data.frame(sample=gsm,group=ifelse(tolower(d$case)=="true","CCD","Sham"),
             raw_CEL_RMA=as.numeric(e[id,]),author_SST_RMA=as.numeric(a[a$feature==id,gsm]))
delta=function(v)mean(v[x$group=="CCD"])-mean(v[x$group=="Sham"])
stopifnot(abs(delta(x$raw_CEL_RMA)+.277819469492192)<1e-9,abs(delta(x$author_SST_RMA)+.5004)<1e-9)
report("pool_values",x)
k="GSE145222_CEL";de=read.delim(paste0("M09/formal/",k,"_DE.tsv.gz"))
mp=read.delim(paste0("M09/pathways/",k,"_gene_map.tsv.gz"),colClasses="character")
v=merge(de,mp,by="feature");v=v[v$mapping_status=="included" & is.finite(v$stat),];v=v[order(-v$stat,v$feature),]
ids=c("GO:0034599","GO:0006119")
map=unique(AnnotationDbi::select(org.Rn.eg.db,keys=ids,columns="ENTREZID",keytype="GOALL"))
y=data.frame(rank=seq_len(nrow(v)),entrez=v$entrez,stat=v$stat)
for(i in seq_along(ids)) y[[ids[i]]]=as.integer(v$entrez %in% map$ENTREZID[map$GOALL==ids[i]])
report("GSEA_rank_hits",y)
