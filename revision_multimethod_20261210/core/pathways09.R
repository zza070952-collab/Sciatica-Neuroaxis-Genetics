options(stringsAsFactors=FALSE,mc.cores=1);suppressPackageStartupMessages({library(fgsea);library(org.Rn.eg.db);library(reactome.db);library(GO.db);library(AnnotationDbi)})
T='M09/prepared';D='M09/formal';O='M09/pathways';dir.create(O,showWarnings=FALSE)
wt=function(x,p){con=if(grepl('gz$',p))gzfile(file.path(O,p),'wt') else file(file.path(O,p),'wt');on.exit(close(con));write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}
rd=function(p)read.delim(p,check.names=FALSE,colClasses='character');db=org.Rn.eg.db
rat=keys(db,'ENTREZID')
g=AnnotationDbi::select(db,rat,c('GOALL','ONTOLOGYALL'),'ENTREZID');g=unique(g[g$ONTOLOGYALL%in%'BP' & !is.na(g$GOALL),c('ENTREZID','GOALL')]);go=split(g$ENTREZID,g$GOALL)
b=as.list(reactomePATHID2EXTID);b=b[startsWith(names(b),'R-RNO-')];stopifnot(length(b)>100);sets=list(GO_BP=go,Reactome=b)
tn=AnnotationDbi::select(GO.db,names(go),'TERM','GOID');names_go=setNames(tn$TERM,tn$GOID);names_r=as.list(reactomePATHID2NAME)
wt(data.frame(source=c('org.Rn.eg.db','GO.db','reactome.db','fgsea'),version=sapply(c('org.Rn.eg.db','GO.db','reactome.db','fgsea'),function(x)as.character(packageVersion(x)))),'annotation_versions.tsv')
wt(AnnotationDbi::metadata(db),'native_rat_mapping_metadata.tsv')
for(k in sub('_DE.tsv.gz$','',list.files(D,pattern='_DE.tsv.gz$'))){
 a=rd(file.path(T,paste0(k,'_annotation.tsv.gz')));z=read.delim(file.path(D,paste0(k,'_DE.tsv.gz')),check.names=FALSE)
 keytype=if(k=='GSE212311')'SYMBOL' else 'ENSEMBL'
 if(startsWith(k,'GSE145222')){
  refs=strsplit(ifelse(is.na(a$symbol),'',a$symbol),';',fixed=TRUE);ki=intersect(unique(unlist(refs)),keys(db,'REFSEQ'));mp=AnnotationDbi::select(db,ki,'ENTREZID','REFSEQ');byref=split(mp$ENTREZID,mp$REFSEQ);a$entrez=vapply(refs,function(s){v=unique(na.omit(unlist(byref[s])));if(length(v)==1)as.character(v) else NA_character_},FUN.VALUE='')
 } else {
  kk=if(k=='GSE212311')a$symbol else sub('[.][0-9]+$','',a$feature);ki=intersect(unique(na.omit(kk)),keys(db,keytype));map=AnnotationDbi::mapIds(db,ki,'ENTREZID',keytype=keytype,multiVals='asNA');a$entrez=unname(map[kk])
 }
 v=merge(z,a,by='feature',all.x=TRUE);v=v[order(-v$mean_expression,v$feature),];v$mapping_status=ifelse(is.na(v$entrez) | !v$entrez%in%rat,'unmapped_or_ambiguous',ifelse(duplicated(v$entrez),'secondary_feature','included'));wt(v[,c('feature','entrez','mapping_status')],paste0(k,'_gene_map.tsv.gz'))
 v=v[v$mapping_status=='included' & is.finite(v$stat),];stopifnot(nrow(v)>500);v=v[order(-v$stat,v$feature),];stats=setNames(v$stat,v$entrez)
 for(n in names(sets)){
  out=paste0(k,'_',n,'.tsv.gz');if(file.exists(file.path(O,out)))next
  set.seed(20261210);rr=as.data.frame(fgseaMultilevel(sets[[n]],stats=stats,minSize=15,maxSize=500,eps=1e-10,nproc=1));rr$leadingEdge=vapply(rr$leadingEdge,paste,collapse=';',FUN.VALUE='');rr$family=n;rr$contrast=k;rr$ranked_n=length(stats);rr$description=if(n=='GO_BP')unname(names_go[rr$pathway]) else vapply(rr$pathway,function(p)paste(names_r[[p]],collapse=';'),FUN.VALUE='')
  wt(rr,out);cat(k,n,nrow(rr),'tested; BH<.05',sum(rr$padj<.05,na.rm=TRUE),'\n');flush.console()
 }
}
fs=list.files(O,pattern='_(GO_BP|Reactome).tsv.gz$',full.names=TRUE)
if(length(fs))wt(do.call(rbind,lapply(fs,read.delim)), 'GSEA_all_sets.tsv.gz')
