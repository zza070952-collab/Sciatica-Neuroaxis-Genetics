options(warn=1)
suppressPackageStartupMessages({library(data.table);library(coloc)})
set.seed(20261210);setDTthreads(1);print(sessionInfo())
out="results";i="inputs";w="harmonized";dir.create(w,showWarnings=FALSE)
rd=function(s) if(grepl('gz$',s)) fread(cmd=paste("gzip -cd",shQuote(s)),showProgress=FALSE) else fread(s,showProgress=FALSE)
save=function(a,n) fwrite(a,file.path(out,n),sep="\t",na="NA")
genes=rd("results/regional_gene_coordinates.tsv");gw=rd("inputs/regional_gwas.tsv.gz")
ids=c("QTD000001","QTD000021","QTD000201","QTD000216","QTD000281","QTD000286","QTD000356")
N=c(84,191,126,483,702,532,670); contexts=c("macrophage_naive","monocyte_BLUEPRINT","spinal_cord","fibroblast","skeletal_muscle","tibial_nerve","whole_blood")
args=commandArgs(TRUE);if(length(args))idsRun=which(ids%chin%args) else idsRun=seq_along(ids)
dup=function(x) duplicated(x)|duplicated(x,fromLast=TRUE)
clean=function(x){x[!dup(position)&!dup(rsid)&grepl('^rs[0-9]+$',rsid)&ref%chin%c("A","C","G","T")&alt%chin%c("A","C","G","T")&ref!=alt&is.finite(beta)&is.finite(se)&se>0]}
setnames(gw,"effect_allele","alt");gw=clean(gw)[EAF>0&EAF<1];setnames(gw,c("beta","se","p"),c("g_b","g_se","g_p"))
for(j in idsRun){
id=ids[j];n=N[j];qfile=file.path(i,paste0(id,".tsv.gz"));avail=file.exists(qfile);q=if(avail)rd(qfile) else data.table()
inventory=rd("../../results/phase3_final/06_coloc/coloc_input_inventory.tsv")
result=list();inst=list()
for(k in seq_len(nrow(genes))){
    g=genes[k]; loci=id; rs=data.table(gene_id=g$gene_id,gene=g$gene,context=contexts[j],dataset_id=id,qtl_N=n,gwas_N=375862,source="QTL_Catalogue_release7_enumerated_region",n_qtl_raw=NA_integer_,n_qtl_clean=NA_integer_,n_aligned=NA_integer_)
    qi=data.table();status="AVAILABLE";tss=g$grch38_tss;src="regional_indexed_query"
    if(is.na(tss))status="GRCH38_STABLE_ID_NOT_RESOLVED"
    else if(avail)qi=q[sub('\\..*$','',gene_id)==g$gene_id]
    else{
       old=inventory[ensembl_gene==g$gene_id&dataset_id==id&status=="AVAILABLE"]
       if(nrow(old)==1L){
         region=strsplit(sub('.*:', '',old$query_region),'-',fixed=T)[[1]]
         if(length(region)==2 && as.integer(region[1])<=g$cis_start&&as.integer(region[2])>=g$cis_end){qi=rd(file.path("../..",old$qtl_file));src="original_complete_query_covers_new_window"}else status="ORIGINAL_QTL_QUERY_DOES_NOT_COVER_TSS_WINDOW"
       }else status="REGIONAL_QTL_DOWNLOAD_INCOMPLETE"
    }
    rs[,source:=src]
    if(status=="AVAILABLE"){qi=qi[position>=g$cis_start & position<=g$cis_end];rs[,n_qtl_raw:=nrow(qi)];if(!nrow(qi))status="OFFICIAL_DATASET_NO_ROWS_FOR_GENE_IN_CIS"}
    ie=copy(rs)[,.(gene_id,gene,context,dataset_id,qtl_N,source)];ie[,stage:=status];ie[,c("top_qtl_full_P","F_top","top_in_analysis_overlap"):=.(NA_real_,NA_real_,NA)]
    shared=data.table()
    if(status=="AVAILABLE"){
       lead=qi[which.min(pvalue)]; ie[,':='(top_qtl_full_P=lead$pvalue,top_qtl_full_rsid=lead$rsid,top_qtl_full_variant=lead$variant,F_top=(lead$beta/lead$se)^2)]
       cleanq=clean(qi)[is.finite(maf)&maf>0&maf<=.5];rs[,n_qtl_clean:=nrow(cleanq)]
       shared=merge(cleanq[,.(rsid,position,ref,alt,q_b=beta,q_se=se,q_p=pvalue,q_maf=maf,q_eaf=ac/an)],gw[,.(rsid,position,ref,alt,g_b,g_se,g_p,EAF)],by=c("rsid","position","ref","alt"));rs[,n_aligned:=nrow(shared)]
       ie[,top_in_analysis_overlap:=lead$rsid%in%shared$rsid]
       ie[,stage:=ifelse(lead$pvalue>5e-8,"NO_GENOMEWIDE_SIGNIFICANT_CIS_INSTRUMENT",ifelse(top_in_analysis_overlap,"ELIGIBLE_PENDING_SIGNED_LD_CHECK","TOP_TOOL_NOT_IN_HARMONIZED_BIALLELIC_GWAS"))]
       if(nrow(shared)<100)status="INSUFFICIENT_HARMONIZED_VARIANTS"
    }
    inst[[k]]=ie
    if(status=="AVAILABLE"){
        setorder(shared,position);fwrite(shared,file.path(w,paste0(g$gene_id,"__",id,".tsv.gz")),sep="\t",compress="gzip")
        dg=list(type="cc",N=375862,s=28094/375862,snp=shared$rsid,position=shared$position,MAF=pmin(shared$EAF,1-shared$EAF),beta=shared$g_b,varbeta=shared$g_se^2)
        dq=list(type="quant",N=n,snp=shared$rsid,position=shared$position,MAF=shared$q_maf,beta=shared$q_b,varbeta=shared$q_se^2)
        rs[,':='(lead_gwas=shared$rsid[which.min(shared$g_p)],min_gwas_P=min(shared$g_p),lead_qtl_in_overlap=shared$rsid[which.min(shared$q_p)],min_qtl_P=min(shared$q_p),susie_preLD_eligible=min(shared$q_p)<=1e-4&min(shared$g_p)<=1e-4)]
        for(s in c(1e-5,5e-6,1e-6)){
            ans=tryCatch(coloc.abf(dg,dq,p1=1e-4,p2=1e-4,p12=s)$summary,error=function(e)e)
            r=copy(rs);r[,p12:=s]
            if(inherits(ans,'error')){r[,':='(status="ABF_ERROR",detail=conditionMessage(ans))]}else{
               r[,status:="ABF_COMPLETE"]; for(z in 0:4)set(r,j=paste0("PP",z),value=unname(ans[[paste0("PP.H",z,".abf")]]))
            };result[[length(result)+1]]=r
        }
    }else{set(rs,j="status",value=status);result[[length(result)+1]]=rs}
}
save(rbindlist(result,fill=T),paste0(id,"_ABF.tsv"));save(rbindlist(inst,fill=T),paste0(id,"_SMR_gate.tsv"))
}
