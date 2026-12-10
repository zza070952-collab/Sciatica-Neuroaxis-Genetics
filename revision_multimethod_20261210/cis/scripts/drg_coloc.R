options(warn=1);suppressPackageStartupMessages({library(data.table);library(coloc)});setDTthreads(1);print(sessionInfo())
r="results";h=fread(cmd="gzip -cd results/full_cis_reconstructed.tsv.gz");maps=fread("results/drg_lift.tsv");g=fread(cmd="gzip -cd inputs/regional_gwas.tsv.gz")
dup=function(x)duplicated(x)|duplicated(x,fromLast=T)
g=g[!dup(rsid)&!dup(position)&ref%chin%c("A","C","G","T")&effect_allele%chin%c("A","C","G","T")&EAF>0&EAF<1];g[,pos38:=position]
genes=fread("results/regional_gene_coordinates.tsv");probe=fread("results/drg_probe_retention.tsv");rr=list();ii=list()
for(j in seq_len(nrow(genes))){gid=genes$gene_id[j];q=h[gene_id==gid];gg=genes$gene[j]; audit=data.table(gene_id=gid,gene=gg,context="adult human bulk dorsal root ganglia; Parisien 2017",n_full_cis=nrow(q),counted_nucleotide="not recoverable from numeric dosages")
    if(!nrow(q)){st=if(gid %in% probe$gene_id)"PUBLIC_PROBE_NOT_RETAINED_IN_AUTHOR_MATRIX" else "NO_EXACT_RETAINED_PUBLIC_PROBE_MAPPING";audit[,status:=st];rr[[length(rr)+1]]=audit;ii[[j]]=copy(audit);next}
    qe=q[which.min(p_QTL)];ei=copy(audit);ei[,':='(n_samples=qe$sample_N,top_QTL_P=qe$p_QTL,top_rsid=qe$rsid,top_F=(qe$beta_unoriented/qe$SE)^2,threshold_pass=qe$p_QTL<=5e-8,signed_smr_status=if(qe$p_QTL<=5e-8)"BLOCKED_UNKNOWN_COUNTED_NUCLEOTIDE" else "NO_STRONG_INSTRUMENT")];ii[[j]]=ei
    tagged=merge(q,maps,by="pos37");tagged[,compound_ref_pair_matches_1000G:=as.logical(compound_ref_pair_matches_1000G)];tagged=tagged[!dup(rsid)&!dup(pos37)&grepl("^rs[0-9]+$",rsid)&position_source%chin%c("dbSNP155_and_1000G_hg19","author_pair_and_1000G_hg19")&public_ref%chin%c("A","C","G","T")&public_alt%chin%c("A","C","G","T")]
    aligned=merge(tagged,g,by=c("rsid","pos38"));aligned=aligned[public_ref==ref&public_alt==effect_allele&(is.na(compound_ref_pair_matches_1000G)|compound_ref_pair_matches_1000G!=FALSE)]
    for(mode in c("ALL_VERIFIED_BIALLELIC","AUTHOR_EXPLICIT_UNORDERED_PAIR")){
      a=if(mode=="AUTHOR_EXPLICIT_UNORDERED_PAIR")aligned[compound_ref_pair_matches_1000G==TRUE] else aligned
      e=copy(audit);e[,':='(rsid_scope=mode,n_matched=nrow(a),qtl_N=q$sample_N[1],gwas_N=375862,top_full_QTL_P=qe$p_QTL)]
      if(nrow(a)<100){e[,status:="UNDER_100_VERIFIED_MATCHES"];rr[[length(rr)+1]]=e;next}
      d1=list(type="cc",N=375862,s=28094/375862,snp=a$rsid,position=a$pos38,MAF=pmin(a$EAF,1-a$EAF),beta=a$beta,varbeta=a$se^2)
      d2=list(type="quant",N=a$sample_N[1],snp=a$rsid,position=a$pos38,MAF=a$MAF,sdY=a$expression_sd[1],beta=abs(a$beta_unoriented),varbeta=a$SE^2)
      for(pr in c(1e-5,5e-6,1e-6)){ans=coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=pr)$summary
        b=copy(e);b[,':='(p12=pr,status="DIRECTION_FREE_ABF_COMPLETE",top_QTL_P_in_overlap=min(a$p_QTL),top_gwas_P=min(a$p))];for(k in 0:4)set(b,j=paste0("PP",k),value=unname(ans[[paste0("PP.H",k,".abf")]]));rr[[length(rr)+1]]=b
      }
    }
}
fwrite(rbindlist(rr,fill=T),"results/drg_coloc.tsv",sep="\t",na="NA");fwrite(rbindlist(ii,fill=T),"results/drg_instrument_eligibility.tsv",sep="\t",na="NA")
