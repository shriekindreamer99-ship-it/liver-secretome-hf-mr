suppressPackageStartupMessages({library(rtracklayer);library(coloc)})
root <- 'work/final_two'
args <- commandArgs(trailingOnly=TRUE)
if (args[1]=='lift') {
  x <- read.delim(file.path(root,'mst1_isolated_grch37.tsv'),check.names=FALSE)
  x <- subset(x,EA %in% c('A','C','G','T') & NEA %in% c('A','C','G','T') & EA!=NEA)
  chain <- import.chain('work/b1/hg19ToHg38.over.chain')
  back <- import.chain('private_inputs/liftover/hg38ToHg19.over.chain')
  origin <- GRanges(paste0('chr',x$chr),IRanges(x$pos37,width=1L),strand='+')
  candidates <- liftOver(origin,chain)
  ix <- which(lengths(candidates)==1L)
  hit <- unlist(candidates[ix],use.names=FALSE)
  reverse <- liftOver(hit,back)
  good <- vapply(seq_along(ix),function(i) {
    r <- reverse[[i]]; o <- origin[ix[i]]
    length(r)==1L && as.character(seqnames(r))==as.character(seqnames(o)) && start(r)==start(o) && as.character(strand(r))=='+'
  },logical(1))
  good <- good & as.character(seqnames(hit))=='chr3'
  y <- x[ix[good],];y$pos_hg38<-start(hit[good]);y$chain_strand<-as.character(strand(hit[good]))
  write.table(y,file.path(root,'mst1_isolated_grch38.tsv'),sep='\t',quote=FALSE,row.names=FALSE,na='')
  print(table(y$signal))
} else {
  d <- read.csv(file.path(root,'mst1_conditional_input.csv'))
  audit <- read.csv(file.path(root,'mst1_conditional_coverage.csv'))
  rows <- lapply(seq_len(nrow(audit)),function(i) {
    a<-audit[i,]; x<-d[d$signal==a$signal & d$platform==a$platform & d$assay==a$assay,]
    stopifnot(nrow(x)==a$n_shared,!anyDuplicated(x$snp))
    row <- data.frame(analysis_status='冻结后补充',gene='MST1',a,pp_h0=NA_real_,pp_h1=NA_real_,pp_h2=NA_real_,
                      pp_h3=NA_real_,pp_h4=NA_real_,p1_effective=NA_real_,p2_effective=NA_real_,p12_effective=NA_real_,
                      top_shared_candidate=NA_character_,candidate_PP_given_H4=NA_real_,interpretation='共有 SNP 不足，无法检验')
    if(nrow(x)<100) return(row)
    p<-list(snp=x$snp,beta=x$bx,varbeta=x$sx^2,MAF=x$maf_x,sdY=1,type='quant')
    e<-list(snp=x$snp,beta=x$be,varbeta=x$se^2,MAF=x$maf_e,sdY=1,type='quant')
    fit<-coloc.abf(p,e,p1=1e-4,p2=1e-4,p12=1e-5)
    stat<-unname(fit$summary[-1]); stopifnot(abs(sum(stat)-1)<1e-10,fit$summary[1]==nrow(x))
    for (j in seq_along(stat)) row[[paste0('pp_h',j-1)]]<-stat[j]
    row$p1_effective<-fit$priors['p1'];row$p2_effective<-fit$priors['p2'];row$p12_effective<-fit$priors['p12']
    lead<-which.max(fit$results$SNP.PP.H4)
    row$top_shared_candidate<-fit$results$snp[lead];row$candidate_PP_given_H4<-fit$results$SNP.PP.H4[lead]
    row$interpretation<-if(stat[5]>.8) '共享' else if(stat[4]>.8) '不同变异' else '后验未定'
    row
  })
  out<-do.call(rbind,rows);stopifnot(nrow(out)==6L)
  write.csv(out,'outputs/final_two/mst1_isolated_conditional_coloc.csv',row.names=FALSE,na='')
  print(out[,c('signal','lead_rsid','platform','n_shared','pp_h3','pp_h4','interpretation')],row.names=FALSE)
}
