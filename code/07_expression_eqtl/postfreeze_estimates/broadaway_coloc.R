suppressPackageStartupMessages(library(coloc))
root <- 'work/postfreeze_estimates'
audit <- read.csv(file.path(root,'broadaway_coloc_audit.csv'))
merged <- read.csv(file.path(root,'broadaway_coloc_input.csv'))
stopifnot(nrow(audit)==4L)
ci <- c('pp_h0','pp_h1','pp_h2','pp_h3','pp_h4')
run <- function(i) {
  a <- audit[i,]
  x <- merged[merged$gene==a$gene & merged$platform==a$platform & merged$assay==a$assay,]
  res <- cbind(a,source='Broadaway_2024_Zenodo_20433104_v2_marginal',coloc_version=as.character(packageVersion('coloc')),
               pp_h0=NA_real_,pp_h1=NA_real_,pp_h2=NA_real_,pp_h3=NA_real_,pp_h4=NA_real_,
               top_shared_candidate=NA_character_,candidate_effect_allele=NA_character_,
               candidate_pQTL_beta=NA_real_,candidate_eQTL_beta=NA_real_,top_candidate_SNP_PP_H4=NA_real_,
               matched_eqtl_min_wald_p=NA_real_,matched_eQTL_N_min=NA_integer_,matched_eQTL_N_max=NA_integer_,
               p1_effective=NA_real_,p2_effective=NA_real_,p12_effective=NA_real_,
               interpretation='该数据无法检验',stringsAsFactors=FALSE)
  if(a$status!='eligible')return(res)
  stopifnot(nrow(x)==a$n_shared,nrow(x)>=100L,!anyDuplicated(x$snp),all(x$n_e>0),all(x$se>0))
  p <- list(snp=x$snp,beta=x$bx,varbeta=x$sx^2,MAF=x$maf_x,sdY=1,type='quant')
  e <- list(snp=x$snp,beta=x$be,varbeta=x$se^2,MAF=x$maf_e,sdY=1,type='quant')
  co <- coloc.abf(p,e,p1=1e-4,p2=1e-4,p12=1e-5)
  probs <- unname(co$summary[-1L]); stopifnot(abs(sum(probs)-1)<1e-10,co$summary[1]==nrow(x))
  for(j in seq_along(probs)) res[[ci[j]]] <- probs[j]
  lead <- co$results[which.max(co$results$SNP.PP.H4),]
  q <- x[match(lead$snp,x$snp),]
  res$top_shared_candidate <- q$snp
  res$candidate_effect_allele <- q$a1
  res$candidate_pQTL_beta <- q$bx
  res$candidate_eQTL_beta <- q$be
  res$top_candidate_SNP_PP_H4 <- lead$SNP.PP.H4
  res$matched_eqtl_min_wald_p <- min(2*pnorm(-abs(x$be/x$se)))
  res$matched_eQTL_N_min <- min(x$n_e)
  res$matched_eQTL_N_max <- max(x$n_e)
  res$p1_effective <- co$priors['p1']
  res$p2_effective <- co$priors['p2']
  res$p12_effective <- co$priors['p12']
  res$interpretation <- if(probs[5]>.8) '与肝脏 eQTL 共享' else if(probs[4]>.8) '不同变异' else '后验未定'
  res
}
results <- do.call(rbind,lapply(seq_len(nrow(audit)),run))
write.csv(results,'outputs/t2_broadaway_apoh_mst1_coloc.csv',row.names=FALSE,na='')
print(results[,c('gene','platform','status','n_shared','pp_h3','pp_h4','interpretation')],row.names=FALSE)
