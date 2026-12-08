suppressPackageStartupMessages(library(coloc))
x <- subset(read.csv('work/postfreeze_estimates/broadaway_coloc_input.csv'),gene=='MST1')
baseline <- subset(read.csv('outputs/t2_broadaway_apoh_mst1_coloc.csv'),gene=='MST1')
priors <- c(1e-6,3e-6,1e-5,3e-5,1e-4)
postcols <- paste0('pp_h',0:4)
grouped <- split(x,x$platform)
results <- lapply(grouped,function(data) {
  frozen <- baseline[baseline$platform==data$platform[1],]
  stopifnot(nrow(frozen)==1,nrow(data)==frozen$n_shared,!anyDuplicated(data$snp),
            unique(data$assay)==frozen$assay)
  a <- list(snp=data$snp,beta=data$bx,varbeta=data$sx^2,MAF=data$maf_x,sdY=1,type='quant')
  b <- list(snp=data$snp,beta=data$be,varbeta=data$se^2,MAF=data$maf_e,sdY=1,type='quant')
  do.call(rbind,lapply(priors,function(p12) {
    invisible(capture.output(fit <- coloc.abf(a,b,p1=1e-4,p2=1e-4,p12=p12)))
    stats <- unname(fit$summary[-1])
    p_eff <- unname(fit$priors['p12'])
    weight <- as.numeric(frozen[,postcols])*c(rep(1,4),p_eff/frozen$p12_effective)
    stopifnot(abs(sum(stats)-1)<1e-10,max(abs(stats-weight/sum(weight)))<1e-9)
    if (p12==1e-5) stopifnot(max(abs(stats-as.numeric(frozen[,postcols])))<1e-9)
    data.frame(analysis_status='冻结后补充',gene='MST1',platform=frozen$platform,assay=frozen$assay,n_snps=nrow(data),
               source=frozen$source,p12_requested=p12,p12_effective=p_eff,pp_h0=stats[1],pp_h1=stats[2],pp_h2=stats[3],
               pp_h3=stats[4],pp_h4=stats[5],interpretation=if(stats[5]>.8) '与肝脏 eQTL 共享' else if(stats[4]>.8) '不同变异' else '后验未定')
  }))
})
result <- do.call(rbind,results)
stopifnot(nrow(result)==10)
write.csv(result,'outputs/final_addendum/mst1_t2_p12_sensitivity.csv',row.names=FALSE)
print(result[,c('platform','n_snps','p12_effective','pp_h3','pp_h4','interpretation')],row.names=FALSE)
